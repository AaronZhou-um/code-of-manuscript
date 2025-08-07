# 整合的circRNA-miRNA-mRNA分析流程
# 本脚本结合了数据预处理、关系分析和可视化

# 加载所需库
library(readr)      # 用于读写CSV文件
library(dplyr)      # 用于数据处理和转换
library(tidyr)      # 用于数据整理
library(stringr)    # 用于字符串处理
library(ggplot2)    # 用于绘图
library(VennDiagram) # 用于绘制韦恩图
library(grid)       # 用于图形布局
library(gridExtra)  # 用于组合多个图表

# ---------- 1. 去除重复行 ----------

# 1.1 处理mRNA-miRNA关联文件中的重复行
process_mrna_mirna_file <- function() {
  # 读取 CSV 文件
  file2 <- read_csv("mrna_mirna_associations_results1.csv")
  
  # 显示原始行数
  print(paste("原始行数:", nrow(file2)))
  
  # 去除所有列的重复行
  file2_unique <- file2 %>% distinct()
  
  # 显示去重后的行数
  print(paste("去重后的行数:", nrow(file2_unique)))
  
  # 查看结果
  print(head(file2_unique))
  
  # 将去重后的数据保存为新的 CSV 文件
  write_csv(file2_unique, "mrna_mirna_associations_results_unique.csv")
  
  # 如果需要分别处理 validated 和 predicted 的数据
  validated_df <- file2_unique %>% filter(.[[3]] == "validated")
  predicted_df <- file2_unique %>% filter(.[[3]] == "predicted")
  
  # 保存分类后的数据
  write_csv(validated_df, "validated_associations_unique.csv")
  write_csv(predicted_df, "predicted_associations_unique.csv")
  
  return(file2_unique)
}

# 1.2 处理circRNA类型文件中的重复行
process_circrna_type_file <- function() {
  # 读取 CSV 文件
  hsa_associations <- read_csv("circRNA_type_hsa_associations.csv")
  
  # 显示原始行数
  print(paste("原始行数:", nrow(hsa_associations)))
  
  # 去除重复行
  hsa_associations_unique <- hsa_associations %>% distinct()
  
  # 显示去重后的行数
  print(paste("去重后的行数:", nrow(hsa_associations_unique)))
  
  # 查看哪些列组合导致了重复
  duplicates <- hsa_associations %>% 
    group_by(across(everything())) %>% 
    filter(n() > 1) %>% 
    ungroup()
  
  if(nrow(duplicates) > 0) {
    print("发现以下重复行:")
    print(duplicates)
  } else {
    print("没有发现完全相同的行")
  }
  
  # 保存去重后的数据
  write_csv(hsa_associations_unique, "circRNA_type_hsa_associations_unique.csv")
  
  # 显示每列的唯一值数量
  column_summary <- hsa_associations_unique %>%
    summarise(across(everything(), n_distinct))
  
  print("每列的唯一值数量:")
  print(column_summary)
  
  return(hsa_associations_unique)
}

# ---------- 2. 寻找miRNA对应的circRNA和mRNA ----------

find_mirna_circrna_mrna_associations <- function() {
  # 读取文件
  file1 <- read_csv("circRNA_miRNA_adjp.csv")
  file2 <- read_csv("mrna_mirna_associations_results_unique.csv")
  
  # 找到共同的 miRNA
  common_miRNAs <- intersect(file1$miRNA, file2$miRNA)
  
  # 从 file1 中提取包含共同 miRNA 的行
  circRNA_miRNA <- file1 %>%
    filter(miRNA %in% common_miRNAs) %>%
    select(circRNA, miRNA)
  
  # 从 file2 中提取包含共同 miRNA 的行
  mRNA_miRNA <- file2 %>%
    filter(miRNA %in% common_miRNAs) %>%
    select(mRNA, miRNA)  # 假设 mRNA 列的名称是 "mRNA"
  
  # 合并数据
  result <- full_join(circRNA_miRNA, mRNA_miRNA, by = "miRNA")
  
  # 重新排列列的顺序
  result <- result %>% select(miRNA, circRNA, mRNA)
  
  # 移除任何包含 NA 的行（可选）
  result <- result %>% na.omit()
  
  # 查看结果
  print(head(result))
  print(paste("总行数:", nrow(result)))
  
  # 保存结果为 CSV 文件
  write_csv(result, "common_miRNA_circRNA_mRNA_associations.csv")
  
  # 如果你想要一个汇总统计
  summary <- result %>%
    group_by(miRNA) %>%
    summarise(
      circRNA_count = n_distinct(circRNA),
      mRNA_count = n_distinct(mRNA)
    )
  
  print(head(summary))
  write_csv(summary, "common_miRNA_summary.csv")
  
  return(result)
}


# ---------- 4. 分析ceRNA并按circRNA类型分组 ----------

analyze_cerna_by_type <- function() {
  # 读取 CSV 文件
  associations <- read_csv("circRNA_type_hsa_associations_unique.csv")
  
  # 提取 circRNA 类型
  associations <- associations %>%
    mutate(circRNA_type = str_extract(circRNA, "^[^_]+"))
  
  # 获取唯一的 circRNA 类型
  unique_types <- unique(associations$circRNA_type)
  
  # 确保我们有所需的类型数量
  if(length(unique_types) != 7) {
    warning("注意：发现的 circRNA 类型数量不是 7")
  }
  
  # 为每种类型创建一个表格并保存
  for(type in unique_types) {
    # 过滤出当前类型的数据
    data <- associations %>% 
      filter(circRNA_type == type) %>%
      select(circRNA, miRNA, mRNA)  # 保留 circRNA, miRNA 和 mRNA 列
    
    # 创建文件名
    filename <- paste0("circRNA_type_", type, "_associations.csv")
    
    # 保存为 CSV 文件
    write_csv(data, filename)
    
    # 打印摘要信息
    cat(paste0("创建文件: ", filename, "\n"))
    cat(paste0("唯一circRNA数量: ", n_distinct(data$circRNA), "\n"))
    cat(paste0("唯一miRNA数量: ", n_distinct(data$miRNA), "\n"))
    cat(paste0("唯一mRNA数量: ", n_distinct(data$mRNA), "\n"))
    cat("\n")
  }
  
  # 创建一个总体摘要
  summary <- associations %>%
    group_by(circRNA_type) %>%
    summarise(
      num_circRNAs = n_distinct(circRNA),
      num_miRNAs = n_distinct(miRNA),
      num_mRNAs = n_distinct(mRNA),
      total_associations = n()
    )
  
  # 显示摘要
  print(summary)
  
  # 保存摘要
  write_csv(summary, "circRNA_types_summary.csv")
  
  return(summary)
}

# ---------- 5. 分离predicted和validated数据 ----------

separate_predicted_validated <- function() {
  # 读取 CSV 文件
  file2 <- read_csv("mrna_mirna_associations_results1.csv")
  
  # 查看数据框的结构
  str(file2)
  
  # 显示列名
  print(colnames(file2))
  
  # 显示第三列的唯一值
  print(unique(file2[[3]]))
  
  # 假设第三列包含 "validated" 和 "predicted"，我们使用这个索引来过滤数据
  validated_df <- file2 %>% filter(.[[3]] == "validated")
  predicted_df <- file2 %>% filter(.[[3]] == "predicted")
  
  # 查看结果
  print(head(validated_df))
  print(head(predicted_df))
  
  # 保存这些新的数据框为 CSV 文件
  write_csv(validated_df, "validated_associations.csv")
  write_csv(predicted_df, "predicted_associations.csv")
  
  return(list(validated = validated_df, predicted = predicted_df))
}

# ---------- 主要执行流程 ----------

main <- function() {
  # 1. 去除重复行
  cat("\n======== 1. 处理并去除重复行 ========\n")
  cat("\n--- 1.1 处理 mRNA-miRNA 文件 ---\n")
  mrna_mirna_unique <- process_mrna_mirna_file()
  
  cat("\n--- 1.2 处理 circRNA 类型文件 ---\n")
  circrna_type_unique <- process_circrna_type_file()
  
  # 2. 寻找miRNA对应的circRNA和mRNA
  cat("\n======== 2. 寻找miRNA对应的circRNA和mRNA ========\n")
  mirna_associations <- find_mirna_circrna_mrna_associations()
  
  # 4. 分析ceRNA并按circRNA类型分组
  cat("\n======== 4. 分析ceRNA并按circRNA类型分组 ========\n")
  type_summary <- analyze_cerna_by_type()
  
  # 5. 分离predicted和validated数据
  cat("\n======== 5. 分离predicted和validated数据 ========\n")
  separated_data <- separate_predicted_validated()
  
  cat("\n======== 分析完成! ========\n")
  cat("所有结果已保存到相应的CSV文件和图表中。\n")
}

# 执行主函数
main()
