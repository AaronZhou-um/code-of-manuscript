install.packages("multiMiR")
install.packages("dplyr")
install.packages("readr")
install.packages("progress")
install.packages("BiocManager")
BiocManager::install("multiMiR")
library(multiMiR)
library(dplyr)
library(readr)
library(progress)
## 关于R包版本
db.ver <-  multimir_dbInfoVersions()               # 查看历史版本
multimir_switchDBVersion(db_version <- "2.4.0")     # 切换版本
# 读取CSV文件
mRNA_data <- read.csv("differential_genes.csv", header = FALSE, stringsAsFactors = FALSE)
mrna_list <- mRNA_data[,1]  # 获取第一列
# 创建一个函数来查询单个mRNA
query_mrna <- function(gene) {
  tryCatch({
    result <- get_multimir(target = gene, 
                           summary = TRUE, 
                           table = "validated", 
                           species = "hsa")
    
    if (nrow(result@data) > 0) {
      return(result@data %>% 
               select(target_symbol, mature_mirna_id) %>% 
               mutate(target_symbol = gene))
    } else {
      return(data.frame(target_symbol = gene, 
                        mature_mirna_id = "No miRNA found", 
                        stringsAsFactors = FALSE))
    }
  }, error = function(e) {
    message("Error querying ", gene, ": ", e$message)
    return(data.frame(target_symbol = gene, 
                      mature_mirna_id = "Error in query", 
                      stringsAsFactors = FALSE))
  })
}

# 创建进度条
pb <- progress_bar$new(total = length(mrna_list), 
                       format = "[:bar] :percent :eta")

# 使用lapply对所有mRNA进行查询，同时更新进度条
results_list <- lapply(mrna_list, function(gene) {
  pb$tick()
  Sys.sleep(0.1)  # 添加短暂延迟以避免可能的API限制
  query_mrna(gene)
})

# 将结果合并为一个数据框
final_results <- do.call(rbind, results_list)

# 查看结果的前几行
print(head(final_results))

# 保存结果到CSV文件
write.csv(final_results, "mrna_mirna_associations_results.csv", row.names = FALSE)

# 统计每个mRNA关联的miRNA数量
mirna_counts <- final_results %>%
  group_by(target_symbol) %>%
  summarise(mirna_count = n())

# 打印miRNA计数统计
print(mirna_counts)

# 查看结果
head(results@data)



# 加载必要的库
library(multiMiR)
library(dplyr)
library(progress)

# 确保使用dplyr的select函数
select <- dplyr::select

# 假设 mrna_list 已经存在并包含84个mRNA

# 创建一个函数来查询单个mRNA
query_mrna <- function(gene) {
  tryCatch({
    result <- get_multimir(org = "hsa",
                           target = gene,
                           table = "all",
                           summary = TRUE,
                           predicted.cutoff.type = "p",
                           predicted.cutoff = 10,
                           use.tibble = TRUE)
    
    if (nrow(result@data) > 0) {
      return(result@data %>% 
               dplyr::select(target_symbol, mature_mirna_id, type) %>% 
               dplyr::mutate(target_symbol = gene))
    } else {
      return(tibble::tibble(target_symbol = gene, 
                            mature_mirna_id = "No miRNA found",
                            type = "Not found"))
    }
  }, error = function(e) {
    message("Error querying ", gene, ": ", e$message)
    return(tibble::tibble(target_symbol = gene, 
                          mature_mirna_id = "Error in query",
                          type = "Error"))
  })
}

# 创建进度条
pb <- progress_bar$new(total = length(mrna_list), 
                       format = "[:bar] :percent :eta")

# 使用lapply对所有mRNA进行查询，同时更新进度条
results_list <- lapply(mrna_list, function(gene) {
  pb$tick()
  Sys.sleep(0.1)  # 添加短暂延迟以避免可能的API限制
  query_mrna(gene)
})

# 将结果合并为一个tibble
final_results <- dplyr::bind_rows(results_list)

# 保存结果到CSV文件
readr::write_csv(final_results, "mrna_mirna_associations_results.csv")

# 统计每个mRNA关联的miRNA数量
mirna_counts <- final_results %>%
  dplyr::group_by(target_symbol) %>%
  dplyr::summarise(total_mirna = n(),
                   predicted_mirna = sum(type == "predicted"),
                   validated_mirna = sum(type == "validated"),
                   disease_drug_mirna = sum(type == "disease.drug"))

# 打印miRNA计数统计
print(mirna_counts)

# 查找关联miRNA最多的前10个mRNA
top_10_mrna <- mirna_counts %>%
  dplyr::arrange(desc(total_mirna)) %>%
  head(10)

print("Top 10 mRNAs with most associated miRNAs:")
print(top_10_mrna)

# 统计不同类型的miRNA-mRNA相互作用
interaction_types <- table(final_results$type)
print("Types of miRNA-mRNA interactions:")
print(interaction_types)

# 找出最常见的miRNA
top_mirnas <- final_results %>%
  dplyr::group_by(mature_mirna_id) %>%
  dplyr::summarise(target_count = n()) %>%
  dplyr::arrange(desc(target_count)) %>%
  head(10)

print("Top 10 most common miRNAs:")
print(top_mirnas)
