# 设置环境和加载库
library(TwoSampleMR)
library(dplyr)
library(data.table)
library(ieugwasr)  # 添加IEU GWAS API库

# 创建结果目录
dir.create("mr_results", showWarnings = FALSE)
dir.create("mr_csv", showWarnings = FALSE)

# 定义要分析的GWAS ID列表
gwas_ids <- c(
  "bbj-a-41",
  "ebi-a-GCST90001933",
  "ebi-a-GCST90001471"
)

# 定义LD剔除的R²阈值
ld_r2_threshold <- 0.001  # 使用一个统一的阈值简化流程

# 定义本地结局数据文件 - MEGASTROKE数据
local_outcome_files <- c(
  "ischemic_stroke" = "MEGASTROKE.3.LAS.EUR.out"
)

# 定义参考人群
ref_population <- "EUR"  # 欧洲人群

# 获取GWAS ID的元数据，用于显示疾病/性状名称
message("获取GWAS ID的元数据...")
gwas_metadata <- tryCatch({
  ieugwasr::gwasinfo(gwas_ids)
}, error = function(e) {
  message("获取GWAS元数据失败: ", e$message)
  # 创建一个基本元数据框架
  data.frame(
    id = gwas_ids,
    trait = gwas_ids,
    stringsAsFactors = FALSE
  )
})

# 如果获取成功，显示结局列表
if (!is.null(gwas_metadata) && nrow(gwas_metadata) > 0) {
  message("使用以下GWAS作为分析:")
  for (i in 1:nrow(gwas_metadata)) {
    message("  ", i, ". ", gwas_metadata$id[i], " - ", 
            ifelse(is.na(gwas_metadata$trait[i]), "未知性状", gwas_metadata$trait[i]))
  }
} else {
  message("无法获取GWAS元数据，将使用ID作为性状名称")
}

# 读取结局数据并预处理
message("开始读取和处理本地结局数据...")
local_outcome_data <- list()

for(outcome_name in names(local_outcome_files)) {
  file_path <- local_outcome_files[outcome_name]
  message("处理结局数据: ", outcome_name, " (", file_path, ")")
  
  # 读取MEGASTROKE数据 - 使用fread以灵活处理列分隔符
  data <- tryCatch({
    # 尝试读取文件，可能是空格分隔或制表符分隔
    test_read <- fread(file_path, nrows = 5, header = TRUE, data.table = FALSE)
    
    # 检查列名是否符合预期
    expected_cols <- c("MarkerName", "Allele1", "Allele2", "Freq1", "Effect", "StdErr", "P-value")
    if(!all(expected_cols %in% colnames(test_read))) {
      # 如果列名不符合预期，检查是否首行是数据而不是列名
      message("  列名不符合预期，尝试指定列名读取...")
      fread(file_path, header = FALSE, data.table = FALSE, 
            col.names = c("MarkerName", "Allele1", "Allele2", "Freq1", "Effect", "StdErr", "P-value"))
    } else {
      # 如果列名符合预期，正常读取
      fread(file_path, header = TRUE, data.table = FALSE)
    }
  }, error = function(e) {
    message("  读取文件失败: ", e$message)
    return(NULL)
  })
  
  if(is.null(data) || nrow(data) == 0) {
    message("  无法加载数据或数据为空，跳过此结局")
    next
  }
  
  message("  成功读取数据，行数: ", nrow(data))
  message("  数据列: ", paste(colnames(data), collapse=", "))
  
  # 处理MEGASTROKE数据 - 根据提供的列名格式
  processed_data <- data.frame(
    SNP = data$MarkerName,                    # SNP ID
    effect_allele = data$Allele1,             # 效应等位基因
    other_allele = data$Allele2,              # 非效应等位基因
    beta = as.numeric(data$Effect),           # beta值
    se = as.numeric(data$StdErr),             # 标准误
    pval = as.numeric(data$`P-value`),        # p值
    eaf = as.numeric(data$Freq1)              # 效应等位基因频率
  )
  
  # 过滤有效的SNPs
  processed_data <- processed_data %>%
    filter(grepl("^rs", SNP)) %>%             # 确保是有效的rsID
    filter(!is.na(beta) & !is.na(se) & !is.na(pval) & 
             !is.na(effect_allele) & !is.na(other_allele))
  
  message("  处理后数据行数: ", nrow(processed_data))
  
  # 使用format_data函数将结局数据格式化为TwoSampleMR需要的格式
  formatted_outcome <- format_data(
    processed_data,
    type = "outcome",
    snp_col = "SNP",
    beta_col = "beta",
    se_col = "se",
    effect_allele_col = "effect_allele",
    other_allele_col = "other_allele",
    eaf_col = "eaf",
    pval_col = "pval"
  )
  
  message("  格式化结局数据完成，格式化后SNP数: ", nrow(formatted_outcome))
  
  # 保存处理后的数据
  local_outcome_data[[outcome_name]] <- formatted_outcome
}

# 从IEU GWAS获取暴露数据的函数 - 使用extract_instruments函数
get_ieu_gwas_exposure <- function(gwas_id, p_threshold = 5e-8) {
  message("从IEU GWAS获取暴露数据: ", gwas_id)
  
  # 获取GWAS性状名称
  trait_name <- ifelse(
    !is.null(gwas_metadata) && gwas_id %in% gwas_metadata$id,
    gwas_metadata$trait[gwas_metadata$id == gwas_id],
    gwas_id
  )
  message("  性状名称: ", trait_name)
  
  # 从IEU数据库提取工具变量
  exposure_data <- tryCatch({
    extract_instruments(outcomes = gwas_id, p1 = p_threshold)
  }, error = function(e) {
    message("  提取工具变量失败: ", e$message)
    # 尝试放宽p值阈值
    message("  尝试放宽p值阈值到 5e-6")
    tryCatch({
      extract_instruments(outcomes = gwas_id, p1 = 5e-6)
    }, error = function(e2) {
      message("  再次提取失败: ", e2$message)
      # 再次放宽阈值尝试
      message("  进一步放宽p值阈值到 1e-5")
      tryCatch({
        extract_instruments(outcomes = gwas_id, p1 = 1e-5)
      }, error = function(e3) {
        message("  第三次提取失败: ", e3$message)
        return(NULL)
      })
    })
  })
  
  if (is.null(exposure_data) || nrow(exposure_data) == 0) {
    message("  未提取到显著SNP")
    return(NULL)
  }
  
  message("  提取到 ", nrow(exposure_data), " 个SNP")
  
  # 设置暴露名称
  exposure_data$exposure <- trait_name
  
  # 执行LD剔除
  clumped_exposure <- tryCatch({
    clump_data(
      exposure_data,
      clump_kb = 10000,
      clump_r2 = ld_r2_threshold,
      clump_p1 = 1,
      clump_p2 = 1,
      pop = ref_population
    )
  }, error = function(e) {
    message("  LD剔除失败: ", e$message)
    # 简单的位置过滤
    exposure_data %>%
      arrange(pval.exposure) %>%
      distinct(chr.exposure, pos.exposure, .keep_all = TRUE)
  })
  
  message("  LD剔除后保留 ", nrow(clumped_exposure), " 个独立SNP")
  return(clumped_exposure)
}

# 从本地结局数据提取工具变量
extract_instruments_from_local <- function(outcome_data, outcome_name, p_threshold = 5e-8) {
  message("从本地GWAS提取工具变量: ", outcome_name)
  
  # 转回原始格式以便过滤
  raw_outcome <- data.frame(
    SNP = outcome_data$SNP,
    pval = outcome_data$pval.outcome,
    beta = outcome_data$beta.outcome,
    se = outcome_data$se.outcome,
    effect_allele = outcome_data$effect_allele.outcome,
    other_allele = outcome_data$other_allele.outcome,
    eaf = outcome_data$eaf.outcome
  )
  
  # 过滤显著SNPs
  significant_snps <- raw_outcome %>%
    filter(pval < p_threshold) %>%
    # 排序并只保留最显著的
    arrange(pval)
  
  if (nrow(significant_snps) == 0) {
    message("  在p<", p_threshold, "阈值下未找到显著SNP，尝试放宽阈值")
    # 放宽p值阈值
    p_threshold <- 5e-6
    significant_snps <- raw_outcome %>%
      filter(pval < p_threshold) %>%
      arrange(pval)
  }
  
  if (nrow(significant_snps) == 0) {
    message("  在p<", p_threshold, "阈值下仍未找到显著SNP，再次放宽阈值")
    # 进一步放宽p值阈值
    p_threshold <- 1e-5
    significant_snps <- raw_outcome %>%
      filter(pval < p_threshold) %>%
      arrange(pval)
  }
  
  if (nrow(significant_snps) == 0) {
    message("  仍未找到足够SNP")
    return(NULL)
  }
  
  message("  提取了 ", nrow(significant_snps), " 个工具变量SNP")
  
  # 转换为TwoSampleMR暴露格式
  formatted_data <- format_data(
    significant_snps,
    type = "exposure",
    snp_col = "SNP",
    beta_col = "beta",
    se_col = "se",
    effect_allele_col = "effect_allele",
    other_allele_col = "other_allele",
    eaf_col = "eaf",
    pval_col = "pval"
  )
  
  # 执行LD剔除
  clumped_data <- tryCatch({
    clump_data(
      formatted_data,
      clump_kb = 10000,
      clump_r2 = ld_r2_threshold,
      clump_p1 = 1,
      clump_p2 = 1,
      pop = ref_population
    )
  }, error = function(e) {
    message("  LD剔除失败: ", e$message)
    # 简单的位置过滤
    formatted_data %>%
      arrange(pval.exposure) %>%
      distinct(chr.exposure, pos.exposure, .keep_all = TRUE)
  })
  
  message("  LD剔除后保留 ", nrow(clumped_data), " 个独立SNP")
  return(clumped_data)
}

# 运行MR分析函数
run_mr_analysis <- function(exposure_data, outcome_data, direction = "forward") {
  # 设置描述方向的标签
  direction_label <- ifelse(direction == "forward", "暴露→结局", "结局→暴露")
  message("  - 运行", direction_label, "MR分析")
  
  # 检查数据
  if (is.null(exposure_data) || nrow(exposure_data) == 0) {
    message("    - 暴露数据为空")
    return(NULL)
  }
  
  if (is.null(outcome_data) || nrow(outcome_data) == 0) {
    message("    - 结局数据为空")
    return(NULL)
  }
  
  # 对齐数据
  dat <- tryCatch({
    harmonise_data(exposure_data, outcome_data, action = 2)
  }, error = function(e) {
    message("    - 数据协调失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(dat) || nrow(dat) == 0) {
    message("    - 协调后数据为空")
    return(NULL)
  }
  
  message("    - 协调后保留 ", nrow(dat), " 个SNP")
  
  # 运行MR
  res <- tryCatch({
    mr(dat) %>% generate_odds_ratios()
  }, error = function(e) {
    message("    - MR分析失败: ", e$message)
    return(NULL)
  })
  
  if (!is.null(res)) {
    message("    - MR分析完成")
  }
  
  # 添加异质性和多效性检验
  heterogeneity <- tryCatch({
    mr_heterogeneity(dat)
  }, error = function(e) {
    message("    - 异质性检验失败: ", e$message)
    return(NULL)
  })
  
  pleiotropy <- tryCatch({
    mr_pleiotropy_test(dat)
  }, error = function(e) {
    message("    - 多效性检验失败: ", e$message)
    return(NULL)
  })
  
  # 创建单个方向的结果表
  if (!is.null(res) && nrow(res) > 0) {
    res_table <- res %>%
      mutate(Direction = direction_label)
    
    # 添加异质性和多效性结果
    if (!is.null(heterogeneity) && nrow(heterogeneity) > 0) {
      ivw_idx <- which(heterogeneity$method == "Inverse variance weighted")
      if (length(ivw_idx) > 0) {
        res_table$Heterogeneity_Q <- heterogeneity$Q[ivw_idx]
        res_table$Heterogeneity_P <- heterogeneity$Q_pval[ivw_idx]
      }
    }
    
    if (!is.null(pleiotropy) && nrow(pleiotropy) > 0) {
      res_table$Egger_Intercept <- pleiotropy$egger_intercept
      res_table$Egger_P <- pleiotropy$pval
    }
  }
  
  return(list(
    direction = direction,
    result = res,
    harmonised_data = dat,
    heterogeneity = heterogeneity,
    pleiotropy = pleiotropy,
    result_table = if(exists("res_table")) res_table else NULL
  ))
}

# 主分析函数
all_results <- list()

# 循环分析每个GWAS ID作为暴露
for (gwas_id in gwas_ids) {
  trait_name <- ifelse(
    !is.null(gwas_metadata) && gwas_id %in% gwas_metadata$id,
    gwas_metadata$trait[gwas_metadata$id == gwas_id],
    gwas_id
  )
  
  message("\n======= 分析GWAS: ", gwas_id, " (", trait_name, ") =======")
  
  # 获取IEU GWAS作为暴露
  exposure_data <- get_ieu_gwas_exposure(gwas_id)
  
  if (is.null(exposure_data) || nrow(exposure_data) < 3) {  # 至少需要3个SNP
    message("未获取到足够的暴露数据，跳过此GWAS")
    next
  }
  
  # 对每个本地结局进行双向MR分析
  gwas_results <- list()
  
  for (outcome_name in names(local_outcome_files)) {
    message("\n----- 分析: ", trait_name, " 与 ", outcome_name, " -----")
    
    outcome_data <- local_outcome_data[[outcome_name]]
    
    if (is.null(outcome_data) || nrow(outcome_data) == 0) {
      message("  结局数据无效，跳过")
      next
    }
    
    # 1. 正向MR: GWAS → 本地疾病
    message("\n--- 正向MR: ", trait_name, " → ", outcome_name, " ---")
    forward_results <- run_mr_analysis(exposure_data, outcome_data, "forward")
    
    # 2. 反向MR: 本地疾病 → GWAS
    message("\n--- 反向MR: ", outcome_name, " → ", trait_name, " ---")
    
    # 从本地数据提取疾病关联SNPs作为工具变量
    disease_exposure <- extract_instruments_from_local(outcome_data, outcome_name)
    
    if (!is.null(disease_exposure) && nrow(disease_exposure) >= 3) {
      # 获取GWAS作为结局
      gwas_outcome <- extract_outcome_data(
        snps = disease_exposure$SNP,
        outcomes = gwas_id
      )
      
      # 运行反向MR
      reverse_results <- run_mr_analysis(disease_exposure, gwas_outcome, "reverse")
    } else {
      message("  无法从本地GWAS提取足够工具变量，跳过反向MR")
      reverse_results <- NULL
    }
    
    # 合并结果
    gwas_outcome_results <- list(
      forward = forward_results,
      reverse = reverse_results
    )
    
    gwas_results[[outcome_name]] <- gwas_outcome_results
    
    # 创建并保存这个GWAS-结局对的结果表
    results_combined <- data.frame()
    
    # 添加前向分析结果
    if (!is.null(forward_results) && !is.null(forward_results$result) && nrow(forward_results$result) > 0) {
      forward_df <- forward_results$result %>%
        mutate(
          Exposure = trait_name,
          Outcome = outcome_name,
          Direction = "暴露→结局"
        )
      
      results_combined <- rbind(results_combined, forward_df)
    }
    
    # 添加反向分析结果
    if (!is.null(reverse_results) && !is.null(reverse_results$result) && nrow(reverse_results$result) > 0) {
      reverse_df <- reverse_results$result %>%
        mutate(
          Exposure = outcome_name,
          Outcome = trait_name,
          Direction = "结局→暴露"
        )
      
      results_combined <- rbind(results_combined, reverse_df)
    }
    
    # 保存这个GWAS-结局对的CSV
    if (nrow(results_combined) > 0) {
      safe_gwas_id <- gsub("[^a-zA-Z0-9]", "_", gwas_id)  # 创建安全的文件名
      csv_file <- file.path("mr_csv", paste0("MR_", safe_gwas_id, "_", outcome_name, ".csv"))
      write.csv(results_combined, csv_file, row.names = FALSE)
      message("结果已保存到CSV文件: ", csv_file)
    }
  }
  
  # 保存此GWAS的所有结果
  all_results[[gwas_id]] <- list(
    exposure_data = exposure_data,
    outcomes = gwas_results
  )
  
  # 单独保存此GWAS的结果
  safe_gwas_id <- gsub("[^a-zA-Z0-9]", "_", gwas_id)  # 创建安全的文件名
  results_file <- file.path("mr_results", paste0("MR_results_", safe_gwas_id, ".RData"))
  save(exposure_data, gwas_results, file = results_file)
  message("此GWAS的结果已保存到:", results_file)
}

# 保存所有结果
save(all_results, file = file.path("mr_results", "All_GWAS_MR_results.RData"))
message("所有GWAS的分析结果已保存到: mr_results/All_GWAS_MR_results.RData")

# 创建汇总表
summary_table <- data.frame(
  GWAS_ID = character(),
  GWAS_Trait = character(),
  Outcome = character(),
  Direction = character(),
  Method = character(),
  nSNP = integer(),
  OR = numeric(),
  OR_LCI = numeric(),
  OR_UCI = numeric(),
  P = numeric(),
  Egger_intercept = numeric(),
  Egger_intercept_p = numeric(),
  Heterogeneity_Q = numeric(),
  Heterogeneity_p = numeric(),
  stringsAsFactors = FALSE
)

# 遍历所有结果填充汇总表
for (gwas_id in names(all_results)) {
  # 获取性状名称
  trait_name <- ifelse(
    !is.null(gwas_metadata) && gwas_id %in% gwas_metadata$id,
    gwas_metadata$trait[gwas_metadata$id == gwas_id],
    gwas_id
  )
  
  gwas_results <- all_results[[gwas_id]]
  
  for (outcome_name in names(gwas_results$outcomes)) {
    # 前向分析结果
    forward_result <- gwas_results$outcomes[[outcome_name]]$forward
    
    if (!is.null(forward_result) && !is.null(forward_result$result)) {
      mr_result <- forward_result$result
      
      # 获取多效性检验结果
      egger_intercept <- NA
      egger_intercept_p <- NA
      if (!is.null(forward_result$pleiotropy) && nrow(forward_result$pleiotropy) > 0) {
        egger_intercept <- forward_result$pleiotropy$egger_intercept[1]
        egger_intercept_p <- forward_result$pleiotropy$pval[1]
      }
      
      # 获取异质性检验结果
      heterogeneity_Q <- NA
      heterogeneity_p <- NA
      if (!is.null(forward_result$heterogeneity) && nrow(forward_result$heterogeneity) > 0) {
        ivw_row <- which(forward_result$heterogeneity$method == "Inverse variance weighted")
        if (length(ivw_row) > 0) {
          heterogeneity_Q <- forward_result$heterogeneity$Q[ivw_row]
          heterogeneity_p <- forward_result$heterogeneity$Q_pval[ivw_row]
        }
      }
      
      for (i in 1:nrow(mr_result)) {
        summary_table <- rbind(summary_table, data.frame(
          GWAS_ID = gwas_id,
          GWAS_Trait = trait_name,
          Outcome = outcome_name,
          Direction = "暴露→结局",
          Method = mr_result$method[i],
          nSNP = mr_result$nsnp[i],
          OR = mr_result$or[i],
          OR_LCI = mr_result$or_lci95[i],
          OR_UCI = mr_result$or_uci95[i],
          P = mr_result$pval[i],
          Egger_intercept = egger_intercept,
          Egger_intercept_p = egger_intercept_p,
          Heterogeneity_Q = heterogeneity_Q,
          Heterogeneity_p = heterogeneity_p,
          stringsAsFactors = FALSE
        ))
      }
    }
    
    # 反向分析结果
    reverse_result <- gwas_results$outcomes[[outcome_name]]$reverse
    
    if (!is.null(reverse_result) && !is.null(reverse_result$result)) {
      mr_result <- reverse_result$result
      
      # 获取多效性检验结果
      egger_intercept <- NA
      egger_intercept_p <- NA
      if (!is.null(reverse_result$pleiotropy) && nrow(reverse_result$pleiotropy) > 0) {
        egger_intercept <- reverse_result$pleiotropy$egger_intercept[1]
        egger_intercept_p <- reverse_result$pleiotropy$pval[1]
      }
      
      # 获取异质性检验结果
      heterogeneity_Q <- NA
      heterogeneity_p <- NA
      if (!is.null(reverse_result$heterogeneity) && nrow(reverse_result$heterogeneity) > 0) {
        ivw_row <- which(reverse_result$heterogeneity$method == "Inverse variance weighted")
        if (length(ivw_row) > 0) {
          heterogeneity_Q <- reverse_result$heterogeneity$Q[ivw_row]
          heterogeneity_p <- reverse_result$heterogeneity$Q_pval[ivw_row]
        }
      }
      
      for (i in 1:nrow(mr_result)) {
        summary_table <- rbind(summary_table, data.frame(
          GWAS_ID = gwas_id,
          GWAS_Trait = trait_name,
          Outcome = outcome_name,
          Direction = "结局→暴露",
          Method = mr_result$method[i],
          nSNP = mr_result$nsnp[i],
          OR = mr_result$or[i],
          OR_LCI = mr_result$or_lci95[i],
          OR_UCI = mr_result$or_uci95[i],
          P = mr_result$pval[i],
          Egger_intercept = egger_intercept,
          Egger_intercept_p = egger_intercept_p,
          Heterogeneity_Q = heterogeneity_Q,
          Heterogeneity_p = heterogeneity_p,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
}

# 保存汇总表
write.csv(summary_table, file.path("mr_csv", "MR_bidirectional_summary_all.csv"), row.names = FALSE)
message("双向MR分析汇总表已保存到: mr_csv/MR_bidirectional_summary_all.csv")

# 为显著结果创建一个筛选表
significant_results <- summary_table %>%
  filter(P < 0.05) %>%
  arrange(P)

write.csv(significant_results, file.path("mr_csv", "MR_significant_results_p05.csv"), row.names = FALSE)
message("显著结果 (p<0.05) 已保存到: mr_csv/MR_significant_results_p05.csv")

message("\n===== 双向MR分析完成 =====")
message("- IEU GWAS数据库用作暴露因素")
message("- 本地MEGASTROKE数据用作结局")
message("- 所有结果保存在 mr_results 文件夹")
message("- 所有CSV文件保存在 mr_csv 文件夹")