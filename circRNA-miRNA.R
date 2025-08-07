library(httr)
library(rvest)
library(tidyverse)

get_mirna_targets <- function(circ_rna, max_retries = 5) {
  base_url <- "https://circinteractome.nia.nih.gov/mirna_target_sites.html"
  
  for (attempt in 1:max_retries) {
    tryCatch({
      session <- session(base_url)
      
      form <- html_form(session)[[1]]
      
      form <- html_form_set(form, 
                            circular_rna_query = circ_rna,
                            mirna_query = "")
      
      result_page <- session_submit(session, form, submit = "submit")
      
      # 打印响应状态和内容
      cat("Response status:", http_status(result_page)$message, "\n")
      content <- content(result_page, "text")
      cat("Response content (first 500 characters):\n", substr(content, 1, 500), "...\n\n")
      
      # 检查页面是否包含预期的表格
      if (!grepl("mirnasearch", content)) {
        warning("Expected table not found in the response")
        return(data.frame(circRNA = circ_rna, miRNA = "Table not found", stringsAsFactors = FALSE))
      }
      
      table <- result_page %>%
        read_html() %>%
        html_node("#mirnasearch")
      
      if (is.na(table)) {
        warning("Table node not found")
        return(data.frame(circRNA = circ_rna, miRNA = "Table node not found", stringsAsFactors = FALSE))
      }
      
      table <- html_table(table)
      
      if (is.null(table) || nrow(table) == 0) {
        warning(paste("No results found for", circ_rna))
        return(data.frame(circRNA = circ_rna, miRNA = "No results", stringsAsFactors = FALSE))
      }
      
      if (!"miRNA" %in% names(table)) {
        warning(paste("No miRNA column found for", circ_rna))
        return(data.frame(circRNA = circ_rna, miRNA = paste(names(table), collapse = ", "), stringsAsFactors = FALSE))
      }
      
      results <- data.frame(circRNA = circ_rna, miRNA = table$miRNA[-1], stringsAsFactors = FALSE)
      
      return(results)
    }, error = function(e) {
      if (attempt < max_retries) {
        message(paste("Attempt", attempt, "failed for", circ_rna, ". Error:", e$message, "Retrying..."))
        Sys.sleep(5)  # Wait for 5 seconds before retrying
      } else {
        warning(paste("All attempts failed for", circ_rna, ". Error:", e$message))
        return(data.frame(circRNA = circ_rna, miRNA = paste("Error:", e$message), stringsAsFactors = FALSE))
      }
    })
  }
}

# 测试函数
test_circ_rna <- "hsa_circ_0001483"
result <- get_mirna_targets(test_circ_rna)
print(result)

# 如果测试成功，则继续处理所有circRNA
if (nrow(result) > 0 && !grepl("Error:|not found|No results", result$miRNA[1])) {
  circ_rnas <- read_csv("differential_circRNAs.csv") %>%
    pull(1)  # 获取第一列
  
  all_results <- data.frame(circRNA = character(), miRNA = character())
  
  for (circ_rna in circ_rnas) {
    cat("Processing", circ_rna, "...\n")
    results <- get_mirna_targets(circ_rna)
    all_results <- bind_rows(all_results, results)
    Sys.sleep(2)  # 增加延迟时间到2秒
  }
  
  write_csv(all_results, "circRNA_miRNA_targets.csv")
  cat("Done! Results saved to circRNA_miRNA_targets.csv\n")
} else {
  cat("Test failed. Please check the output and adjust the code accordingly.\n")
}
