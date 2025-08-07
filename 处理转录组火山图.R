# 读取数据
data <- read.csv("gene.matrix.csv", header = TRUE)

# 查看数据基本信息
dim(data)  # 查看数据维度
head(data) # 查看前几行

print("过滤后的数据行数:")
print(nrow(filtered_data))
# 提取基因表达矩阵并设置基因名为行名
expr_matrix <- data[, c("N1", "N2", "N3", "E1", "E2", "E3")]
rownames(expr_matrix) <- data$Gene.id


# 创建分组信息
group_info <- factor(c(rep("Normal", 3), rep("Experiment", 3)))
# 将表达矩阵转换为数值型
expr_matrix <- data.frame(
  N1 = as.numeric(data$N1),
  N2 = as.numeric(data$N2),
  N3 = as.numeric(data$N3),
  E1 = as.numeric(data$E1),
  E2 = as.numeric(data$E2),
  E3 = as.numeric(data$E3)
)
rownames(expr_matrix) <- data$Gene.id  # 使用基因ID作为行名

# 重新进行数据质量检查
# 1. 检查缺失值
na_count <- colSums(is.na(expr_matrix))
print("缺失值统计：")
print(na_count)

# 2. 检查表达值分布
summary_stats <- summary(as.matrix(expr_matrix))
print("表达值分布概况：")
print(summary_stats)

# 3. 检查零表达值的比例
zero_proportion <- rowMeans(expr_matrix == 0)
print("零表达值比例 > 50%的基因数量：")
print(sum(zero_proportion > 0.5))

# 4. 数据预处理
# 移除包含NA的行
expr_matrix_clean <- na.omit(expr_matrix)
print("清理后的数据维度：")
print(dim(expr_matrix_clean))

# 基本统计信息
print("每个样本的表达值范围：")
print(sapply(expr_matrix_clean, range))

# 检查表达量分布
print("每个样本的分位数：")
print(sapply(expr_matrix_clean, quantile, probs = c(0, 0.25, 0.5, 0.75, 1)))

# 1. 过滤低表达基因
# 计算每个基因在所有样本中的平均表达量
mean_expression <- rowMeans(expr_matrix_clean)
# 保留平均表达量大于0的基因
expressed_genes <- expr_matrix_clean[mean_expression > 0, ]
print("过滤后剩余基因数：")
print(nrow(expressed_genes))

# 2. 对数转换
# 添加一个小的常数(例如1)来避免log(0)的问题
log2_expr <- log2(expressed_genes + 1)
print("log2转换后的数据分布：")
print(summary(as.matrix(log2_expr)))

# 3. 检查样本间的相关性
cor_matrix <- cor(log2_expr)
print("样本相关性矩阵：")
print(cor_matrix)

# 4. 检查样本分组
group <- factor(c(rep("Normal", 3), rep("Experiment", 3)))

# 差异分析和火山图
library(DESeq2)
library(ggplot2)
library(dplyr)
library(ggrepel)

# 创建基因ID和基因名的对应关系
id_to_name <- data.frame(
  gene_id = data$Gene.id,
  gene_name = data$Gene.name,
  stringsAsFactors = FALSE
)

# 1. 差异分析
# 准备count矩阵和分组信息
countData <- expressed_genes
colData <- data.frame(
  row.names = colnames(countData),
  condition = factor(c(rep("Normal", 3), rep("Experiment", 3)))
)

# 创建DESeq数据集并运行分析
dds <- DESeqDataSetFromMatrix(
  countData = round(countData),
  colData = colData,
  design = ~ condition
)
dds <- DESeq(dds)
res <- results(dds, alpha = 0.05, contrast = c("condition", "Experiment", "Normal"))

# 2. 准备火山图数据
volcano_data <- data.frame(
  gene_id = rownames(res),
  log2FC = res$log2FoldChange,
  pvalue = res$pvalue,
  padj = res$padj
) %>%
  # 添加基因名信息
  left_join(id_to_name, by = "gene_id") %>%
  # 处理NA值
  mutate(
    gene_name = ifelse(is.na(gene_name), gene_id, gene_name),
    padj = ifelse(is.na(padj), 1, padj),
    regulation = case_when(
      abs(log2FC) >= 1 & padj < 0.05 & log2FC > 0 ~ "up",
      abs(log2FC) >= 1 & padj < 0.05 & log2FC < 0 ~ "down",
      TRUE ~ "no"
    )
  )

# 选择top基因进行标注
select_top_genes <- function(data, n_up = 10, n_down = 10) {
  up_regulated <- data %>%
    filter(log2FC > 1 & padj < 0.05) %>%
    top_n(n_up, wt = -padj)
  
  down_regulated <- data %>%
    filter(log2FC < -1 & padj < 0.05) %>%
    top_n(n_down, wt = -padj)
  
  bind_rows(up_regulated, down_regulated)
}

# 获取要标注的基因
top_genes <- select_top_genes(volcano_data, n_up = 10, n_down = 10)

# 统计差异基因数量
up_count <- sum(volcano_data$regulation == "up", na.rm = TRUE)
down_count <- sum(volcano_data$regulation == "down", na.rm = TRUE)

# 在绘图前处理数据
volcano_data <- volcano_data %>%
  # 移除NA值
  filter(!is.na(log2FC)) %>%
  # 处理p值为0的情况
  mutate(
    # 将p值为0的情况设置为最小的非零p值
    padj = ifelse(padj == 0, min(padj[padj > 0]), padj),
    # 限制-log10(padj)的最大值
    log10_padj = -log10(padj)
  )

# 计算y轴的合理范围
max_y <- min(max(-log10(volcano_data$padj), na.rm = TRUE), 50)  # 限制最大值为50

# 3. 绘制火山图
p <- ggplot(data = volcano_data, aes(x = log2FC, y = -log10(padj))) +
  geom_point(aes(color = regulation), alpha = 0.6, size = 1.5) +
  geom_text_repel(
    data = top_genes,
    aes(label = gene_name),
    size = 3,
    box.padding = 0.5,
    point.padding = 0.3,
    force = 10,
    max.overlaps = Inf,
    min.segment.length = 0
  ) +
  scale_color_manual(
    values = c("down" = "seagreen", "up" = "tomato", "no" = "grey"),
    labels = c(
      paste("Down:", down_count),
      "Not Significant",
      paste("Up:", up_count)
    )
  ) +
  scale_y_continuous(limits = c(0, max_y)) +
  geom_vline(xintercept = c(-1, 1), col = "skyblue", linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), col = "skyblue", linetype = "dashed") +
  labs(
    title = "Volcano Plot (BH adjusted p-value)",
    x = "Log2 Fold Change",
    y = "-Log10 adjusted p-value (BH)",
    color = "Regulation"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12)
  )

# 显示图形
print(p)

# 4. 保存结果
diff_genes <- volcano_data %>%
  filter(regulation != "no") %>%
  arrange(padj)

write.csv(
  volcano_data %>% 
    select(gene_id, gene_name, log2FC, pvalue, padj, regulation) %>%
    arrange(padj),
  "differential_expressed_genes.csv", 
  row.names = FALSE
)

# 打印统计信息
print("数据处理信息：")
print(paste("原始数据点数量:", nrow(volcano_data)))
print(paste("NA值的数量:", sum(is.na(volcano_data$log2FC) | is.na(volcano_data$padj))))
print(paste("p值为0的数量:", sum(volcano_data$padj == 0, na.rm = TRUE)))
print(paste("使用BH校正后的p值 < 0.05："))
print(paste("上调基因数量:", up_count))
print(paste("下调基因数量:", down_count))

# 保存为PDF
ggsave(
  filename = "volcano_plot.pdf",  # 文件名
  plot = p,                       # 图形对象
  width = 10,                     # 宽度（英寸）
  height = 8,                     # 高度（英寸）
  dpi = 300                      # 分辨率
)

#KEGG/GO分析

# 加载包
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)

# 1. 获取差异基因的ENSEMBL ID
deg_ensembl <- deg_genes$gene_id

# 2. ID转换
gene_ids <- bitr(deg_ensembl,
                 fromType = "ENSEMBL",
                 toType = c("ENTREZID", "SYMBOL"),
                 OrgDb = org.Hs.eg.db)

# 打印ID转换结果
print("ID转换结果概述：")
print(paste("输入基因数：", length(deg_ensembl)))
print(paste("成功转换基因数：", nrow(gene_ids)))

# 3. GO富集分析
## 生物学过程(BP)
go_bp <- enrichGO(gene = gene_ids$ENSEMBL,  # 使用ENSEMBL ID
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENSEMBL",
                  ont = "BP",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.05)

## 分子功能(MF)
go_mf <- enrichGO(gene = gene_ids$ENSEMBL,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENSEMBL",
                  ont = "MF",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.05)

## 细胞组分(CC)
go_cc <- enrichGO(gene = gene_ids$ENSEMBL,
                  OrgDb = org.Hs.eg.db,
                  keyType = "ENSEMBL",
                  ont = "CC",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.05)

# 4. KEGG通路富集分析
kegg_result <- enrichKEGG(gene = gene_ids$ENTREZID,
                          organism = 'hsa',
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05)

# 5. 创建结果目录
dir.create("enrichment_analysis", showWarnings = FALSE)

# 6. 结果可视化
# GO富集分析气泡图
pdf("enrichment_analysis/GO_bubble_plots1.pdf", width = 12, height = 15)
# BP气泡图
p1 <- dotplot(go_bp, showCategory=20, title="GO Biological Process") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p1)

# MF气泡图
p2 <- dotplot(go_mf, showCategory=20, title="GO Molecular Function") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p2)

# CC气泡图
p3 <- dotplot(go_cc, showCategory=20, title="GO Cellular Component") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p3)
dev.off()

# KEGG富集分析气泡图
pdf("enrichment_analysis/KEGG_bubble_plot1.pdf", width = 12, height = 8)
p4 <- dotplot(kegg_result, showCategory=20, title="KEGG Pathway") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p4)
dev.off()

# GO柱状图
pdf("enrichment_analysis/GO_bar_plots1.pdf", width = 12, height = 15)

# BP柱状图
p1 <- barplot(go_bp, 
              showCategory = 20, 
              title = "GO Biological Process",
              x = "GeneRatio",  # 或者使用 "Count" 展示基因数量
              color = "p.adjust") +  # 用颜色表示矫正后的p值
  theme_bw() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))
print(p1)

# MF柱状图
p2 <- barplot(go_mf, 
              showCategory = 20, 
              title = "GO Molecular Function",
              x = "GeneRatio",
              color = "p.adjust") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))
print(p2)

# CC柱状图
p3 <- barplot(go_cc, 
              showCategory = 20, 
              title = "GO Cellular Component",
              x = "GeneRatio",
              color = "p.adjust") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))
print(p3)
dev.off()

# KEGG柱状图
pdf("enrichment_analysis/KEGG_bar_plot1.pdf", width = 12, height = 8)
p4 <- barplot(kegg_result, 
              showCategory = 20, 
              title = "KEGG Pathway",
              x = "GeneRatio",
              color = "p.adjust") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))
print(p4)
dev.off()
# 7. 导出分析结果
# GO结果
write.csv(as.data.frame(go_bp@result), "enrichment_analysis/GO_BP_enrichment.csv", row.names = FALSE)
write.csv(as.data.frame(go_mf@result), "enrichment_analysis/GO_MF_enrichment.csv", row.names = FALSE)
write.csv(as.data.frame(go_cc@result), "enrichment_analysis/GO_CC_enrichment.csv", row.names = FALSE)
# KEGG结果
write.csv(as.data.frame(kegg_result@result), "enrichment_analysis/KEGG_enrichment.csv", row.names = FALSE)

# 从KEGG结果中提取IL-17通路的基因
il17_genes <- subset(kegg_result@result, Description == "IL-17 signaling pathway")
# 获取该通路的基因ID
il17_gene_ids <- strsplit(il17_genes$geneID, "/")[[1]]

# 将ENTREZID转换回基因符号
library(org.Hs.eg.db)
il17_symbols <- bitr(il17_gene_ids,
                     fromType = "ENTREZID",
                     toType = c("SYMBOL"),
                     OrgDb = org.Hs.eg.db)

# 打印结果
print("IL-17信号通路中的基因：")
print(il17_symbols)
# 从KEGG结果中提取该通路的基因
shear_genes <- subset(kegg_result@result, Description == "Fluid shear stress and atherosclerosis")
# 获取该通路的基因ID
shear_gene_ids <- strsplit(shear_genes$geneID, "/")[[1]]

# 将ENTREZID转换为基因符号
library(org.Hs.eg.db)
shear_symbols <- bitr(shear_gene_ids,
                      fromType = "ENTREZID",
                      toType = c("SYMBOL"),
                      OrgDb = org.Hs.eg.db)

# 打印结果
print("Fluid shear stress and atherosclerosis通路中的基因：")
print(shear_symbols)
# 保存IL-17信号通路基因
write.csv(il17_symbols, file = "IL17_pathway_genes.csv", row.names = FALSE, quote = FALSE)

# 保存Fluid shear stress通路基因
write.csv(shear_symbols, file = "Shear_stress_pathway_genes.csv", row.names = FALSE, quote = FALSE)

# 如果想合并保存到一个文件中，可以先添加一个来源列
il17_symbols$Pathway <- "IL-17 signaling pathway"
shear_symbols$Pathway <- "Fluid shear stress and atherosclerosis"

# 合并两个数据框
all_genes <- rbind(il17_symbols, shear_symbols)

# 保存合并后的结果
write.csv(all_genes, file = "All_pathway_genes.csv", row.names = FALSE, quote = FALSE)
