if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "DOSE"))

library(clusterProfiler)
library(org.Hs.eg.db)
library(DOSE)

data <- read.table("GSE199819.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE, fill = TRUE, quote = "")
# 查看数据的前几行，确保正确读取
head(data)
# 选择显著差异表达的基因（例如，p值<0.05且|fold change| > 1）
# 请根据您的数据结构调整列名
# 选择显著差异表达的基因（例如，p值<0.05且|log2(fc)| > 1）
sig_genes <- data$gene_name[data$padj < 0.05 & abs(data$log2.fc.) > 1]
# 计算 adjusted p-value (使用 BH 方法)
data$padj <- p.adjust(data$pval, method = "BH")
# 转换为Entrez ID
entrez_ids <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_list <- entrez_ids$ENTREZID
# 检查无法被映射的gene
mapped_genes <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
unmapped_genes <- sig_genes[!sig_genes %in% mapped_genes$SYMBOL]
print(head(unmapped_genes))
print(paste("Number of unmapped genes:", length(unmapped_genes)))

# 尝试使用ALIAS
mapped_alias <- bitr(sig_genes, fromType = "ALIAS", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
print(paste("Mapped using ALIAS:", nrow(mapped_alias)))

kegg_result <- enrichKEGG(gene = gene_list,
                          organism = 'hsa',
                          pvalueCutoff = 0.05)

# 查看结果
head(kegg_result)

# 绘制结果图
tiff("kegg_barplot_padj.tiff", width = 800, height = 1000, units = "px")
barplot(kegg_result, showCategory = 20)
dev.off()

go_bp <- enrichGO(gene = gene_list,
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  pvalueCutoff = 0.05)

go_mf <- enrichGO(gene = gene_list,
                  OrgDb = org.Hs.eg.db,
                  ont = "MF",
                  pvalueCutoff = 0.05)

go_cc <- enrichGO(gene = gene_list,
                  OrgDb = org.Hs.eg.db,
                  ont = "CC",
                  pvalueCutoff = 0.05)

# 查看结果
head(go_bp)
head(go_mf)
head(go_cc)

# 绘制结果图

tiff("go_bp_barplot_padj.tiff", width = 800, height = 1000, units = "px")
barplot(go_bp, showCategory = 20)
dev.off()

tiff("go_mf_barplot_padj.tiff", width = 800, height = 1000, units = "px")
barplot(go_mf, showCategory = 20)
dev.off()

tiff("go_cc_barplot_padj.tiff", width = 800, height = 1000, units = "px")
barplot(go_cc, showCategory = 20)
dev.off()

write.csv(as.data.frame(kegg_result), "kegg_results.csv", row.names = FALSE)
write.csv(as.data.frame(go_bp), "go_bp_results.csv", row.names = FALSE)
write.csv(as.data.frame(go_mf), "go_mf_results.csv", row.names = FALSE)
write.csv(as.data.frame(go_cc), "go_cc_results.csv", row.names = FALSE)


# KEGG结果 - 保存为PDF
pdf("kegg_barplot.pdf", width = 10, height = 12)  # width和height单位是英寸
barplot(kegg_result, showCategory = 20)
dev.off()

# KEGG结果 - 保存为PNG
png("kegg_barplot.png", width = 800, height = 1000, res = 120)  # width和height单位是像素
barplot(kegg_result, showCategory = 20)
dev.off()

# GO BP结果 - 保存为PDF
pdf("go_bp_barplot.pdf", width = 10, height = 12)
barplot(go_bp, showCategory = 20)
dev.off()

# GO BP结果 - 保存为PNG
png("go_bp_barplot.png", width = 800, height = 1000, res = 120)
barplot(go_bp, showCategory = 20)
dev.off()

# GO MF结果 - 保存为PDF
pdf("go_mf_barplot.pdf", width = 10, height = 12)
barplot(go_mf, showCategory = 20)
dev.off()

# GO MF结果 - 保存为PNG
png("go_mf_barplot.png", width = 800, height = 1000, res = 120)
barplot(go_mf, showCategory = 20)
dev.off()

# GO CC结果 - 保存为PDF
pdf("go_cc_barplot.pdf", width = 10, height = 12)
barplot(go_cc, showCategory = 20)
dev.off()

# GO CC结果 - 保存为PNG
png("go_cc_barplot.png", width = 800, height = 1000, res = 120)
barplot(go_cc, showCategory = 20)
dev.off()
