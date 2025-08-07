# 1. 数据准备和包的安装加载
## 1.1 安装和加载必要的包
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(
  devtools, CIBERSORT, ggplot2, dplyr, ggthemes, pheatmap,
  tibble, tidyr, ggpubr, ggsci, reshape2, corrplot, RColorBrewer
)

## 1.2 数据读取和预处理
new_data <- data[, c(6, 14:20)]
colnames(new_data) <- c("gene_name", "LAA_IS1", "LAA_IS2", "LAA_IS3", "LAA_IS4", "HD1", "HD2", "HD3")
write.table(new_data, "prepared_data_for_analysis.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# 2. CIBERSORT分析
## 2.1 数据读取和检查
data <- read.table("prepared_data_for_analysis.txt", header = TRUE, sep = "\t", 
                   row.names = NULL, check.names = FALSE)
duplicates <- data[,1][duplicated(data[,1])]
data[,1] <- make.unique(as.character(data[,1]))
write.table(data, "prepared_data_for_analysis_unique.txt", sep = "\t", 
            quote = FALSE, row.names = FALSE)

## 2.2 运行CIBERSORT
ciber <- cibersort(sig_matrix = "LM22.txt",
                   mixture_file = "prepared_data_for_analysis_unique.txt",
                   perm = 10,
                   QN = TRUE)

# 3. 数据处理和可视化准备
## 3.1 分组和数据整理
group_list <- factor(ifelse(grepl("^LAA_IS", rownames(ciber)), 
                            "LAA_stroke", "Health_donor"),
                     levels = c("LAA_stroke", "Health_donor"))

TME_data <- as.data.frame(ciber[,1:22])
TME_data$group <- group_list
TME_data$sample <- row.names(TME_data)

## 3.2 数据重塑
TME_New <- melt(TME_data)
colnames(TME_New) <- c("Group","Sample","Celltype","Composition")
write.csv(TME_New, file = "TME_New.csv", row.names = FALSE)

# 4. 绘图
## 4.1 主题设置
mytheme <- theme(
  plot.title = element_text(size = 12, color="black", hjust = 0.5),
  axis.title = element_text(size = 12, color ="black"),
  axis.text = element_text(size= 12, color = "black"),
  axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
  panel.grid = element_blank(),
  legend.position = "top",
  legend.text = element_text(size= 12),
  legend.title = element_text(size= 12)
)

## 4.2 箱线图绘制
y_max <- TME_New %>%
  group_by(Celltype) %>%
  summarise(max_val = max(Composition, na.rm = TRUE)) %>%
  mutate(label_y = max_val * 1.1)

p1 <- ggplot(TME_New, aes(x = Celltype, y = Composition)) +
  labs(y="Cell composition", x= NULL, title = "Immune Cell composition") +
  geom_boxplot(aes(fill = Group), position=position_dodge(0.5), width=0.5, outlier.alpha = 0) +
  scale_fill_manual(values = c("#EB7369","#1CB4B8")) +
  theme_classic() + mytheme +
  scale_y_continuous(breaks = seq(0, max(TME_New$Composition, na.rm = TRUE), by = 0.1),
                     limits = c(0, max(TME_New$Composition, na.rm = TRUE) * 1.2)) +
  stat_compare_means(aes(group = Group),
                     label = "p.signif",
                     method = "wilcox.test",
                     hide.ns = F,
                     label.y = y_max$label_y)

## 4.3 堆叠柱状图绘制
custom_order <- c("LAA_IS1", "LAA_IS2", "LAA_IS3", "LAA_IS4", "HD1", "HD3")
TME_New$Sample <- factor(TME_New$Sample, levels = custom_order)

p2 <- ggbarplot(
  TME_New,
  x = "Sample",
  y = "Composition",
  fill = "Celltype",
  color = "white",
  position = position_stack(reverse = TRUE),
  width = 0.8
) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  labs(
    x = "Sample",
    y = "Cell Composition (%)",
    title = "TME Cell Composition by Sample",
    fill = "Cell Type"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    panel.grid.major.y = element_line(color = "grey90", linetype = "dashed")
  ) +
  scale_fill_viridis_d(option = "D")

# 5. 相关性分析
## 5.1 数据预处理
n_cols <- ncol(TME_data)
ciber_reduced <- TME_data[, 1:(n_cols - 3)]
non_zero_cols <- colSums(ciber_reduced != 0) > 0
ciber_final <- ciber_reduced[, non_zero_cols]

## 5.2 相关性分析和可视化
# 计算相关性矩阵
cor_matrix <- cor(ciber_final)

# 计算p值矩阵
p_matrix <- matrix(NA, nrow=ncol(ciber_final), ncol=ncol(ciber_final))
for(i in 1:ncol(ciber_final)) {
  for(j in 1:ncol(ciber_final)) {
    test <- cor.test(ciber_final[,i], ciber_final[,j])
    p_matrix[i,j] <- test$p.value
  }
}
colnames(p_matrix) <- colnames(cor_matrix)
rownames(p_matrix) <- rownames(cor_matrix)

# 设置颜色方案
col <- colorRampPalette(c("#6DBBAE", "white", "#F1605D"))(200)

# 绘制相关性图
## 数值型相关性图
pdf('correlation_numbers.pdf', height=14, width=14)
corrplot(cor_matrix, 
         method = "number",
         type = "upper",
         order = "hclust",
         tl.col = "black",
         tl.srt = 45,
         diag = FALSE,
         number.cex = 0.7,
         tl.cex = 0.8)
dev.off()

## 热图型相关性图（带显著性标记）
pdf('correlation_heatmap.pdf', height=14, width=14)
corrplot(cor_matrix, 
         method = "color",      # 使用颜色表示相关性强度
         type = "upper",        # 只显示上三角矩阵
         order = "hclust",      # 使用层次聚类重排序
         addCoef.col = "black", # 添加黑色相关系数
         tl.col = "black",      # 黑色文本标签
         tl.srt = 45,           # 标签旋转45度
         diag = FALSE,          # 不显示对角线
         col = col,             # 使用自定义颜色
         mar = c(0,0,1,0),      # 调整边距
         number.cex = 0.7,      # 调整相关系数字体大小
         tl.cex = 0.8)          # 调整标签字体大小
dev.off()

## 只显示显著相关的热图
pdf('correlation_significant_only.pdf', height=14, width=14)
corrplot(cor_matrix, 
         method = "color",
         type = "upper",
         order = "hclust",
         tl.col = "black",
         tl.srt = 45,
         diag = FALSE,
         col = col,
         p.mat = p_matrix,
         sig.level = 0.05,
         insig = "blank",
         addgrid.col = "grey")
dev.off()

# 6. 保存结果
# 保存相关性和p值矩阵
write.csv(cor_matrix, "correlation_matrix.csv")
write.csv(p_matrix, "correlation_pvalues.csv")

# 保存图形
ggsave("TME_boxplot.pdf", p1, width = 10, height = 8)
ggsave("TME_analysis.tiff", p2, width = 10, height = 8, dpi = 300)