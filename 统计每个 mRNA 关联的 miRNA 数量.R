library(ggplot2)
install.packages("igraph")
library(igraph)
install.packages("ComplexHeatmap")
library(ComplexHeatmap)
install.packages("circlize")
library(circlize)
library(dplyr)
install.packages("tidyr")
library(tidyr)

# 统计每个 mRNA 关联的 miRNA 数量
mrna_counts <- final_results %>%
  group_by(target_symbol) %>%
  summarise(miRNA_count = n()) %>%
  arrange(desc(miRNA_count))

# 创建条形图
ggplot(head(mrna_counts, 84), aes(x = reorder(target_symbol, miRNA_count), y = miRNA_count)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(title = "mRNAs by Number of Associated miRNAs",
       x = "mRNA", y = "Number of miRNAs") +
  theme_minimal()

ggsave("mrna_mirna_counts.png", width = 16, height = 9)

# 准备数据
chord_data <- final_results %>%
  group_by(target_symbol, mature_mirna_id) %>%
  summarise(value = n()) %>%
  ungroup()

# 选择前15个 mRNA 和 miRNA
top_15_mrna <- head(unique(chord_data$target_symbol), 15)
top_15_mirna <- head(unique(chord_data$mature_mirna_id), 15)

chord_data_subset <- chord_data %>%
  filter(target_symbol %in% top_15_mrna & mature_mirna_id %in% top_15_mirna)

# 创建矩阵
matrix <- chord_data_subset %>%
  pivot_wider(names_from = mature_mirna_id, values_from = value, values_fill = 0) %>%
  column_to_rownames("target_symbol") %>%
  as.matrix()

# 绘制圆形布局图
png("mrna_mirna_chord.png", width = 1200, height = 1200, res = 100)
circos.clear()
circos.par(start.degree = 90, gap.degree = 4, track.margin = c(-0.1, 0.1), points.overflow.warning = FALSE)
chordDiagram(matrix, grid.col = c(colorRampPalette(c("#FF9999", "#FF0000"))(15),
                                  colorRampPalette(c("#9999FF", "#0000FF"))(15)),
             transparency = 0.5,
             order = c(rownames(matrix), colnames(matrix)))
title("mRNA-miRNA Interactions")
dev.off()