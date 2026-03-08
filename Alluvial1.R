library(ggalluvial)
library(tidyverse)

# 数据
df <- tribble(
  ~Timepoint,        ~CellType,       ~Freq,
  "SS",              "Macrophages",   3359,
  "SS",              "Neutrophils",   37,
  "SS",              "Cycling cells", 60,
  "SS",              "B cells",       219,
  "SS",              "Monocytes",     34,
  "SS",              "T/NK cells",    88,
  "CLP 3d",          "Macrophages",   6112,
  "CLP 3d",          "Neutrophils",   1157,
  "CLP 3d",          "Cycling cells", 694,
  "CLP 3d",          "B cells",       314,
  "CLP 3d",          "Monocytes",     458,
  "CLP 3d",          "T/NK cells",    258
)

# 设置细胞顺序，Macrophages 最下方
df$CellType <- factor(df$CellType, levels = c(
  "Macrophages", "Neutrophils", "Cycling cells", 
  "B cells", "Monocytes", "T/NK cells"
))

# 绘图
ggplot(df,
       aes(x = Timepoint, stratum = CellType, alluvium = CellType,
           y = Freq, fill = CellType, label = CellType)) +
  geom_stratum(color = "black", alpha = 0.8) +
  geom_alluvium(alpha = 0.6, curve_type = "xspline") +
  scale_x_discrete(expand = c(0.02, 0.02)) +  # 缩小两个组之间距离
  scale_fill_manual(values = c(
    "Macrophages" = "#F19294",
    "Neutrophils" = "#F5B375",
    "Cycling cells" = "#F3D3B0",
    "B cells" = "#D5E0ED",
    "Monocytes" = "#A4D38E",
    "T/NK cells" = "#E4E6E7"
  )) +
  theme_minimal(base_family = "Arial", base_size = 14) +
  theme(
    panel.grid = element_blank(),  # 去除所有网格线
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right"
  ) +
  labs(
    title = "Immune cell composition over time (Alluvial Flow)",
    x = "Timepoint", y = "Cell count", fill = "Cell type"
  )