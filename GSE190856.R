library(Seurat)
library(ggplot2)
library(patchwork)

# Step 1: 读取两个样本数据
ctrl.data <- Read10X(data.dir = "/Users/joshuanoah/Downloads/download 2/H003 SS Wild-type")
sepsis.data <- Read10X(data.dir = "/Users/joshuanoah/Downloads/download 2/H004 3 days post CLP Wild-type")

# Step 2: 创建 Seurat 对象，并添加分组信息
ctrl <- CreateSeuratObject(counts = ctrl.data, project = "Control", min.cells = 1, min.features = 200)
sepsis <- CreateSeuratObject(counts = sepsis.data, project = "Sepsis", min.cells = 1, min.features = 200)
ctrl$group <- "Control"
sepsis$group <- "Sepsis"

# Step 3: 合并两个样本
combined <- merge(ctrl, y = sepsis, add.cell.ids = c("Control", "Sepsis"), project = "Merged")

# Step 4: 线粒体比例计算 + 质控过滤
combined[["percent.mt"]] <- PercentageFeatureSet(combined, pattern = "^MT-")
combined <- subset(combined, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
                     nCount_RNA < 40000 & percent.mt < 20)

# Step 5: 移除线粒体基因
mt.genes <- grep("^MT-", rownames(combined), value = TRUE)
combined <- combined[!(rownames(combined) %in% mt.genes), ]

# Step 6: 归一化 + 高变基因 + PCA
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)
combined <- ScaleData(combined)
combined <- RunPCA(combined, features = VariableFeatures(combined))

# Step 7: 聚类 + UMAP
combined <- FindNeighbors(combined, dims = 1:10)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, dims = 1:10)

# Step 8: UMAP 按组分图（统一坐标系下，左右对比展示）
DimPlot(combined, reduction = "umap", split.by = "group", pt.size = 0.6) +
  plot_layout(ncol = 2) +
  plot_annotation(title = "UMAP: Control (left) vs Sepsis (right)")
# Step 9: 运行 FindAllMarkers
combined <- JoinLayers(combined)
markers <- FindAllMarkers(combined, 
                          only.pos = TRUE,        # 只保留上调的marker
                          min.pct = 0.25,         # 至少25%的细胞表达
                          logfc.threshold = 0.25, # logFC > 0.25
                          test.use = "bimod")     # 与文献一致的bimod方法

# 删除cluster 6、8、11的细胞
combined <- subset(combined, idents = c("6", "8", "11"), invert = TRUE)
# 创建一个映射关系
new.cluster.ids <- c(
  "0" = "Macrophages",
  "1" = "Macrophages",
  "2" = "Macrophages",
  "3" = "Macrophages",
  "4" = "Neutrophils",
  "5" = "Cycling cells",
  "7" = "Monocytes",
  "9" = "B cells",
  "10" = "NK/T cells"
)

# 设置新的 cell type 标签
combined$celltype <- plyr::mapvalues(
  x = Idents(combined),
  from = names(new.cluster.ids),
  to = new.cluster.ids
)

# 确保新的分类设置为当前 ident
Idents(combined) <- "celltype"
DimPlot(combined, reduction = "umap", group.by = "celltype", label = TRUE, pt.size = 0.6) +
  ggtitle("UMAP by Annotated Cell Types")
library(Seurat)
library(ggplot2)
library(patchwork)  # 确保加载

DimPlot(combined, reduction = "umap", split.by = "group", pt.size = 0.6) +
  plot_layout(ncol = 2) +
  plot_annotation(title = "UMAP: Control (left) vs Sepsis (right)")

celltype_colors <- c(
  "Macrophages"    = "#F19294",
  "Neutrophils"    = "#F5B375",
  "Cycling cells"  = "#F3D3B0",
  "B cells"        = "#D5E0ED",
  "Monocytes"      = "#A4D38E",
  "NK/T cells"     = "#E4E6E7"
)
library(Seurat)
library(ggplot2)
library(patchwork)

DimPlot(combined, reduction = "umap", group.by = "celltype", split.by = "group", 
        cols = celltype_colors, pt.size = 0.6) +
  plot_layout(ncol = 2) +
  plot_annotation(title = "UMAP: Control (left) vs Sepsis (right)")

# 1. 获取表达数据
tmem_expr <- FetchData(combined, vars = "Tmem173")

# 2. 创建表达标签（是否表达）
combined$Tmem173_Positive <- tmem_expr$Tmem173 > 0

# 3. 设置颜色（灰色 + 暗红色）
my_cols <- c("FALSE" = "gray80", "TRUE" = "firebrick")

# 4. 分组展示 Control / Sepsis
DimPlot(combined,
        group.by = "Tmem173_Positive",
        split.by = "orig.ident",
        cols = my_cols,
        pt.size = 0.6) +
  ggtitle("STING (Tmem173) Expression in Control vs Sepsis") +
  theme(plot.title = element_text(hjust = 0.5))
