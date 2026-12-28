library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)

# 每群最多 60 个细胞
set.seed(123)
cells_sub <- merged@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  group_by(cell_type) %>%
  slice_sample(n = 60) %>%
  pull(cell)

sub <- subset(merged, cells = cells_sub)
sub <- ScaleData(sub, features = genes_top5)

mat <- GetAssayData(sub, assay = "RNA", layer = "scale.data")[genes_top5, ]
mat[mat >  2] <-  2
mat[mat < -2] <- -2

cell_anno <- sub$cell_type
names(cell_anno) <- colnames(sub)

cell_levels <- unique(top_genes_anon$cluster)  # CT_xx 顺序
cell_anno   <- factor(cell_anno, levels = cell_levels)

n_type     <- length(cell_levels)
type_cols  <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(n_type),
                       cell_levels)

top_anno <- HeatmapAnnotation(
  CellType = cell_anno,
  col      = list(CellType = type_cols),
  show_legend = TRUE
)

gene_split <- factor(
  top_genes_anon$cluster[match(rownames(mat), top_genes_anon$gene)],
  levels = cell_levels
)

ht <- Heatmap(
  mat,
  name          = "Z-score",
  top_annotation = top_anno,
  col           = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  cluster_rows  = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp  = gpar(fontsize = 6, fontface = "italic"),
  row_split     = gene_split,
  column_split  = cell_anno,
  row_gap       = unit(0.3, "mm"),
  column_gap    = unit(0.5, "mm"),
  border        = FALSE,
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8))
)

pdf("Heatmap_markers_anonymized.pdf", width = 12, height = 10)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()