# ============================================================
# Single-cell RNA-seq analysis pipeline (simplified)
# Author: <YOUR_NAME>
# ============================================================

# ---- 0. Environment ----
library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(monocle3)
library(CytoTRACE2)

setwd("<PROJECT_DIR>/data")

# ============================================================
# 1. Load & merge datasets
# ============================================================
se_list <- readRDS("<DATA_DIR>/seurat_list.rds")
extra   <- readRDS("<DATA_DIR>/extra_sample.rds")
se_list[[length(se_list) + 1]] <- extra

# Merge with cell prefixes
sample_ids <- paste0("sample", seq_along(se_list))
merged <- merge(se_list[[1]],
                y = se_list[2:length(se_list)],
                add.cell.ids = sample_ids)

# ============================================================
# 2. Quality control
# ============================================================
merged[["percent.mt"]] <- PercentageFeatureSet(merged, pattern = "^MT-")

merged <- subset(merged,
                 subset = nFeature_RNA > 200 &
                          nFeature_RNA < 2500 &
                          percent.mt   < 5)

# ============================================================
# 3. Normalization, HVG, scaling, PCA
# ============================================================
merged <- NormalizeData(merged)
merged <- FindVariableFeatures(merged, nfeatures = 2000)
merged <- ScaleData(merged)
merged <- RunPCA(merged, features = VariableFeatures(merged))

# ============================================================
# 4. Batch correction with Harmony
# ============================================================
merged <- RunHarmony(merged, group.by.vars = "orig.ident")

merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:30)
merged <- FindClusters(merged, resolution = 3)
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:30)

DimPlot(merged, reduction = "umap", group.by = "orig.ident", label = TRUE)

# ============================================================
# 5. Sample metadata standardization
# ============================================================
# Map raw sample IDs to standardized stage labels
stage_map <- c("sample1" = "S1", "sample2" = "S2")  # <-- replace with actual mapping

new_ident <- merged$orig.ident
for (old in names(stage_map)) {
  new_ident[new_ident == old] <- stage_map[old]
}
merged$orig.ident <- new_ident

# ============================================================
# 6. Cluster marker detection
# ============================================================
merged <- JoinLayers(merged, assay = "RNA")
Idents(merged) <- "seurat_clusters"

markers <- FindAllMarkers(merged,
                          only.pos        = TRUE,
                          min.pct         = 0.25,
                          logfc.threshold = 0.25,
                          test.use        = "wilcox")

top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10) %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(top_markers, "cluster_markers_top10.csv", row.names = FALSE)

# ============================================================
# 7. Cell type annotation
# ============================================================
# NOTE: full annotation table removed for brevity
# Each cluster was manually annotated using canonical markers.
#
# cluster_annotation <- c(
#   "0"  = "<TYPE_A>",
#   "1"  = "<TYPE_B>",
#   ...
# )
# ============================================================
# Cluster -> cell-type annotation (ANONYMIZED)
# Same CT_xx  => same cell type (multiple clusters merged)
# CT_01..CT_40 => 40 distinct types among 63 clusters
# ============================================================

cluster_annotation_anon <- c(
  # --- type 1: 2 clusters (0, 1) ---
  "0"  = "CT_01", "1"  = "CT_01",

  # --- type 2: 2 clusters (2, 25) ---
  "2"  = "CT_02", "25" = "CT_02",

  # --- single-cluster types ---
  "3"  = "CT_03",   # Metanephros
  "4"  = "CT_04",   # Neural Stem Cell
  "5"  = "CT_05",   # Hepatic Stem Cells

  # --- type 6: 2 clusters (6, 24) ---
  "6"  = "CT_06", "24" = "CT_06",

  "7"  = "CT_07",   # Neural Crest

  # --- type 8: 5 clusters (8, 11, 20, 26, 28) ---
  "8"  = "CT_08", "11" = "CT_08", "20" = "CT_08",
  "26" = "CT_08", "28" = "CT_08",

  "9"  = "CT_09",   # Mesoderm Deri Early Msc
  "10" = "CT_10",   # Cardiac Progenitors
  "12" = "CT_12",   # Cardiac Mesoderm

  # --- type 13: 2 clusters (13, 17) ---
  "13" = "CT_13", "17" = "CT_13",

  # --- type 14: 2 clusters (14, 46) ---
  "14" = "CT_14", "46" = "CT_14",

  "15" = "CT_15",   # Muscle Cells

  # --- type 16: 3 clusters (16, 19, 21) ---
  "16" = "CT_16", "19" = "CT_16", "21" = "CT_16",

  # --- type 18: 2 clusters (18, 32) ---
  "18" = "CT_18", "32" = "CT_18",

  "22" = "CT_22",   # Trophoblast Cells
  "23" = "CT_23",   # Ventricular CM

  # --- type 27: 3 clusters (27, 33, 55) ---
  "27" = "CT_27", "33" = "CT_27", "55" = "CT_27",

  "29" = "CT_29",   # Epithelial cells
  "30" = "CT_30",   # Endoderm

  # --- type 31: 2 clusters (31, 37) ---
  "31" = "CT_31", "37" = "CT_31",

  "34" = "CT_34",   # Fetal Hepatocytes
  "35" = "CT_35",   # Neural Crest Cells

  # --- type 36: 3 clusters (36, 47, 61) ---
  "36" = "CT_36", "47" = "CT_36", "61" = "CT_36",

  "38" = "CT_38",   # Neural Mesodermal Progenitors
  "39" = "CT_39",   # Mesendoderm
  "40" = "CT_40",   # Myoblasts
  "41" = "CT_41",   # Somite Sclerotome

  # --- type 42: unknown (42, 62) ---
  "42" = "CT_42", "62" = "CT_42",

  "43" = "CT_43",   # Chondrocytes
  "44" = "CT_44",   # Erythroid Cells
  "45" = "CT_45",   # Cardiac Fibroblasts
  "48" = "CT_48",   # Primitive Streak

  # --- type 49: 4 clusters (49, 57, 58, 60) ---
  "49" = "CT_49", "57" = "CT_49", "58" = "CT_49", "60" = "CT_49",

  "50" = "CT_50",   # Mesenchymal progenitor cells
  "51" = "CT_51",   # Primordial Germ Cells
  "52" = "CT_52",   # Macrophages
  "53" = "CT_53",   # Multi-Organ Primordia
  "54" = "CT_54",   # Hematopoietic Progenitor Cells
  "56" = "CT_56",   # Sinoatrial Node
  "59" = "CT_59"    # Heart Endothelial Cells
)

# ---- Apply annotation ----
cluster_ids <- as.character(merged$seurat_clusters)
cell_type   <- cluster_annotation_anon[cluster_ids]
names(cell_type) <- colnames(merged)

merged <- AddMetaData(merged, metadata = cell_type, col.name = "cell_type")
Idents(merged) <- "cell_type"

table(merged$cell_type, useNA = "ifany")
#
# merged <- AddMetaData(merged,
#                       metadata = cluster_annotation[as.character(merged$seurat_clusters)],
#                       col.name = "cell_type")
# Idents(merged) <- "cell_type"

# ============================================================
# 8. Pseudotime analysis (Monocle3)
# ============================================================
# Subsample per cell type to control memory
set.seed(123)
cells_sub <- unlist(lapply(
  split(rownames(merged@meta.data), merged$cell_type),
  function(x) sample(x, min(length(x), 300))
))
sub <- subset(merged, cells = cells_sub)
sub <- JoinLayers(sub, assay = "RNA")

counts   <- GetAssayData(sub, assay = "RNA", layer = "counts")
gene_meta <- data.frame(gene_short_name = rownames(counts),
                        row.names      = rownames(counts))

cds <- new_cell_data_set(counts,
                         cell_metadata = sub@meta.data,
                         gene_metadata = gene_meta)
rm(counts); gc()

cds <- preprocess_cds(cds, num_dim = 30)
cds <- reduce_dimension(cds, reduction_method = "UMAP")

# Reuse Seurat UMAP embedding for consistency
reducedDims(cds)$UMAP <- Embeddings(sub, "umap")

cds <- cluster_cells(cds, reduction_method = "UMAP",
                     resolution = 1e-3, random_seed = 123)
cds <- learn_graph(cds, use_partition = TRUE)

# Root selection: pick earliest cells (e.g. by external potency score)
root_cells <- names(sort(sub$potency_score, na.last = NA))[1:50]

closest_vertex <- as.matrix(
  cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[
    colnames(cds), , drop = FALSE])

root_node <- names(which.max(table(closest_vertex[root_cells, ])))
cds <- order_cells(cds, root_pr_nodes = root_node)

p1 <- plot_cells(cds,
                 color_cells_by = "pseudotime",
                 label_leaves     = TRUE,
                 label_branch_points = TRUE,
                 cell_size = 0.6)
print(p1)

saveRDS(cds, "cds_reference.rds")

# ============================================================
# 9. Differentiation potency (CytoTRACE2, chunked)
# ============================================================
# Chunk cells to fit memory limits; stratified by cell_type
set.seed(123)
chunk_size <- 20000
meta <- merged@meta.data
meta$cell <- rownames(meta)

meta <- meta %>% group_by(cell_type) %>% slice_sample(prop = 1) %>% ungroup()

n_chunks <- ceiling(nrow(meta) / chunk_size)
meta$chunk <- NA_integer_
for (ct in unique(meta$cell_type)) {
  idx <- which(meta$cell_type == ct)
  meta$chunk[idx] <- rep(1:n_chunks, length.out = length(idx))
}

results_list <- vector("list", n_chunks)

for (i in seq_len(n_chunks)) {
  cells_i <- meta$cell[meta$chunk == i]
  sub_i   <- subset(merged, cells = cells_i)
  sub_i   <- JoinLayers(sub_i, assay = "RNA")

  counts_i <- GetAssayData(sub_i, assay = "RNA", layer = "counts")

  res_i <- tryCatch(
    cytotrace2(counts_i, is_seurat = FALSE, species = "human"),
    error = function(e) NULL
  )

  if (!is.null(res_i)) {
    results_list[[i]] <- data.frame(
      cell      = rownames(res_i),
      score_raw = res_i$CytoTRACE2_Score,
      chunk     = i
    )
  }
  rm(sub_i, counts_i, res_i); gc()
}

all_res <- do.call(rbind, results_list)
all_res <- all_res %>%
  group_by(chunk) %>%
  mutate(score_pct = rank(score_raw, ties.method = "average") / n()) %>%
  ungroup() %>%
  mutate(CytoTRACE2_Score = (rank(score_pct, ties.method = "average") - 1) /
                             (n() - 1))

rownames(all_res) <- all_res$cell
merged$CytoTRACE2_Score <- all_res[colnames(merged), "CytoTRACE2_Score"]

# ============================================================
# 10. Visualization
# ============================================================
FeaturePlot(merged,
            features = "CytoTRACE2_Score",
            reduction = "umap",
            cols = c("lightgrey", "red"),
            pt.size = 0.3,
            raster = TRUE)

DimPlot(merged, reduction = "umap",
        group.by = "cell_type",
        label = TRUE, repel = TRUE, raster = TRUE)

# ============================================================
# 11. Save
# ============================================================
saveRDS(merged, "merged_processed.rds")