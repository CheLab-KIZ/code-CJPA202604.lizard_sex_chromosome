library(monocle)
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(cowplot)
library(paletteer)
library(RColorBrewer)
library(Matrix)


work_dir <- "/workdir/PPN/monocle/"
setwd(work_dir)

print("Loading data...")
# 1. loading data
mat <- readMM("matrix.mtx")
cell_meta <- read.csv("cell_meta.csv", row.names = 1)
gene_meta <- read.csv("gene_meta.csv", row.names = 1)


gene_meta$gene_short_name <- rownames(gene_meta)


colnames(mat) <- rownames(cell_meta)
rownames(mat) <- rownames(gene_meta)

# 2. build CellDataSet objects
pd <- new("AnnotatedDataFrame", data = cell_meta)
fd <- new("AnnotatedDataFrame", data = gene_meta)

print("Creating CellDataSet...")


print("Creating CellDataSet...")

cds <- newCellDataSet(
  as(mat, "sparseMatrix"),
  phenoData = pd,
  featureData = fd,
  lowerDetectionLimit = 0.5,
  expressionFamily = negbinomial.size()
)

# ==========================================================
print("Estimating size factors...")

cds <- estimateSizeFactors(cds)

print("Estimating dispersions...")

cds <- estimateDispersions(cds)

# ==========================================================
### Use the 1,000 Pre-selected Highly Variable Genes
# ==========================================================

print("Loading 1000 highly variable genes...")

hvg_file <- "PP_cluster7_HVG1000.csv"

hvg <- read.csv(
  hvg_file,
  header = TRUE,
  stringsAsFactors = FALSE
)


hvg_genes <- hvg[[1]]


hvg_genes <- unique(hvg_genes[!is.na(hvg_genes)])

print(paste("Number of HVGs loaded:", length(hvg_genes)))

# ==========================================================
# ==========================================================

cds_genes <- rownames(fData(cds))

hvg_genes_use <- intersect(hvg_genes, cds_genes)

print(paste(
  "HVGs found in CDS:",
  length(hvg_genes_use)
))

print(paste(
  "HVGs not found in CDS:",
  length(setdiff(hvg_genes, cds_genes))
))


if (length(hvg_genes_use) < 100) {
  stop("Too few HVGs were found in CDS. Please check gene names.")
}

# ==========================================================
# ==========================================================

print("Setting ordering genes...")

cds <- setOrderingFilter(
  cds,
  ordering_genes = hvg_genes_use
)

print(paste(
  "Final number of ordering genes:",
  length(hvg_genes_use)
))

# ==========================================================
# ==========================================================

pdf(
  "Monocle2_HVG1000_ordering_genes.pdf",
  width = 7,
  height = 6
)

plot_ordering_genes(cds)

dev.off()

# ==========================================================
# ==========================================================

print("Reducing dimensions using DDRTree...")

cds <- reduceDimension(
  cds,
  max_components = 2,
  method = "DDRTree"
)

# ==========================================================
# ==========================================================

print("Ordering cells...")

cds <- orderCells(cds)

# ==========================================================
# ==========================================================



plot_cell_trajectory(
  cds,
  color_by = "merged_clusters"
)

dev.off()


saveRDS(
  cds,
  file = "PP_cluster7_HVG1000_monocle2_cds.rds"
)


print("Monocle 2 HVG1000 trajectory analysis done!")




#cds <- readRDS(
#  "./PP_cluster7_HVG1000_monocle2_cds.rds"
#)


# cluster========================



# ========================
# Sex
# ========================

sex_palette <- c(
  "PF" = "#994F88",
  "PM" = "#4575B4"
)


# ======================



# ========================
# 4. Pseudotime
# ========================

cds <- orderCells(cds, root_state = 5)
p2_mono <- plot_cell_trajectory(
  cds,
  color_by = "Pseudotime",
  cell_size = 3
)
p2_mono
ggsave(
  "./p2_pseudotime.pdf",
  p2_mono,
  width = 11.69,
  height = 8.27
)


p2_mono <- plot_cell_trajectory(
  cds,
  color_by = "Pseudotime",
  cell_size = 3
) +
  theme(legend.position = "none")


ggsave(
  "./p2_pseudotime-F.pdf",
  p2_mono,
  width = 11.69,
  height = 8.27
)



# ========================
# 5. Sex
# ========================

p4_mono <- plot_cell_trajectory(
  cds,
  color_by = "sex",
  cell_size = 3
) +
  scale_color_manual(values = sex_palette) +
  theme(legend.position = "right")
p4_mono
ggsave(
  "./p4_sex.pdf",
  p4_mono,
  width = 11.69,
  height = 8.27
)

p4_mono <- plot_cell_trajectory(
  cds,
  color_by = "sex",
  cell_size = 3
) +
  scale_color_manual(values = sex_palette) +
  theme(legend.position = "none")

ggsave(
  "./p4_sex-F.pdf",
  p4_mono,
  width = 11.69,
  height = 8.27
)




color3 <- c("#1f77b4",
            "#ff7f0e",
            "#279e68",
            "#d62728",
            "#aa40fc",
            "#8c564b",
            "#e377c2",
            "#b5bd61",
            "#17becf",
            "#aec7e8",
            "#ffbb78",
            "#98df8a"
)

p3_mono <- plot_cell_trajectory(cds, color_by = "batch", cell_size = 3) +
  theme(legend.position = "right") +
  scale_color_manual(values = color3)
p3_mono
ggsave(
  "./p3_batch.pdf",
  p3_mono,
  width = 11.69,
  height = 8.27
)

p3_mono <- plot_cell_trajectory(cds, color_by = "batch", cell_size = 3) +
  theme(legend.position = "none") +
  scale_color_manual(values = color3)

ggsave(
  "./p3_batch-F.pdf",
  p3_mono,
  width = 11.69,
  height = 8.27
)




p5_mono <- plot_cell_trajectory(cds, cell_size = 3) +
  theme(legend.position = "right") 

p5_mono
ggsave(
  "./p5_state.pdf",
  p5_mono,
  width = 11.69,
  height = 8.27
)

p5_mono <- plot_cell_trajectory(cds, cell_size = 3) +
  theme(legend.position = "none") 

ggsave(
  "./p5_state-F.pdf",
  p5_mono,
  width = 11.69,
  height = 8.27
)


color6 <- c("#ff7f0e",
            "#1f77b4",
            "#d62728",
            "#9467bd",
            "#2ca02c"
  
)


p6_mono <- plot_cell_trajectory(cds, color_by = "merged_clusters", cell_size = 3) +
  theme(legend.position = "right") +
  ggtitle("Filtered: Colored by celltype")+
  scale_color_manual(values = color6)

p6_mono
ggsave(
  "./p6_cell.pdf",
  p6_mono,
  width = 11.69,
  height = 8.27
)

p6_mono <- plot_cell_trajectory(cds, color_by = "merged_clusters", cell_size = 3) +
  theme(legend.position = "none") +
  scale_color_manual(values = color6)+
  ggtitle("Filtered: Colored by celltype")

ggsave(
  "./p6_cell-F.pdf",
  p6_mono,
  width = 11.69,
  height = 8.27
)

