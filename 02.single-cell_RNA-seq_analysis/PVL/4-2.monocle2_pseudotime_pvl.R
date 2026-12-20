library(monocle)
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(cowplot)
library(paletteer)
library(RColorBrewer)

setwd("/workdir/PV/monocle")

library(Matrix)

# ========================


counts <- t(readMM("counts.mtx"))
meta <- read.csv("metadata.csv", row.names=1)
genes <- read.csv("gene_names.csv", row.names=1)

rownames(counts) <- rownames(genes)
colnames(counts) <- rownames(meta)

# ========================
# ========================
pd <- new("AnnotatedDataFrame", data = meta)
fd <- new("AnnotatedDataFrame", data = genes)


cds <- newCellDataSet(as(counts, "sparseMatrix"),
                      phenoData = pd,
                      featureData = fd,
                      expressionFamily = negbinomial.size())

# ========================

# ========================
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)


disp_table <- dispersionTable(cds)
ordering_genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
cds <- setOrderingFilter(cds, ordering_genes)

# ========================
cds <- reduceDimension(cds, max_components = 2, method = 'DDRTree')
cds <- orderCells(cds)




saveRDS(cds, file = "Monocle2_cds.rds")




#cds <- readRDS("Monocle2_cds.rds")


unique(pData(cds)$merged_cluster)


pData(cds)$merged_cluster <- factor(
  pData(cds)$merged_cluster
)


class(pData(cds)$merged_cluster)


# ========================
# Cluster
# ========================

my_color_palette <- c(
  "1" = "#1f77b4",
  "2" = "#ff7f0e",
  "3" = "#2ca02c",
  "4" = "#d62728",
  "5" = "#9467bd"
)


# ========================
# Sex
# ========================

sex_palette <- c(
  "VF" = "#994F88",
  "VM" = "#4575B4"
)


# ========================
# ========================

p1_mono <- plot_cell_trajectory(
  cds,
  color_by = "merged_cluster",
  cell_size = 3
) +
  scale_color_manual(values = my_color_palette) +
  theme(legend.position = "right")

ggsave(
  "./p1_clusters.pdf",
  p1_mono,
  width = 11.69,
  height = 8.27
)

p1_mono <- plot_cell_trajectory(
  cds,
  color_by = "merged_cluster",
  cell_size = 3
) +
  scale_color_manual(values = my_color_palette) +
  theme(legend.position = "none")

ggsave(
  "./p1_clusters_F.pdf",
  p1_mono,
  width = 11.69,
  height = 8.27
)




# ========================
# Pseudotime
# ========================

p2_mono <- plot_cell_trajectory(
  cds,
  color_by = "Pseudotime",
  cell_size = 3
)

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



