#!/usr/bin/env python
import warnings
warnings.filterwarnings("ignore")

import os
import numpy as np
import pandas as pd
import scanpy as sc
import anndata
import matplotlib.pyplot as plt
from matplotlib import colors

# ========================
# Paths
# ========================
adata_path = "/workdir/PV/analysis/PV_clustered_final_annotated.h5ad"

out_root = "/workdir/PV/sub"
os.makedirs(out_root, exist_ok=True)
gene_list_path = "/workdir/PV/genelist.txt"
outdir = "/workdir/PV/sub"


sc.settings.figdir = out_root

# ========================
# Load AnnData
# ========================
print("Loading AnnData...")
adata = anndata.read_h5ad(adata_path)
print(f"Total cells: {adata.n_obs}, genes: {adata.n_vars}")

# ========================
# Extract Supporting cells
# ========================
leiden_key = "cell_type"
cluster_id = "Supporting cells"             ###11 is the support cells
adata_11 = adata[adata.obs[leiden_key] == cluster_id].copy()
print(f"Supporting cells: {adata_11.n_obs}")

# ========================

# ========================
adata_11.layers["counts"] = adata_11.X.copy()

# ========================
# Feature Selection & Scaling (Fix applied)
# ========================

if 'log1p' in adata_11.uns:
    if 'base' not in adata_11.uns['log1p']:
        adata_11.uns['log1p']['base'] = None

sc.pp.highly_variable_genes(adata_11, n_top_genes=1000)
print("HVG number:", adata_11.var["highly_variable"].sum())

adata_11_hvg = adata_11[:, adata_11.var["highly_variable"]].copy()
sc.pp.scale(adata_11_hvg, max_value=10)


sc.tl.pca(adata_11_hvg, n_comps=15, random_state=0)
adata_11.obsm["X_pca"] = adata_11_hvg.obsm["X_pca"]

# ========================

# ========================

sc.pp.neighbors(adata_11, n_neighbors=15, n_pcs=15, random_state=0)

sc.tl.leiden(adata_11, resolution=0.5, key_added="paga_groups", random_state=0)


sc.tl.paga(adata_11, groups="paga_groups")
sc.pl.paga(adata_11, plot=False) 


sc.tl.umap(adata_11, init_pos="paga", min_dist=0.2, spread=0.2, random_state=0)


del adata_11.obs["paga_groups"]

# ========================
# Batch UMAP
# ========================
sc.pl.umap(
    adata_11,
    color="batch",
    title="Cluster 11 subpopulation (by batch)",
    save="_cluster_11_sub_batch.pdf",
    show=False
)

# ========================
# Subclustering: multiple resolutions
# ========================
sub_res = {
    "leiden_sub_01": 0.1,
    "leiden_sub_02": 0.2,
    "leiden_sub_03": 0.3,
    "leiden_sub_04": 0.4,
    "leiden_sub_05": 0.5,
    "leiden_sub_06": 0.6,
    "leiden_sub_08": 0.8,
    "leiden_sub_10": 1.0,
}

for key, r in sub_res.items():
    
    sc.tl.leiden(adata_11, resolution=r, key_added=key, random_state=0)
    sc.pl.umap(
        adata_11,
        color=key,
        legend_loc="on data",
        title=f"Subclustering ({key}, res={r})",
        save=f"_{key}.pdf",
        show=False
    )

# ========================
# Rank genes in leiden_sub_02 & 01
# ========================
sc.tl.rank_genes_groups(adata_11, groupby="leiden_sub_02", method="wilcoxon")
sc.pl.rank_genes_groups(adata_11, n_genes=20, sharey=False, save="_leiden_sub_02.pdf", show=False)

df_02 = sc.get.rank_genes_groups_df(adata_11, group=None)
df_02.to_csv(os.path.join(out_root, "cluster11_subcluster_markers-0.2.csv"), index=False)


sc.tl.rank_genes_groups(adata_11, groupby="leiden_sub_01", method="wilcoxon")
sc.pl.rank_genes_groups(adata_11, n_genes=20, sharey=False, save="_leiden_sub_01.pdf", show=False)

df_01 = sc.get.rank_genes_groups_df(adata_11, group=None)
df_01.to_csv(os.path.join(out_root, "cluster11_subcluster_markers-0.1.csv"), index=False)


# ========================
# Sex annotation
# ========================
pm_batches = ["VM30","VM32","VM34","VM36","VM37","VM41"]
pf_batches = ["VF30","VF32","VF34","VF36","VF37","VF41"]

PM_stages = ["VM30","VM32","VM34","VM36","VM37","VM41"]
PF_stages = ["VF30","VF32","VF34","VF36","VF37","VF41"]

adata_11.obs["sex"] = "other"
adata_11.obs.loc[adata_11.obs["batch"].isin(pm_batches), "sex"] = "VM"
adata_11.obs.loc[adata_11.obs["batch"].isin(pf_batches), "sex"] = "VF"

# ========================
# Subcluster UMAP by sex
# ========================
for sex in ["VM", "VF"]:
    sub = adata_11[adata_11.obs["sex"] == sex]
    sc.pl.umap(
        sub,
        color="leiden_sub_02",
        title=f"Cluster 11 subclusters ({sex})",
        legend_loc="on data",
        size=30,
        save=f"_cluster11_sub_{sex}.pdf",
        show=False
    )

# ========================
# NANOG expression UMAP
# ========================
for sex in ["VM", "VF"]:
    sub = adata_11[adata_11.obs["sex"] == sex]
    sc.pl.umap(
        sub,
        color="NANOG",
        vmin=0,
        vmax=1,
        cmap="inferno",
        size=25,
        title=f"NANOG ({sex})",
        save=f"_cluster11_NANOG_{sex}.pdf",
        show=False
    )

# ========================
# VM vs VF UMAP
# ========================
sc.pl.umap(
    adata_11,
    color="sex",
    palette={"VM": "#1f77b4", "VF": "#d62728", "other": "lightgrey"},
    size=25,
    title="Cluster 11: VM vs VF",
    save="_cluster_VM-VF.pdf",
    show=False
)

# ========================
# Save subclustered AnnData
# ========================
out_h5ad = os.path.join(out_root, "PV_cluster11_subclustered.h5ad")
adata_11.write_h5ad(out_h5ad)
print(f"Subclustered AnnData saved: {out_h5ad}")




# ======================================================
# Merge clusters
# ======================================================


adata_path = "/workdir/PV_cluster11_subclustered.h5ad"
print("Loading...")
adata = sc.read_h5ad(adata_path)

print(adata)
old = adata.obs["leiden_sub_05"].astype(str)

mapping = {
    "2":"1",
    "3":"1",
    "4":"1",
    "6":"1",
    "7":"1",
    "9":"1",
  
    "0":"2",
    "1":"2",
    "8":"3",
    "5":"4",
    
    "10":"5"
}

adata.obs["merged_cluster"] = old.map(mapping)
adata.obs["merged_cluster"] = pd.Categorical(
    adata.obs["merged_cluster"],
    categories=["1","2","3","4","5"],
    ordered=True
)

print(adata.obs["merged_cluster"].value_counts())

# ======================================================
# UMAP
# ======================================================

sc.pl.umap(
    adata,
    color="merged_cluster",
    legend_loc="on data",
    title="Merged clusters",
    save="_merged_cluster.pdf",
    show=False
)

# ======================================================
# Marker genes
# ======================================================

print("Running marker analysis...")

sc.tl.rank_genes_groups(
    adata,
    groupby="merged_cluster",
    method="wilcoxon"
)

# 全部marker

marker = sc.get.rank_genes_groups_df(
    adata,
    group=None
)

marker.to_csv(
    os.path.join(outdir,"merged_cluster_markers.csv"),
    index=False
)

print("Marker csv saved.")

# ======================================================
# Top5 genes
# ======================================================

top5 = (
    marker
    .groupby("group")
    .head(5)
)

top5.to_csv(
    os.path.join(outdir,"merged_cluster_top5.csv"),
    index=False
)

print(top5)

genes = top5["names"].tolist()

# 去重复，保持顺序
genes = list(dict.fromkeys(genes))

print(genes)

# ======================================================
# Bubble plot
# ======================================================

sc.pl.dotplot(
    adata,
    var_names=genes,
    groupby="merged_cluster",
    standard_scale="var",
    cmap="Reds",
    save="_merged_cluster_top5_dotplot.pdf",
    show=False
)

# ======================================================
# Heatmap（可选）
# ======================================================

sc.pl.rank_genes_groups_heatmap(
    adata,
    groupby="merged_cluster",
    n_genes=5,
    show_gene_labels=True,
    save="_merged_cluster_top5_heatmap.pdf",
    show=False
)

# ======================================================
# 保存h5ad
# ======================================================

outfile = os.path.join(
    outdir,
    "PV_cluster11_subclustered_merged.h5ad"
)

adata.write_h5ad(outfile)

print("===================================")
print("Finished!")
print(outfile)





# Marker genes
# ======================================================

marker_dict = {

    "Cluster1":[
        "ZFPM2",
        "TBX1",
        "ROBO2",
        "LHX9",
        "UNC5C"
    ],

    "Cluster2":[
        "CYP19A1",
        "LMX1A",
        "BNC2",
        "LEF1",
        "FSHR"
    ],

    "Cluster3":[
        "EFNA5",
        "STAR",
        "FDX1",
        "NR4A1"
    ],

    "Cluster4":[
        "MAP7D2",
        "TJP2",
        "CTNNA2",
        "NR5A2",
        "AMH"
    ],

    "Cluster5":[
        "WNT6",
        "CLU",
        "IGFBPL1",
        "PDGFA",
        "MME"
    ]

}

# ======================================================
# DotPlot
# ======================================================

print("Drawing DotPlot...")

sc.pl.dotplot(
    adata,
    var_names=marker_dict,
    groupby="merged_cluster",
    standard_scale="var",
    cmap="Reds",
    dendrogram=False,
    figsize=(10,6),
    save="_selected_marker_dotplot.pdf",
    show=False
)

# ======================================================
# Heatmap
# ======================================================

print("Drawing Heatmap...")

sc.pl.heatmap(
    adata,
    var_names=marker_dict,
    groupby="merged_cluster",
    cmap="RdBu_r",
    standard_scale="var",
    swap_axes=False,
    save="_selected_marker_heatmap.pdf",
    show=False
)

# ======================================================
# MatrixPlot
# ======================================================

print("Drawing MatrixPlot...")

sc.pl.matrixplot(
    adata,
    var_names=marker_dict,
    groupby="merged_cluster",
    standard_scale="var",
    cmap="Reds",
    dendrogram=False,
    figsize=(10,6),
    save="_selected_marker_matrixplot.pdf",
    show=False
)

# ======================================================

# ======================================================

print("Drawing Violin plots...")

for cluster, genes in marker_dict.items():

    sc.pl.violin(
        adata,
        keys=genes,
        groupby="merged_cluster",
        stripplot=False,
        rotation=90,
        save=f"_{cluster}_violin.pdf",
        show=False
    )

print("======================================")
print("Finished!")
print("Results saved in:")
print(outdir)