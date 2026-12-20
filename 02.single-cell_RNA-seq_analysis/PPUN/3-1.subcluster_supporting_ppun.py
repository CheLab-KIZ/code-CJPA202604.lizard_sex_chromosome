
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
adata_path = "/workdir/PPN/cluster/PPN_final_annotated.h5ad"

out_root = "/workdir/PPN/sub"
os.makedirs(out_root, exist_ok=True)
gene_list_path = "/workdir/PPN/genelist.txt"
outdir = "/workdir/PPN/sub"

# 设置 Scanpy 图片输出路径
sc.settings.figdir = out_root

# ========================
# Load AnnData
# ========================
print("Loading AnnData...")
adata = anndata.read_h5ad(adata_path)
print(f"Total cells: {adata.n_obs}, genes: {adata.n_vars}")

# ========================
# Extract cluster 11
# ========================
leiden_key = "cell_type"
cluster_id = "Supporting cells"
adata_9 = adata[adata.obs[leiden_key] == cluster_id].copy()
print(f"Cluster Supporting cells: {adata_9.n_obs}")

# ========================

adata_9.layers["counts"] = adata_9.X.copy()

# ========================
# Feature Selection & Scaling (Fix applied)
# ========================

if 'log1p' in adata_9.uns:
    if 'base' not in adata_9.uns['log1p']:
        adata_9.uns['log1p']['base'] = None


sc.pp.highly_variable_genes(adata_9, n_top_genes=1000)
print("HVG number:", adata_9.var["highly_variable"].sum())

adata_9_hvg = adata_9[:, adata_9.var["highly_variable"]].copy()
sc.pp.scale(adata_9_hvg, max_value=10)


sc.tl.pca(adata_9_hvg, n_comps=15, random_state=0)
adata_9.obsm["X_pca"] = adata_9_hvg.obsm["X_pca"]

# ========================
#
# ========================

sc.pp.neighbors(adata_9, n_neighbors=25, n_pcs=15, random_state=0)


sc.tl.leiden(adata_9, resolution=0.5, key_added="paga_groups", random_state=0)


sc.tl.paga(adata_9, groups="paga_groups")
sc.pl.paga(adata_9, plot=False) # 不画图，只生成坐标


sc.tl.umap(adata_9, init_pos="paga", min_dist=0.6, spread=0.8, random_state=0)


del adata_9.obs["paga_groups"]

# ========================

# ========================
sc.pl.umap(
    adata_9,
    color="batch",
    title="Cluster 7 subpopulation (by batch)",
    save="_cluster_7_sub_batch.pdf",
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
   
    sc.tl.leiden(adata_9, resolution=r, key_added=key, random_state=0)
    sc.pl.umap(
        adata_9,
        color=key,
        legend_loc="on data",
        title=f"Subclustering ({key}, res={r})",
        save=f"_{key}.pdf",
        show=False
    )

# ========================
# Rank genes in leiden_sub_02 & 01
# ========================
sc.tl.rank_genes_groups(adata_9, groupby="leiden_sub_02", method="wilcoxon")
sc.pl.rank_genes_groups(adata_9, n_genes=20, sharey=False, save="_leiden_sub_02.pdf", show=False)

df_02 = sc.get.rank_genes_groups_df(adata_9, group=None)
df_02.to_csv(os.path.join(out_root, "cluster7_subcluster_markers-0.2.csv"), index=False)


sc.tl.rank_genes_groups(adata_9, groupby="leiden_sub_01", method="wilcoxon")
sc.pl.rank_genes_groups(adata_9, n_genes=20, sharey=False, save="_leiden_sub_01.pdf", show=False)

df_01 = sc.get.rank_genes_groups_df(adata_9, group=None)
df_01.to_csv(os.path.join(out_root, "cluster7_subcluster_markers-0.1.csv"), index=False)


# ========================

# Save subclustered AnnData
# ========================
out_h5ad = os.path.join(out_root, "PP_cluster7_subclustered.h5ad")
adata_9.write_h5ad(out_h5ad)
print(f"Subclustered AnnData saved: {out_h5ad}")


print(f"Total cells: {adata.n_obs}, genes: {adata.n_vars}")




adata_path = "/workdir/PPN/sub/PP_cluster7_subclustered.h5ad"

out_root = "/workdir/PPN/sub"
os.makedirs(out_root, exist_ok=True)


sc.settings.figdir = out_root

# ========================
# Load AnnData
# ========================
print(f"Loading AnnData from {adata_path}...")
adata = anndata.read_h5ad(adata_path)
# ========================
# Merge Cluster 5 into 0
# ========================
print("Merging cluster 5 into cluster 0 based on 'leiden_sub_02' resolution...")


adata.obs["merged_clusters"] = adata.obs["leiden_sub_02"].astype(str)


adata.obs.loc[adata.obs["merged_clusters"] == "2", "merged_clusters"] = "1"
adata.obs.loc[adata.obs["merged_clusters"] == "5", "merged_clusters"] = "4"
adata.obs.loc[adata.obs["merged_clusters"] == "7", "merged_clusters"] = "1"


sorted_cats = sorted(adata.obs["merged_clusters"].unique(), key=int)
adata.obs["merged_clusters"] = pd.Categorical(
    adata.obs["merged_clusters"], 
    categories=sorted_cats, 
    ordered=True
)

print(f"New clusters after merging: {list(adata.obs['merged_clusters'].cat.categories)}")


out_h5ad = os.path.join(out_root, "PP_cluster7_re-merged.h5ad")
adata.write_h5ad(out_h5ad)


print("Swapping cluster colors...")

clusters = list(adata.obs["merged_clusters"].cat.categories)

if "merged_clusters_colors" not in adata.uns:
    
    sc.pl.umap(adata, color="merged_clusters", show=False)
    
old_colors = adata.uns["merged_clusters_colors"]


color_dict = dict(zip(clusters, old_colors))
new_color_dict = color_dict.copy()


new_color_dict["1"] = color_dict["0"]  
new_color_dict["0"] = color_dict["1"]  
new_color_dict["4"] = color_dict["6"]  
new_color_dict["6"] = color_dict["3"]  
new_color_dict["3"] = color_dict["4"]  


adata.uns["merged_clusters_colors"] = [new_color_dict[c] for c in clusters]

# ========================
# Redraw UMAP
# ========================
print("Redrawing UMAP with swapped colors...")
sc.pl.umap(
    adata,
    color="merged_clusters",
    legend_loc="right margin",  
    title="Merged Clusters (Recolored)",
    save="_merged_clusters_recolored.pdf", 
    show=False
)

print("UMAP recoloring completed successfully! Please check the PDF.")


marker_genes = {

    '1': ['ZFPM2', 'TBX1', 'ROBO2', 'LHX9', 'UNC5C'],

    '0': ['CYP19A1', 'LMX1A', 'BNC2'],

    '6': ['LEF1','FSHR', 'PODXL', 'EFNA5'],

    '4': ['TOP2A', 'CLDN11', 'IGSF11', 'AMH'],

    '3': ['NR5A2', 'SYNE2', 'TJP2', 'MAP7D2', 'CLU']
}


# ==========check gene ==========
valid_markers = {}

for cluster, genes in marker_genes.items():

    valid = [g for g in genes if g in adata.var_names]
    missing = [g for g in genes if g not in adata.var_names]

    if missing:
        print(f"warning：Cluster {cluster} gene {missing} cannot find")

    valid_markers[cluster] = valid


cluster_order = ['1', '0', '6', '4', '3']


adata.obs['merged_clusters'] = adata.obs['merged_clusters'].astype(str)


adata.obs['merged_clusters'] = pd.Categorical(
    adata.obs['merged_clusters'],
    categories=cluster_order,
    ordered=True
)


print(adata.obs['merged_clusters'].cat.categories)


sc.pl.dotplot(
    adata,
    var_names=valid_markers,
    groupby='merged_clusters',
    standard_scale='var',
    smallest_dot=2,
    title='Marker Genes across Clusters',
    save='_dotplot_markers_PP-sub.pdf',
    show=False
)



