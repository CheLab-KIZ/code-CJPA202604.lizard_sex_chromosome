#### Manual Cluster Refinement, Differential Expression Analysis, UMAP Visualization, Cell Proportion Analysis, and Final Cell Type Annotation

import scanpy as sc
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import scrublet as scr
import samalg as sam
import scipy.sparse as sp 
import os

#====================================================
# loading data
#====================================================

adata = sc.read_h5ad(
    "/workdir/PV/cluster/PV_clustered.h5ad"
)

print(adata)

out_dir = '/workdir/PV/cluster'
os.makedirs(out_dir, exist_ok=True)


##### Initial clustering at global resolution
res_list = [0.05, 0.1, 0.15, 0.2, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8]

for res in res_list:
    print(f"\n===== Leiden clustering (resolution={res}) =====")
    leiden_key = f'leiden_{res}'
    sc.tl.leiden(adata, resolution=res, key_added=leiden_key)
    sc.pl.umap(adata, color=[leiden_key, 'batch'], legend_loc='on data', save=f'_leiden_{res}.pdf')

    
    sc.tl.rank_genes_groups(adata, groupby=leiden_key, method='wilcoxon', key_added=f'rank_genes_{res}')
    rank_genes_df = sc.get.rank_genes_groups_df(adata, group=None, key=f'rank_genes_{res}')
    out_csv = os.path.join(out_dir, f'PV_rank_genes_leiden_{res}_ALLgenes.csv')
    rank_genes_df.to_csv(out_csv, index=False)
    print(f"results saved: {out_csv}")



#====================================================
# Subclustering a heterogeneous cluster
#====================================================

sub7 = adata[
    adata.obs["leiden_0.3"] == "7"
].copy()

print(sub7)

sc.pp.neighbors(
    sub7,
    use_rep="X_harmony",
    n_neighbors=15,
    n_pcs=30
)

sc.tl.leiden(
    sub7,
    resolution=0.1,
    key_added="sub_leiden"
)

print("Cluster7 subclusters:")
print(sub7.obs["sub_leiden"].value_counts().sort_index())


sc.tl.umap(sub7)

sc.pl.umap(
    sub7,
    color="sub_leiden",
    legend_loc="on data",
    title="Cluster7 Subcluster"
)

#====================================================
#====================================================

sub16 = adata[
    adata.obs["leiden_0.3"] == "16"
].copy()

print(sub16)

sc.pp.neighbors(
    sub16,
    use_rep="X_harmony",
    n_neighbors=15,
    n_pcs=30
)

sc.tl.leiden(
    sub16,
    resolution=0.1,
    key_added="sub_leiden"
)

print("Cluster16 subclusters:")
print(sub16.obs["sub_leiden"].value_counts().sort_index())


sc.tl.umap(sub16)

sc.pl.umap(
    sub16,
    color="sub_leiden",
    legend_loc="on data",
    title="Cluster16 Subcluster"
)

#====================================================
#====================================================

adata.obs["cluster_refined"] = adata.obs["leiden_0.3"].astype(str)

# cluster7
adata.obs.loc[
    sub7.obs.index,
    "cluster_refined"
] = (
    "7_" +
    sub7.obs["sub_leiden"].astype(str)
)

# cluster16
adata.obs.loc[
    sub16.obs.index,
    "cluster_refined"
] = (
    "16_" +
    sub16.obs["sub_leiden"].astype(str)
)

#====================================================
#====================================================

print(
    adata.obs["cluster_refined"]
    .value_counts()
    .sort_index()
)


#====================================================
#====================================================

outdir = "/workdir/PV/analysis/"

os.makedirs(outdir, exist_ok=True)

adata.write_h5ad(
    os.path.join(
        outdir,
        "PV_clustered_refined.h5ad"
    )
)


#====================================================
#====================================================

adata.obs["cluster_merge"] = adata.obs["cluster_refined"].astype(str)

adata.obs.loc[
    adata.obs["cluster_merge"]=="16_2",
    "cluster_merge"
] = "16_1"

# 合并7_2到7_1
adata.obs.loc[
    adata.obs["cluster_merge"]=="7_2",
    "cluster_merge"
] = "7_1"

print("\nMerged cluster:")
print(
    adata.obs["cluster_merge"]
    .value_counts()
)

#====================================================
#====================================================

cluster_size = (
    adata.obs["cluster_merge"]
    .value_counts()
)

print(cluster_size)

cluster_order = cluster_size.index.tolist()

mapping = {
    cluster:str(i+1)
    for i,cluster in enumerate(cluster_order)
}

print(mapping)

adata.obs["cluster_final"] = (
    adata.obs["cluster_merge"]
    .map(mapping)
)

print("\nFinal cluster size:")

print(
    adata.obs["cluster_final"]
    .value_counts()
)

#====================================================
#====================================================

adata.write_h5ad(
    os.path.join(
        outdir,
        "PV_clustered_final.h5ad"
    )
)


adata.obs["cluster_merge2"] = adata.obs["cluster_final"].astype(str)

merge_dict = {
    "19": "1",
    "13": "2",
    "6": "3",
    "7": "5",
    "16": "5",
    "12": "9",
    "15": "14",
}

adata.obs["cluster_merge2"] = (
    adata.obs["cluster_merge2"]
    .replace(merge_dict)
)

print("\nMerged cluster:")
print(adata.obs["cluster_merge2"].value_counts())

# ====================================================
# ====================================================

cluster_size = (
    adata.obs["cluster_merge2"]
    .value_counts()
)

cluster_order = cluster_size.index.tolist()

mapping = {
    c: f"cluster{i+1}"
    for i, c in enumerate(cluster_order)
}

adata.obs["clusterall"] = (
    adata.obs["cluster_merge2"]
    .map(mapping)
)

print("\nFinal cluster:")
print(adata.obs["clusterall"].value_counts())

# ====================================================
# 4. UMAP
# ====================================================

sc.pl.umap(
    adata,
    color="clusterall",
    legend_loc="on data",
    frameon=False,
    size=8,
    save="_clusterall_ondata.pdf"
)

sc.pl.umap(
    adata,
    color="clusterall",
    legend_loc="right margin",
    legend_fontsize=9,
    frameon=False,
    size=8,
    save="_clusterall_rightmargin.pdf"
)

# ====================================================
# 
# ====================================================
print("Running marker analysis...")

sc.tl.rank_genes_groups(
    adata,
    groupby="clusterall",
    method="wilcoxon",
    pts=True,
    key_added="clusterall_marker"
)

marker = sc.get.rank_genes_groups_df(
    adata,
    group=None,
    key="clusterall_marker"
)

marker.to_csv(
    os.path.join(outdir, "clusterall_marker.tsv"),
    sep="\t",
    index=False
)


# ====================================================

adata.write_h5ad(
    os.path.join(outdir, "PV_clustered_clusterall.h5ad")
)


cluster_palette = {
    'cluster1': '#1f77b4', 'cluster2': '#279e68', 'cluster3': '#d62728', 'cluster4': '#ff7f0e', 
    'cluster5': '#8c564b', 'cluster6': '#ffbb78', 'cluster7': '#b5bd61', 'cluster8': '#98df8a', 
    'cluster9': '#17becf', 'cluster10': '#aec7e8', 'cluster11': '#e377c2', 'cluster12': '#ff9896', 
    'cluster13': '#c49c94', 'cluster14': '#c5b0d5'
}


actual_clusters = adata.obs['clusterall'].cat.categories
current_cluster_palette = {str(cat): cluster_palette[str(cat)] for cat in actual_clusters if str(cat) in cluster_palette}

sc.pl.umap(
    adata, 
    color='clusterall', 
    palette=current_cluster_palette,
    legend_loc='right margin',       
    title='PV Clusters',
    save='_PV_umap_reordered_custom_colors.pdf'
)
print("umap saved")

#####
print("\nMapping sex based on the batch column")

# VM:male, VF:female
VM_stages = ["VM30","VM32","VM34","VM36","VM37","VM41"]
VF_stages = ["VF30","VF32","VF34","VF36","VF37","VF41"]

def determine_sex(sample_id):
    if pd.isna(sample_id): return 'Unknown'
    sample_str = str(sample_id).strip()
    if sample_str in VM_stages: return 'Male'
    elif sample_str in VF_stages: return 'Female'
    else: return 'Unknown'


sample_col = 'batch' 

if sample_col in adata.obs.columns:
    
    adata.obs['sex_custom'] = adata.obs[sample_col].apply(determine_sex).astype('category')
    
    print(adata.obs['sex_custom'].value_counts())

    # Plot sex-specific UMAP with custom colors
    print("\nPlot sex-specific UMAP with custom colors...")
    sex_palette = {'Female': '#994F88', 'Male': '#4575B4', 'Unknown': '#CCCCCC'}
    actual_sex_cats = adata.obs['sex_custom'].cat.categories
    current_sex_palette = {cat: sex_palette[cat] for cat in actual_sex_cats if cat in sex_palette}

    sc.pl.umap(
        adata, 
        color='sex_custom', 
        palette=current_sex_palette,
        title='PV Sexual Dimorphism',
        save='_PV_umap_sex_custom_colors.pdf'
    )
    print(" UMAP saved！")
else:
    print(f"waring adata.obs cannot find '{sample_col}'")




# ========== selected Marker visual==========

marker_genes = {
    '1': ['COL1A1', 'COL3A1', 'PDGFRA', 'CDH11', 'MEIS2'],
    '2': ['LRP2', 'CUBN', 'SLC34A1', 'PTH1R', 'BHMT'],
    '3': ['TFCP2L1', 'WNK1', 'ATP1A1', 'PRDM16', 'PPARGC1A'],
    '4': ['TOP2A', 'MKI67', 'BUB1', 'CENPE', 'CDK1'],
    '5': ['NPHS1', 'PODXL', 'MAGI2', 'CORIN', 'NEBL'],
    '6': ['CDH5', 'KDRL', 'CD34', 'PLXND1', 'PLVAP'],
    '7': ['CHGA', 'CHGB', 'DDC', 'CADPS', 'GRM7'],
    '8': ['SLC4A1', 'HBAD', 'ALAS2', 'RHAG', 'ANK1'],
    '9': ['STAR', 'CYP21', 'FDX1', 'GTSF1', 'PLCB1'],
    '10': ['KRT19', 'KRT8', 'WT1', 'PODXL', 'MDK-A'],
    '11': ['FSHR', 'WT1', 'GATA4', 'CELF2', 'CBX5'],
    '12': ['DNAH5', 'DNAH9', 'SPEF2', 'CROCC', 'SPAG17'],
    '13': ['ITGB3', 'F13A1', 'PDE3A', 'RASA3', 'FRMD4B'],
    '14': ['PTPRC', 'RUNX1', 'DOCK2', 'NCKAP1L', 'ARHGAP15'],
}

# check genes
valid_markers = {}
for cluster, genes in marker_genes.items():
    valid = [g for g in genes if g in adata.var_names]
    missing = [g for g in genes if g not in adata.var_names]
    if missing:
        print(f"warning：Cluster {cluster} gene  {missing} cannot find")
    valid_markers[cluster] = valid

# ==========Plot marker gene expression using a DotPlot==========
print("Plot marker gene expression using a DotPlot...")
sc.pl.dotplot(
    adata, 
    var_names=valid_markers, 
    groupby='clusterall', 
    standard_scale='var', 
    smallest_dot=2,
    title='Marker Genes across Clusters',
    save='_dotplot_markers_final.pdf'
)

print(f"\n figure saved: {out_dir}")



#### Cell Proportion Analysis
adata.obs['sex'] = adata.obs['batch'].str[1].map({'M': 'Male', 'F': 'Female'}) 

adata.obs['stage'] = adata.obs['batch'].str[2:] 
adata.obs['stage'] = adata.obs['stage'].astype('category') 
adata.obs['stage'] = adata.obs['stage'].cat.reorder_categories( 
  sorted(adata.obs['stage'].unique(), key=int) )

print(adata.obs[['batch', 'sex', 'stage']].head())


# ==========================================================
#
# ==========================================================
col_cluster = 'clusterall'  
col_stage = 'stage'             
col_sex = 'sex'                 


adata.obs[col_cluster] = adata.obs[col_cluster].astype('category')

adata.obs[col_cluster] = adata.obs[col_cluster].cat.reorder_categories(
    sorted(
        adata.obs[col_cluster].unique(),
        key=lambda x: int(x.replace('cluster',''))
    )
)

# ==========================================================
# ==========================================================
prop_cluster_in_stage = pd.crosstab(adata.obs[col_cluster], adata.obs[col_stage], normalize='columns')
out_tsv_1 = os.path.join(out_dir, 'proportion_cluster_in_stage.tsv')
prop_cluster_in_stage.to_csv(out_tsv_1, sep='\t')

prop_stage_in_cluster = pd.crosstab(adata.obs[col_cluster], adata.obs[col_stage], normalize='index')
out_tsv_2 = os.path.join(out_dir, 'proportion_stage_in_cluster.tsv')
prop_stage_in_cluster.to_csv(out_tsv_2, sep='\t')


prop_sex_in_stage = pd.crosstab(adata.obs[col_stage], adata.obs[col_sex], normalize='index')
out_tsv_3 = os.path.join(out_dir, 'proportion_sex_in_stage.tsv')
prop_sex_in_stage.to_csv(out_tsv_3, sep='\t')



obs_female = adata.obs[adata.obs[col_sex] == 'Female']
obs_male = adata.obs[adata.obs[col_sex] == 'Male']


if not obs_female.empty:
    print("running female data...")
    # 计算比例
    prop_cluster_in_stage_F = pd.crosstab(obs_female[col_cluster], obs_female[col_stage], normalize='columns')
    out_tsv_F = os.path.join(out_dir, 'proportion_cluster_in_stage_Female.tsv')
    prop_cluster_in_stage_F.to_csv(out_tsv_F, sep='\t')
    
    
else:
    print("warning：No female cell data detected")

# ----------------------------------------------------------
# ----------------------------------------------------------
if not obs_male.empty:
    print("running male data...")
    # 计算比例
    prop_cluster_in_stage_M = pd.crosstab(obs_male[col_cluster], obs_male[col_stage], normalize='columns')
    out_tsv_M = os.path.join(out_dir, 'proportion_cluster_in_stage_Male.tsv')
    prop_cluster_in_stage_M.to_csv(out_tsv_M, sep='\t')
    
    
else:
    print("warning：No male cell data detected")

print("\nCell Proportion Analysis completed")






# ====================================================
#  Final cell type annotation
# ====================================================

celltype_dict = {

    "cluster1":  "Mesenchymal cells",
    "cluster2":  "Proximal tubule cells",
    "cluster3":  "Distal tubule cells",
    "cluster4":  "Proliferating cells",
    "cluster5":  "Podocytes",
    "cluster6":  "Endothelial cells",
    "cluster7":  "Neuroendocrine cells",
    "cluster8":  "Erythrocytes",
    "cluster9":  "Steroidogenic cells",
    "cluster10": "Coelomic epithelial cells",
    "cluster11": "Supporting cells",
    "cluster12": "Ciliated epithelial cells",
    "cluster13": "Megakaryocytes",
    "cluster14": "Macrophages"

}


# Add annotations
adata.obs["cell_type"] = (
    adata.obs["clusterall"]
    .map(celltype_dict)
)


# Check annotation
print("\nFinal cell type annotation:")
print(
    adata.obs["cell_type"]
    .value_counts()
)

# Check missing annotation
print(
    "\nUnannotated cells:",
    adata.obs["cell_type"].isna().sum()
)


# ====================================================
#  UMAP visualization
# ====================================================

sc.pl.umap(
    adata,
    color="cell_type",
    legend_loc="right margin",
    legend_fontsize=9,
    frameon=False,
    size=8,
    title="Cell type annotation",
    save="_celltype_annotation.pdf"
)

# ====================================================
#Save final annotated object
# ====================================================

adata.write_h5ad(
    os.path.join(
        outdir,
        "PV_clustered_final_annotated.h5ad"
    )
)

print("\nFinal annotated AnnData saved!")

