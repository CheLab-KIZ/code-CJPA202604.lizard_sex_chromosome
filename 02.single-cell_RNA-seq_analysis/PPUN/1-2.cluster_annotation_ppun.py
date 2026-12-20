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

# ==========loading data ==========
input_path = '/workdir/PPN/cluster/PPN_clustered.h5ad'
out_dir = '/workdir/PPN/cluster'
adata = sc.read_h5ad(input_path)


res_list = [0.05, 0.1, 0.15, 0.3, 0.5, 0.8]

for res in res_list:
    print(f"\n===== Leiden cluster (resolution={res}) =====")
    leiden_key = f'leiden_{res}'
    sc.tl.leiden(adata, resolution=res, key_added=leiden_key)
    sc.pl.umap(adata, color=[leiden_key, 'batch'], legend_loc='on data', save=f'_leiden_{res}.pdf')


    sc.tl.rank_genes_groups(adata, groupby=leiden_key, method='wilcoxon', key_added=f'rank_genes_{res}')
    rank_genes_df = sc.get.rank_genes_groups_df(adata, group=None, key=f'rank_genes_{res}')
    out_csv = os.path.join(out_dir, f'PPN_rank_genes_leiden_{res}_ALLgenes.csv')
    rank_genes_df.to_csv(out_csv, index=False)
    print(f"results saved: {out_csv}")




#====================================================
# Subclustering a heterogeneous cluster
#====================================================
current_cluster_key = 'leiden_0.1'


adata.obs['refined_clusters'] = adata.obs[current_cluster_key].astype(str)
adata.obs['refined_clusters'] = adata.obs['refined_clusters'].replace('12', '1')


adata.obs['refined_clusters'] = adata.obs['refined_clusters'].astype('category')


sc.tl.leiden(
    adata, 
    restrict_to=('refined_clusters', ['5']), 
    resolution=0.1, 
    key_added='leiden_sub_5'
)



sc.tl.leiden(
    adata, 
    restrict_to=('leiden_sub_5', ['11']), 
    resolution=0.1, 
    key_added='final_refined_clusters'
)


cluster_counts = adata.obs['final_refined_clusters'].value_counts()

sorted_clusters = cluster_counts.index.tolist()


rename_map = {old_name: str(i + 1) for i, old_name in enumerate(sorted_clusters)}


adata.obs['reordered_clusters'] = adata.obs['final_refined_clusters'].map(rename_map)
adata.obs['reordered_clusters'] = adata.obs['reordered_clusters'].astype('category')

adata.obs['reordered_clusters'] = adata.obs['reordered_clusters'].cat.reorder_categories(
    sorted(adata.obs['reordered_clusters'].unique(), key=int)
)


if 'log1p' in adata.uns and 'base' not in adata.uns['log1p']:
    adata.uns['log1p']['base'] = None


sc.tl.rank_genes_groups(
    adata, 
    groupby='reordered_clusters', 
    method='wilcoxon', 
    key_added='rank_genes_reordered'
)



rank_genes_df = sc.get.rank_genes_groups_df(adata, group=None, key='rank_genes_reordered')
out_csv = os.path.join(out_dir, 'PPN_reordered_clusters_markers.csv')
rank_genes_df.to_csv(out_csv, index=False)



output_h5ad = os.path.join(out_dir, 'PPN_final_refined_reordered.h5ad')
adata.write_h5ad(output_h5ad)



adata.obs['merged_clusters'] = adata.obs['reordered_clusters'].astype(str)
adata.obs['merged_clusters'] = adata.obs['merged_clusters'].replace('16', '15')


cluster_counts = adata.obs['merged_clusters'].value_counts()

sorted_clusters = cluster_counts.index.tolist()


rename_map = {old_name: str(i + 1) for i, old_name in enumerate(sorted_clusters)}


adata.obs['final_clusters'] = adata.obs['merged_clusters'].map(rename_map)
adata.obs['final_clusters'] = adata.obs['final_clusters'].astype('category')


adata.obs['final_clusters'] = adata.obs['final_clusters'].cat.reorder_categories(
    sorted(adata.obs['final_clusters'].unique(), key=int)
)

print(f"clusters merged finished {len(adata.obs['final_clusters'].unique())} clusters")

if 'log1p' in adata.uns and 'base' not in adata.uns['log1p']:
    adata.uns['log1p']['base'] = None


sc.tl.rank_genes_groups(
    adata, 
    groupby='final_clusters', 
    method='wilcoxon', 
    key_added='rank_genes_merged'
)


rank_genes_df = sc.get.rank_genes_groups_df(adata, group=None, key='rank_genes_merged')
out_csv = os.path.join(out_dir, 'PPN_final_clusters_markers.csv')
rank_genes_df.to_csv(out_csv, index=False)
print(f"results saved: {out_csv}")

output_h5ad = os.path.join(out_dir, 'PPN_final_clusters.h5ad')
adata.write_h5ad(output_h5ad)



print("\nruning final_clusters UMAP...")
sc.pl.umap(
    adata, 
    color='final_clusters', 
    legend_loc='right margin', 
    title='Clusters',
    save='_umap_final_clusters_right_legend.pdf'
)


# ==========Map Sex Based on the 'batch' Column and Visualize Using UMAP==========

PM_stages = ["PM30","PM32","PM34","PM36","PM37","PM41"]
PF_stages = ["PF30","PF32","PF34","PF36","PF37","PF41"]

def determine_sex(sample_id):
    if pd.isna(sample_id): return 'Unknown'
    sample_str = str(sample_id).strip()
    if sample_str in PM_stages: return 'Male'
    elif sample_str in PF_stages: return 'Female'
    else: return 'Unknown'


sample_col = 'batch' 

if sample_col in adata.obs.columns:
   
    adata.obs['sex_custom'] = adata.obs[sample_col].apply(determine_sex).astype('category')

    print("\nPlotting male and female UMAPs...")
    sex_palette = {'Female': '#994F88', 'Male': '#4575B4', 'Unknown': '#CCCCCC'}
    actual_categories = adata.obs['sex_custom'].cat.categories
    current_palette = {cat: sex_palette[cat] for cat in actual_categories if cat in sex_palette}

    sc.pl.umap(
        adata, 
        color='sex_custom', 
        palette=current_palette,
        title='Sexual Dimorphism',
        save='_umap_sex_custom_colors.pdf'
    )
    print("umap is ok")
else:
    print(f"warning：cannot find '{sample_col}'，check please")


# ========== selected Marker visual==========
marker_genes = {
    '1': ['COL1A1', 'COL3A1', 'PDGFRA', 'CDH11', 'MEIS2'],
    '2': ['TOP2A', 'ASPM', 'PRC1', 'CENPE', 'CDK1'],
    '3': ['LRP2', 'CUBN', 'SLC34A1', 'PTH1R', 'BHMT'],
    '4': ['TFCP2L1', 'WNK1', 'ATP1A1', 'PRDM16', 'PPARGC1A'],
    '5': ['CDH5', 'KDRL', 'CD34', 'PLXND1', 'PLVAP'],
    '6': ['NPHS1', 'PODXL', 'MAGI2', 'CORIN', 'NEBL'],
    '7': ['FSHR', 'WT1', 'GATA4', 'CELF2', 'CBX5'],
    '8': ['CHGA', 'CHGB', 'DDC', 'CADPS', 'GRM7'],
    '9': ['STAR', 'CYP21', 'FDX1', 'GTSF1', 'PLCB1'],
    '10': ['KRT19', 'KRT8', 'WT1', 'PODXL', 'MDK-A'],
    '11': ['BHMT', 'SLC13A3', 'LRPAP1', 'APOE', 'SPP1'],
    '12': ['SLC4A1', 'HBAD', 'ALAS2', 'RHAG', 'ANK1'],
    '13': ['DNAH5', 'DNAH9', 'SPEF2', 'CROCC', 'SPAG17'],
    '14': ['PTPRC', 'RUNX1', 'DOCK2', 'NCKAP1L', 'ARHGAP15'],
    '15': ['ITGB3', 'F13A1', 'PDE3A', 'RASA3', 'FRMD4B']
}

# # check genes
valid_markers = {}
for cluster, genes in marker_genes.items():
    valid = [g for g in genes if g in adata.var_names]
    missing = [g for g in genes if g not in adata.var_names]
    if missing:
        print(f"warning：Cluster {cluster} genes {missing} cannot find")
    valid_markers[cluster] = valid

# ==========Plot marker gene expression using a DotPlot==========
print("Plot marker gene expression using a DotPlot...")
sc.pl.dotplot(
    adata, 
    var_names=valid_markers, 
    groupby='final_clusters', 
    standard_scale='var',  
    smallest_dot=2,
    title='Marker Genes across Clusters',
    save='_dotplot_markers_final.pdf'
)

print(f"\nfigure saved: {out_dir}")




#### Cell Proportion Analysis


adata.obs['sex'] = adata.obs['batch'].str[1].map({'M': 'Male', 'F': 'Female'})


adata.obs['stage'] = adata.obs['batch'].str[2:]


adata.obs['stage'] = adata.obs['stage'].astype('category')
adata.obs['stage'] = adata.obs['stage'].cat.reorder_categories(
    sorted(adata.obs['stage'].unique(), key=int)
)

print(adata.obs[['batch', 'sex', 'stage']].head())


col_cluster = 'final_clusters'  
col_stage = 'stage'             
col_sex = 'sex'                 


adata.obs[col_cluster] = adata.obs[col_cluster].astype('category')
adata.obs[col_cluster] = adata.obs[col_cluster].cat.reorder_categories(
    sorted(adata.obs[col_cluster].unique(), key=int)
)


print("\nCalculating cell proportions at different levels and exporting the results as TSV files...")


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
    
    prop_cluster_in_stage_F = pd.crosstab(obs_female[col_cluster], obs_female[col_stage], normalize='columns')
    out_tsv_F = os.path.join(out_dir, 'proportion_cluster_in_stage_Female.tsv')
    prop_cluster_in_stage_F.to_csv(out_tsv_F, sep='\t')
    
    
else:
    print("warning：No female cell data detected")


if not obs_male.empty:

    prop_cluster_in_stage_M = pd.crosstab(obs_male[col_cluster], obs_male[col_stage], normalize='columns')
    out_tsv_M = os.path.join(out_dir, 'proportion_cluster_in_stage_Male.tsv')
    prop_cluster_in_stage_M.to_csv(out_tsv_M, sep='\t')
    
    
else:
    print("warning：No male cell data detected")

print("\nCell Proportion Analysis completed")


# ========== Final Cell Type Annotation ==========

cell_type_map = {
    '1': 'Mesenchymal cells',
    '2': 'Proliferating cells',
    '3': 'Proximal tubule cells-1',
    '4': 'Distal tubule cells',
    '5': 'Endothelial cells',
    '6': 'Podocytes',
    '7': 'Supporting cells',
    '8': 'Neuroendocrine cells',
    '9': 'Steroidogenic cells',
    '10': 'Coelomic epithelial cells',
    '11': 'Proximal tubule cells-2',
    '12': 'Erythrocytes',
    '13': 'Ciliated epithelial cells',
    '14': 'Macrophages',
    '15': 'Megakaryocytes'
}

# Assign final cell type annotations
adata.obs['cell_type'] = (
    adata.obs['final_clusters']
    .astype(str)
    .map(cell_type_map)
    .astype('category')
)

# Check annotation results
print("\nFinal cell type annotation:")
print(adata.obs['cell_type'].value_counts())

# Plot final cell type UMAP
sc.pl.umap(
    adata,
    color='cell_type',
    legend_loc='right margin',
    title='Final Cell Type Annotation',
    frameon=False,
    save='_umap_final_cell_types.pdf'
)

# Save final annotated AnnData object
output_h5ad = os.path.join(out_dir, 'PPN_final_annotated.h5ad')
adata.write_h5ad(output_h5ad)

print(f"\nFinal annotated dataset saved to: {output_h5ad}")