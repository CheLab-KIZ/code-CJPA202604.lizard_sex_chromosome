#### NANOG barcodes extraction, sex-Linked gene expression analysis, cluster-level statistics, and stage-specific UMAP visualization


import scanpy as sc
import harmonypy as hm
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import colors
import scrublet as scr
import samalg as sam
import scipy.sparse as sp  
import os

input_path = '/workdir/PPN/cluster/PPN_final_annotated.h5ad'
out_dir = '/workdir/PPN/nanog'                                                                       

print("loading h5ad ...")
adata = sc.read_h5ad(input_path)



target_gene = 'NANOG'


matched_genes = [g for g in adata.var_names if g.lower() == target_gene.lower()]

if not matched_genes:
    raise ValueError(f"cannot find '{target_gene}' ")

actual_gene_name = matched_genes[0]
print(f"find: {actual_gene_name}")


expr_data = adata[:, actual_gene_name].X
if sp.issparse(expr_data):
    expr_array = expr_data.toarray().flatten()
else:
    expr_array = expr_data.flatten()


df = pd.DataFrame({
    'Barcode': adata.obs_names,
    'Cluster': adata.obs['final_clusters'],
    'Sample': adata.obs['batch'],  
    'Expression': expr_array
})


pm_batches = ["PM30","PM32","PM34","PM36","PM37","PM41"]
df['Sex'] = df['Sample'].apply(lambda x: 'PM' if x in pm_batches else 'PF')


df_expressed = df[df['Expression'] > 0].copy()


df_expressed = df_expressed.sort_values(by=['Sample', 'Cluster', 'Expression'], ascending=[True, True, False])


out_csv = os.path.join(out_dir, f'{actual_gene_name}_expressing_cells_with_sample.csv')
df_expressed.to_csv(out_csv, index=False)


out_csv = os.path.join(out_dir, f'{actual_gene_name}_expressing_cells.csv')
df_expressed.to_csv(out_csv, index=False)



df['Is_Expressed'] = df['Expression'] > 0


stats = df.groupby(['Cluster', 'Is_Expressed']).size().unstack(fill_value=0)


stats.columns = ['Not_Expressed_Count', 'Expressed_Count']

stats['Total_Cells'] = stats['Not_Expressed_Count'] + stats['Expressed_Count']


stats['Percent_Expressed'] = (stats['Expressed_Count'] / stats['Total_Cells']) * 100


stats = stats.reset_index()
stats['Cluster'] = stats['Cluster'].astype(int)
stats = stats.sort_values('Cluster')


print(stats)


out_stats_csv = os.path.join(out_dir, f'{actual_gene_name}_cluster_expression_stats.csv')
stats.to_csv(out_stats_csv, index=False)


df_multi = pd.DataFrame({
    'Barcode': adata.obs_names,
    'Cluster': adata.obs['final_clusters'],
    'Batch': adata.obs['batch'],
    'Expression': expr_array
})


pm_batches = ["PM30","PM32","PM34","PM36","PM37","PM41"]
pf_batches = ["PF30","PF32","PF34","PF36","PF37","PF41"]

df_multi['Sex'] = 'Other'
df_multi.loc[df_multi['Batch'].isin(pm_batches), 'Sex'] = 'PM'
df_multi.loc[df_multi['Batch'].isin(pf_batches), 'Sex'] = 'PF'


df_multi['Is_Expressed'] = df_multi['Expression'] > 0


stats_multi = df_multi.groupby(['Cluster', 'Sex', 'Batch', 'Is_Expressed']).size().unstack(fill_value=0)


stats_multi.columns = ['Not_Expressed_Count', 'Expressed_Count']


stats_multi['Total_Cells'] = stats_multi['Not_Expressed_Count'] + stats_multi['Expressed_Count']
stats_multi['Percent_Expressed'] = (stats_multi['Expressed_Count'] / stats_multi['Total_Cells']) * 100

stats_multi = stats_multi.reset_index()


stats_multi = stats_multi[stats_multi['Sex'] != 'Other'].copy()


stats_multi['Cluster'] = stats_multi['Cluster'].astype(int)
stats_multi = stats_multi.sort_values(by=['Cluster', 'Sex', 'Batch'])

print(stats_multi.head())

out_multi_csv = os.path.join(out_dir, f'{actual_gene_name}_detailed_multi_stats.csv')
stats_multi.to_csv(out_multi_csv, index=False)





##### UMAP Visualization of Sex-Linked Genes Across Developmental Stages
gene_list_path = "/workdir/PPN/genelist.txt"

outdir = "/workdir/PPN/visual"

print(f"Loaded: {adata.n_obs} cells, {adata.n_vars} genes")

# =========================
# Ensure 2D UMAP
# =========================
if "X_umap" not in adata.obsm:
    print("UMAP not found, computing...")
    sc.tl.umap(adata, n_components=2)

U = adata.obsm["X_umap"][:, :2]

# =========================
# Stage settings
# =========================
stage_key = "batch"

PF_stages = ["PF30", "PF32", "PF34", "PF36", "PF37", "PF41"]
PM_stages = ["PM30", "PM32", "PM34", "PM36", "PM37", "PM41"]

# =========================
# Colormap
# =========================
green_red_cmap = colors.LinearSegmentedColormap.from_list(
    "soft_cyan_magenta", ["#6CD4EA", "#9B7BB8", "#C9184A"]
,
  N=256
)

# =========================
# Plot function
# =========================
def plot_gene_stage_umap_global(
    adata,
    U,
    stage_list,
    gene,
    save_prefix,
    stage_key="batch",
    bg_color="lightgrey",
    bg_alpha=0.6,
    bg_size=15,
    fg_size=20
):

    nrow = len(stage_list)

    fig, axes = plt.subplots(
        nrow,
        1,
        figsize=(6, 4 * nrow),
        constrained_layout=True
    )

    axes = np.ravel(axes)

    # -------------------------
    # gene expression
    # -------------------------
    expr = adata[:, gene].X

    if hasattr(expr, "toarray"):
        expr = expr.toarray().flatten()
    else:
        expr = np.asarray(expr).flatten()

    if np.any(expr > 0):
        vmax = np.percentile(expr[expr > 0], 99)
    else:
        vmax = 1

    scatter_fg = None

    # -------------------------
    # Draw each stage
    # -------------------------
    for i, stage in enumerate(stage_list):

        ax = axes[i]

        # background
        ax.scatter(
            U[:, 0],
            U[:, 1],
            c=bg_color,
            s=bg_size,
            alpha=bg_alpha,
            linewidths=0
        )

        mask = adata.obs[stage_key] == stage

        
        u_x = U[mask, 0]
        u_y = U[mask, 1]
        expr_stage = expr[mask]

        
        order = np.argsort(expr_stage)

        scatter_fg = ax.scatter(
            u_x[order],
            u_y[order],
            c=expr_stage[order],
            cmap=green_red_cmap,
            s=fg_size,
            linewidths=0,
            vmin=0,
            vmax=vmax
        )

        ax.set_title(f"{stage} – {gene}", fontsize=12)

        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("")
        ax.set_ylabel("")

    # -------------------------
    # Shared colorbar
    # -------------------------
    cbar = fig.colorbar(
        scatter_fg,
        ax=axes,
        fraction=0.03,
        pad=0.02
    )

    cbar.set_label(f"{gene} expression")

    # -------------------------
    # Save both PDF and PNG
    # -------------------------
    plt.savefig(
        save_prefix + ".pdf",
        dpi=300,
        bbox_inches="tight"
    )

    plt.savefig(
        save_prefix + ".png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

# =========================
# Read gene list
# =========================
with open(gene_list_path) as f:
    genes = [g.strip() for g in f if g.strip()]

print(f"Total genes: {len(genes)}")

# =========================
# Run
# =========================
for gene in genes:

    if gene not in adata.var_names:
        print(f" {gene} not found, skipped")
        continue

    print(f"Plotting {gene}")

    # PF
    plot_gene_stage_umap_global(
        adata=adata,
        U=U,
        stage_list=PF_stages,
        gene=gene,
        save_prefix=os.path.join(
            outdir,
            f"Cluster_PF_{gene}"
        ),
        stage_key=stage_key
    )

    # PM
    plot_gene_stage_umap_global(
        adata=adata,
        U=U,
        stage_list=PM_stages,
        gene=gene,
        save_prefix=os.path.join(
            outdir,
            f"Cluster_PM_{gene}"
        ),
        stage_key=stage_key
    )

print(" All gene UMAPs finished!")