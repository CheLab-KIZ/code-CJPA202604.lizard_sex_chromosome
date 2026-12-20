#!/usr/bin/env python
# =========================================
######## UMAP Visualization of Sex-Linked Genes Across Developmental Stages

import scanpy as sc
import anndata
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors

# =========================
# Paths 
# =========================
adata_path = "/workdir/PPN/sub/PP_cluster7_re-merged.h5ad"
gene_list_path = "/workdir/PPN/genelist.txt"  
outdir = "/workdir/PPN/visual_sub"
os.makedirs(outdir, exist_ok=True)

# =========================
# Load data
# =========================
adata = anndata.read_h5ad(adata_path)
print(f"Loaded: {adata.n_obs} cells, {adata.n_vars} genes")

# =========================
# Ensure 2D UMAP
# =========================
if "X_umap" not in adata.obsm:
    print("UMAP not found, computing...")
    sc.tl.umap(adata, n_components=2)

U = adata.obsm["X_umap"][:, :2]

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
    pdf_name,
    stage_key="batch",
    bg_color="lightgrey",
    bg_alpha=0.6,
    bg_size=15,
    fg_size=20
):
    nrow = len(stage_list)
    fig, axes = plt.subplots(
        nrow, 1,
        figsize=(6, 4 * nrow),
        constrained_layout=True
    )
    axes = np.ravel(axes)

    # gene expression
    expr = adata[:, gene].X
    if hasattr(expr, "toarray"):
        expr = expr.toarray().flatten()

    vmax = np.percentile(expr[expr > 0], 99) if np.any(expr > 0) else 1

    scatter_fg = None

    for i, stage in enumerate(stage_list):
        ax = axes[i]

        # ---- background: all cells ----
        ax.scatter(
            U[:, 0], U[:, 1],
            c=bg_color,
            s=bg_size,
            alpha=bg_alpha,
            linewidths=0
        )

        # ---- foreground: current stage ----
        mask = adata.obs[stage_key] == stage
        
       
        u_x_curr = U[mask, 0]
        u_y_curr = U[mask, 1]
        expr_curr = expr[mask]

        
        sort_idx = np.argsort(expr_curr)
        
       
        u_x_sorted = u_x_curr[sort_idx]
        u_y_sorted = u_y_curr[sort_idx]
        expr_sorted = expr_curr[sort_idx]

        
        scatter_fg = ax.scatter(
            u_x_sorted,
            u_y_sorted,
            c=expr_sorted,
            cmap=green_red_cmap,
            s=fg_size,
            linewidths=0,
            vmin=0,
            vmax=vmax
        )

        ax.set_title(f"{stage} – {gene}")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("")
        ax.set_ylabel("")

    # ---- shared colorbar ----
    cbar = fig.colorbar(
        scatter_fg,
        ax=axes,
        fraction=0.03,
        pad=0.02
    )
    cbar.set_label(f"{gene} expression")

    plt.savefig(pdf_name, dpi=300)
    plt.close()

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
        print(f"⚠️ {gene} not found, skipped")
        continue

    print(f"Plotting {gene}")

    plot_gene_stage_umap_global(
        adata=adata,
        U=U,
        stage_list=PF_stages,
        gene=gene,
        pdf_name=os.path.join(outdir, f"Cluster_PF_{gene}.pdf"),
        stage_key=stage_key
    )

    plot_gene_stage_umap_global(
        adata=adata,
        U=U,
        stage_list=PM_stages,
        gene=gene,
        pdf_name=os.path.join(outdir, f"Cluster_PM_{gene}.pdf"),
        stage_key=stage_key
    )

print("✅ All gene UMAPs finished")


# Plot Sex-specific UMAP
# =========================
print("\n--- Plotting Sex Distribution UMAP ---")

def assign_sex(stage):
    stage_str = str(stage)
    if stage_str.startswith('PF'):
        return 'Female'
    elif stage_str.startswith('PM'):
        return 'Male'
    else:
        return 'Other'

adata.obs['Sex'] = adata.obs[stage_key].apply(assign_sex)

adata.obs['Sex'] = adata.obs['Sex'].astype('category') 


sex_color_dict = {
    'Female': '#994F88',
    'Male': '#4575B4',
    'Other': '#d3d3d3'  
}


fig, ax = plt.subplots(figsize=(6, 5))
sc.pl.umap(
    adata, 
    color='Sex', 
    palette=sex_color_dict, 
    title='Sex Distribution on UMAP',
    frameon=False,     
    show=False, 
    ax=ax
)


sex_umap_pdf = os.path.join(outdir, "Subcluster_UMAP_Sex_Distribution.pdf")
plt.savefig(sex_umap_pdf, dpi=300, bbox_inches='tight')
plt.close()

fig, ax = plt.subplots(figsize=(6, 4.5))
sc.pl.umap(
    adata, 
    color='Sex', 
    palette=sex_color_dict, 
    title='Sex Distribution on UMAP',
    frameon=False,      
    show=False, 
    ax=ax
)


sex_umap_pdf = os.path.join(outdir, "Subcluster_UMAP_Sex_Distribution-2.pdf")
plt.savefig(sex_umap_pdf, dpi=300, bbox_inches='tight')
plt.close()


print(f"✅ Sex UMAP saved to: {sex_umap_pdf}")