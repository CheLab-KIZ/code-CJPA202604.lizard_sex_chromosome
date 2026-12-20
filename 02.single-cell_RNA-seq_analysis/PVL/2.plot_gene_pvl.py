#### NANOG barcodes extraction, sex-Linked gene expression analysis, cluster-level statistics, and stage-specific UMAP visualization

import scanpy as sc
import pandas as pd
import numpy as np
import scipy.sparse as sp
import os
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import colors

# ==========loading data ==========
input_path = '/workdir/PV/analysis/PV_clustered_final_annotated.h5ad'
out_dir = '/workdir/PV/nanog'
os.makedirs(out_dir, exist_ok=True)

print("loading h5ad ...")
adata = sc.read_h5ad(input_path)

#########
def add_cluster_order(df, cluster_col='Cluster'):
    df = df.copy()
    if pd.api.types.is_numeric_dtype(df[cluster_col]):
        df['_Cluster_order'] = df[cluster_col].astype(int)
    else:
        df['_Cluster_order'] = (
            df[cluster_col].astype(str)
            .str.extract(r'(\d+)', expand=False)
            .astype(int)
        )
    return df


target_gene = "NANOG"
matched_genes = [g for g in adata.var_names if g.lower() == target_gene.lower()]
if not matched_genes:
    raise ValueError(f"cannot find {target_gene}")
actual_gene_name = matched_genes[0]
print("find gene：", actual_gene_name)


expr = adata[:, actual_gene_name].X
expr = expr.toarray().flatten() if sp.issparse(expr) else expr.flatten()

df = pd.DataFrame({
    "Barcode": adata.obs_names,
    "Cluster": adata.obs["clusterall"],
    "Sample": adata.obs["batch"],
    "Expression": expr
})

pm_batches = ["VM30","VM32","VM34","VM36","VM37","VM41"]
pf_batches = ["VF30","VF32","VF34","VF36","VF37","VF41"]

df["Sex"] = "Other"
df.loc[df["Sample"].isin(pm_batches),"Sex"]="VM"
df.loc[df["Sample"].isin(pf_batches),"Sex"]="VF"


df_exp = df[df.Expression>0].copy()
df_exp = add_cluster_order(df_exp)
df_exp = df_exp.sort_values(["Sample","_Cluster_order","Expression"],
                            ascending=[True,True,False]).drop(columns="_Cluster_order")

df_exp.to_csv(os.path.join(out_dir,f"{actual_gene_name}_expressing_cells.csv"),index=False)
df_exp.to_csv(os.path.join(out_dir,f"{actual_gene_name}_expressing_cells_with_sample.csv"),index=False)


print("Cluster expression ...")
df["Is_Expressed"] = df["Expression"]>0

stats = df.groupby(["Cluster","Is_Expressed"], observed=False).size().unstack(fill_value=0)

if False not in stats.columns:
    stats[False]=0
if True not in stats.columns:
    stats[True]=0

stats = stats.rename(columns={False:"Not_Expressed_Count",True:"Expressed_Count"})
stats["Total_Cells"]=stats["Not_Expressed_Count"]+stats["Expressed_Count"]
stats["Percent_Expressed"]=stats["Expressed_Count"]/stats["Total_Cells"]*100

stats=stats.reset_index()
stats=add_cluster_order(stats)
stats=stats.sort_values("_Cluster_order").drop(columns="_Cluster_order")
stats.to_csv(os.path.join(out_dir,f"{actual_gene_name}_cluster_expression_stats.csv"),index=False)


print("Cluster×Sex×Batch...")

df_multi=pd.DataFrame({
    "Barcode":adata.obs_names,
    "Cluster":adata.obs["clusterall"],
    "Batch":adata.obs["batch"],
    "Expression":expr
})

df_multi["Sex"]="Other"
df_multi.loc[df_multi.Batch.isin(pm_batches),"Sex"]="VM"
df_multi.loc[df_multi.Batch.isin(pf_batches),"Sex"]="VF"
df_multi["Is_Expressed"]=df_multi.Expression>0

stats_multi=df_multi.groupby(
    ["Cluster","Sex","Batch","Is_Expressed"],
    observed=False
).size().unstack(fill_value=0)

if False not in stats_multi.columns:
    stats_multi[False]=0
if True not in stats_multi.columns:
    stats_multi[True]=0

stats_multi=stats_multi.rename(columns={False:"Not_Expressed_Count",True:"Expressed_Count"})
stats_multi["Total_Cells"]=stats_multi["Not_Expressed_Count"]+stats_multi["Expressed_Count"]
stats_multi["Percent_Expressed"]=stats_multi["Expressed_Count"]/stats_multi["Total_Cells"]*100

stats_multi=stats_multi.reset_index()
stats_multi=stats_multi[stats_multi.Sex!="Other"].copy()
stats_multi=add_cluster_order(stats_multi)
stats_multi=stats_multi.sort_values(["_Cluster_order","Sex","Batch"]).drop(columns="_Cluster_order")

stats_multi.to_csv(os.path.join(out_dir,f"{actual_gene_name}_detailed_multi_stats.csv"),index=False)

print("all is well")



##### UMAP Visualization of Sex-Linked Genes Across Developmental Stages
gene_list_path = "/workdir/PV/genelist.txt"

outdir = "/workdir/PV/visual"

print(f"Loaded: {adata.n_obs} cells, {adata.n_vars} genes")

# =========================
# =========================
if "X_umap" not in adata.obsm:
    print("UMAP not found, computing...")
    sc.tl.umap(adata, n_components=2)

U = adata.obsm["X_umap"][:, :2]

# =========================
# Stage settings
# =========================
stage_key = "batch"

VF_stages = ["VF30", "VF32", "VF34", "VF36", "VF37", "VF41"]
VM_stages = ["VM30", "VM32", "VM34", "VM36", "VM37", "VM41"]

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
    png_name,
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
    # Gene expression
    # -------------------------
    expr = adata[:, gene].X

    if hasattr(expr, "toarray"):
        expr = expr.toarray().flatten()
    else:
        expr = np.asarray(expr).flatten()

    vmax = np.percentile(expr[expr > 0], 99) if np.any(expr > 0) else 1

    scatter_fg = None

    # -------------------------
    # Draw each stage
    # -------------------------
    for i, stage in enumerate(stage_list):

        ax = axes[i]

        # Background: all cells
        ax.scatter(
            U[:, 0],
            U[:, 1],
            c=bg_color,
            s=bg_size,
            alpha=bg_alpha,
            linewidths=0
        )

        # Current stage
        mask = adata.obs[stage_key] == stage

        u_x = U[mask, 0]
        u_y = U[mask, 1]
        expr_stage = expr[mask]

        # Draw low expression first, high expression last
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

        ax.set_title(f"{stage} – {gene}")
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
    # Save PNG only
    # -------------------------
    plt.savefig(
        png_name,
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

    # Female
    plot_gene_stage_umap_global(
        adata=adata,
        U=U,
        stage_list=VF_stages,
        gene=gene,
        png_name=os.path.join(
            outdir,
            f"Cluster_VF_{gene}.png"
        ),
        stage_key=stage_key
    )

    # Male
    plot_gene_stage_umap_global(
        adata=adata,
        U=U,
        stage_list=VM_stages,
        gene=gene,
        png_name=os.path.join(
            outdir,
            f"Cluster_VM_{gene}.png"
        ),
        stage_key=stage_key
    )

print("All gene UMAPs finished!")