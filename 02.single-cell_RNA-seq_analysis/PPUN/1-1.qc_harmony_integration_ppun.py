#### Single-cell RNA-seq quality control, batch integration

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


adata1 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PM30',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata1.obs['batch'] = 'PM30'

adata2 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PF30',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata2.obs['batch'] = 'PF30'


adata3 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PM32',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata3.obs['batch'] = 'PM32'


adata4 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PF32',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata4.obs['batch'] = 'PF32'


adata5 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PM34',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata5.obs['batch'] = 'PM34'


adata6 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PF34',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata6.obs['batch'] = 'PF34'



adata7 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PM36',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata7.obs['batch'] = 'PM36'


adata8 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PF36',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata8.obs['batch'] = 'PF36'

adata9 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PM37',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata9.obs['batch'] = 'PM37'


adata10 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PF37',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata10.obs['batch'] = 'PF37'


adata11 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PM41',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata11.obs['batch'] = 'PM41'

adata12 = sc.read_10x_mtx(
    '/workdir/PPN/matrix/PF41',
    var_names='gene_symbols',
    make_unique=True,
    cache=False,
    gex_only=True
)
adata12.obs['batch'] = 'PF41' #### Stage 41 corresponds to the neonatal stage (Neonate)

# merge data
adata = sc.concat([adata1, adata2, adata3, adata4, adata5, adata6, adata7, adata8, adata9, adata10, adata11, adata12], merge='same')
print("Batch after merging：", adata.obs['batch'].unique())


mt_genes = [
    'mt-ND1', 'mt-ND2', 'mt-COX1', 'mt-COX2', 'mt-ATP8',
    'mt-ATP6', 'mt-COX3', 'mt-ND3', 'mt-ND4L', 'mt-ND4',
    'mt-ND5', 'mt-ND6', 'mt-CYTB'
]

adata.var["mt"] = adata.var_names.isin(mt_genes)

adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt", "ribo"], inplace=True, percent_top=[20], log1p=True
)



sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt", save='_qc_scatter.pdf')

# Filter out low-quality cells and genes
adata = adata[adata.obs["pct_counts_mt"] < 5, :].copy()
sc.pp.filter_cells(adata, min_genes=400)
sc.pp.filter_genes(adata, min_cells=3)




# # Remove doublets using the Scrublet package
adata.obs_names_make_unique()
print("running Scrublet...")

scrublet_results = {}
for batch in adata.obs['batch'].unique():
    print(f"batch：{batch}")
    adata_batch = adata[adata.obs['batch'] == batch].copy()
    scrub = scr.Scrublet(adata_batch.X, expected_doublet_rate=0.05)  
    doublet_scores, predicted_doublets = scrub.scrub_doublets()
    scrublet_results[batch] = (doublet_scores, predicted_doublets)


adata.obs['doublet_score'] = np.nan
adata.obs['predicted_doublet'] = False
for batch in scrublet_results:
    mask = adata.obs['batch'] == batch
    adata.obs.loc[mask, 'doublet_score'] = scrublet_results[batch][0]
    adata.obs.loc[mask, 'predicted_doublet'] = scrublet_results[batch][1]


sc.pl.scatter(adata, x='total_counts', y='n_genes_by_counts', color='doublet_score', save='_doublet_score.pdf')


adata = adata[~adata.obs['predicted_doublet'], :].copy()
print(f"Number of Cells Remaining After Doublet Removal：{adata.n_obs}")


#### Normalization and Highly Variable Gene Selection
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.layers['logcounts'] = adata.X.copy()

sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key="batch")
print(f"hvgs：{adata.var['highly_variable'].sum()}")

# ==========PCA and Harmony Integration==========
adata_hvg = adata[:, adata.var['highly_variable']].copy()
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, svd_solver='arpack', n_comps=50)
adata.obsm['X_pca'] = adata_hvg.obsm['X_pca']

print("running Harmony...")
adata_harmony = hm.run_harmony(
    adata.obsm['X_pca'],
    adata.obs,
    vars_use=['batch'],
    theta=2,
    max_iter_harmony=20,
    verbose=True
)
adata.obsm['X_harmony'] = adata_harmony.Z_corr.T


sc.pp.neighbors(adata, use_rep='X_harmony', n_neighbors=15, n_pcs=30)
sc.tl.umap(adata)
sc.pl.umap(adata, color=['batch'], title='UMAP by Batch', save='_umap_batch.pdf')


out_dir = '/workdir/PPN/analysis'
os.makedirs(out_dir, exist_ok=True)
adata.write_h5ad(os.path.join(out_dir, 'PPN_clustered.h5ad'))








