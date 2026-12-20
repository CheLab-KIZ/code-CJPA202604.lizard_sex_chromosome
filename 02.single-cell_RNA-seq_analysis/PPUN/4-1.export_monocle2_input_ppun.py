#!/usr/bin/env python
###Export Expression Matrix and Cell/Gene Metadata for Monocle 2 Pseudotime Analysis

import os
import scanpy as sc
import scipy.io as sio
import pandas as pd

# 1. Load the h5ad file 
work_dir = "/workdir/PPN/monocle"
adata_path = os.path.join(work_dir, "/workdir/PPN/sub/PP_cluster7_re-merged.h5ad")

print(f"Loading {adata_path}...")
adata = sc.read_h5ad(adata_path)


# 2. Extract the counts from the previous step
counts = adata.layers['counts']

# 3.  Export the sparse matrix in MatrixMarket format
sio.mmwrite(os.path.join(out_dir, "counts.mtx"), counts)

# 4. Export cell metadata (including merged_clusters)
adata.obs.to_csv(os.path.join(out_dir, "metadata.csv"))

# 5. Export gene names 
gene_df = pd.DataFrame({"gene_short_name": adata.var_names}, index=adata.var_names)
gene_df.to_csv(os.path.join(out_dir, "gene_names.csv"))

print("Data export completed! Ready for Monocle 2 pseudotime analysis in R")