#!/usr/bin/env python
###Export Expression Matrix and Cell/Gene Metadata for Monocle 2 Pseudotime Analysis

import anndata
import scipy.io as sio
import pandas as pd
import os

# 1. Load the h5ad file 
adata_path = "/workdir/PV/sub/PV_cluster11_subclustered_merged.h5ad"
adata = anndata.read_h5ad(adata_path)

out_dir = "/workdir/PV/monocle"
os.makedirs(out_dir, exist_ok=True)

# 2. Extract the counts from the previous step
counts = adata.layers['counts']

# 3.  Export the sparse matrix in MatrixMarket format
sio.mmwrite(os.path.join(out_dir, "counts.mtx"), counts)

# 4. Export cell metadata (including merged_cluster)
adata.obs.to_csv(os.path.join(out_dir, "metadata.csv"))

# 5. Export gene names 
gene_df = pd.DataFrame({"gene_short_name": adata.var_names}, index=adata.var_names)
gene_df.to_csv(os.path.join(out_dir, "gene_names.csv"))

print("Data export completed! Ready for Monocle 2 pseudotime analysis in R")