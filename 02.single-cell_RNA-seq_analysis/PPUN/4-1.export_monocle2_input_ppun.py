#!/usr/bin/env python
###Export Expression Matrix and Cell/Gene Metadata for Monocle 2 Pseudotime Analysis

import os
import scanpy as sc
import scipy.io
import pandas as pd


work_dir = "/workdir/monocle"
adata_path = os.path.join(work_dir, "PP_cluster7_re-merged.h5ad")

print(f"Loading {adata_path}...")
adata = sc.read_h5ad(adata_path)


if adata.raw is not None:
    print("Extracting raw counts from adata.raw...")
    counts = adata.raw.X
    var_names = adata.raw.var_names
else:
    print("Extracting counts from adata.X (Ensure these are NOT log-normalized!)...")
    counts = adata.X
    var_names = adata.var_names


scipy.io.mmwrite(os.path.join(work_dir, "matrix.mtx"), counts.T)


adata.obs.to_csv(os.path.join(work_dir, "cell_meta.csv"))


gene_meta = pd.DataFrame(index=var_names)
gene_meta.to_csv(os.path.join(work_dir, "gene_meta.csv"))

print("Data successfully exported for Monocle 2!")
