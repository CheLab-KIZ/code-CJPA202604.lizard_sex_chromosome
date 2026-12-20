#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import shutil

# ==============================================================================
# Configuration (supports passing input/output directories via CLI arguments)
# ==============================================================================
DEFAULT_IN_DIR = "05.single_copy_orthologue.aligned.rename.trim_gb_file.4d"             # Default input directory
DEFAULT_OUT_DIR = "05.single_copy_orthologue.aligned.rename.trim_gb_file.4d.filter"   # Default output directory
MIN_LEN = 10                                # Minimum valid 4D alignment length (bp)
MIN_PI = 3                                  # Minimum parsimony-informative (PI) sites

VALID_BASES = {"A", "C", "G", "T"}


def read_fasta(path):
    seqs, name, buf = {}, None, []
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if name is not None:
                        seqs[name] = "".join(buf).upper()
                    name = line[1:].split()[0]
                    buf = []
                elif name is not None:
                    buf.append(line)
                else:
                    return {}
            if name is not None:
                seqs[name] = "".join(buf).upper()
    except Exception:
        return {}
    return seqs


def evaluate_4d(seqs):
    seq_list = list(seqs.values())
    if len(seq_list) < 4:
        return -2, 0
    # Exclude alignments containing an entirely empty or gap-only sequence
    if any(sum(c in VALID_BASES for c in s) == 0 for s in seq_list):
        return -1, 0

    aln_len = min(len(s) for s in seq_list)
    valid_cols = 0
    pi_sites = 0

    for i in range(aln_len):
        bases = [s[i] for s in seq_list if s[i] in VALID_BASES]
        if len(bases) >= 4:
            valid_cols += 1
            counts = {}
            for b in bases:
                counts[b] = counts.get(b, 0) + 1
            if sum(c >= 2 for c in counts.values()) >= 2:
                pi_sites += 1

    return valid_cols, pi_sites


def main():
    in_dir = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_IN_DIR
    out_dir = sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT_DIR

    if not os.path.isdir(in_dir):
        print(f"[Error] Input directory not found: {in_dir}")
        sys.exit(1)

    os.makedirs(out_dir, exist_ok=True)
    files = sorted(
        os.path.join(in_dir, fn)
        for fn in os.listdir(in_dir)
        if not fn.startswith(".") and os.path.isfile(os.path.join(in_dir, fn))
    )

    kept = 0
    filtered_out = 0
    invalid = 0

    for fp in files:
        seqs = read_fasta(fp)
        if not seqs:
            invalid += 1
            continue
        valid_len, pi = evaluate_4d(seqs)
        if valid_len < 0:
            invalid += 1
        elif valid_len >= MIN_LEN and pi >= MIN_PI:
            shutil.copy2(fp, os.path.join(out_dir, os.path.basename(fp)))
            kept += 1
        else:
            filtered_out += 1

    print(f"Input dir: {in_dir}")
    print(f"Total files scanned: {len(files)}")
    print(f"  -> Kept (Len >= {MIN_LEN} & PI >= {MIN_PI}): {kept} (saved to {out_dir})")
    print(f"  -> Filtered out:                  {filtered_out}")
    print(f"  -> Skipped (empty/non-FASTA):     {invalid}")


if __name__ == "__main__":
    main()
