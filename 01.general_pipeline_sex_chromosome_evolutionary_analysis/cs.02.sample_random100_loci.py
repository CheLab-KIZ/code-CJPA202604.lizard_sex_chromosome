#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import random
import shutil
import statistics
from collections import defaultdict

# ==============================================================================
# Configuration
# ==============================================================================
FASTA_DIR = "05.single_copy_orthologue.aligned.rename.trim_gb_file.4d.filter"
OG_FILE = "Orthogroups_SingleCopyOrthologues.gene.txt"
GFF_FILE = "Phr_prz.genome.rename.Chr01_rev.gff"
OUT_DIR = "09.starbeast3_random100_loci"

MIN_SPACING_BP = 200000     # Minimum physical distance (200 kb) between loci on the same chr
TARGET_LOCI = 100            # Number of loci to sample
RANDOM_SEED = 2026          # Fixed random seed for reproducibility

VALID_BASES = {"A", "C", "G", "T"}


def parse_gff_genes(gff_path):
    """Parse gene coordinates (chrom, start) from GFF3 gene features."""
    coords = {}
    with open(gff_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom = parts[0]
            start = int(parts[3])
            for attr in parts[8].split(";"):
                if attr.startswith("ID="):
                    gid = attr[3:].strip()
                    coords[gid] = (chrom, start)
                    break
    return coords


def parse_og_phrprz(og_path):
    """Map Orthogroup ID (col 1) to cleaned Phrprz gene ID (col 4)."""
    og_to_gene = {}
    with open(og_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("Orthogroup"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            og_id = parts[0].strip()
            raw_id = parts[3].strip()
            if raw_id.startswith("Phrprz."):
                raw_id = raw_id[len("Phrprz."):]
            gene_id = re.sub(r"\.t\d+$", "", raw_id)
            og_to_gene[og_id] = gene_id
    return og_to_gene


def get_fasta_stats(fa_path):
    """Compute valid 4D length and parsimony-informative (PI) sites."""
    seqs, name, buf = {}, None, []
    with open(fa_path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            seqs[name] = "".join(buf).upper()

    seq_list = list(seqs.values())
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
    random.seed(RANDOM_SEED)
    os.makedirs(OUT_DIR, exist_ok=True)

    gene_coords = parse_gff_genes(GFF_FILE)
    og_to_gene = parse_og_phrprz(OG_FILE)

    # Match filtered FASTA files with Phrprz coordinates
    chr_candidates = defaultdict(list)
    for fn in sorted(os.listdir(FASTA_DIR)):
        fp = os.path.join(FASTA_DIR, fn)
        if not os.path.isfile(fp) or not fn.endswith(".4Dsite.fas"):
            continue
        og_id = fn.split(".")[0]
        gid = og_to_gene.get(og_id)
        if gid and gid in gene_coords:
            chrom, start = gene_coords[gid]
            chr_candidates[chrom].append((start, og_id, gid, fp))

    # Build a pool of physically spaced loci (>= MIN_SPACING_BP) per chromosome
    spaced_pool = []
    for chrom, items in sorted(chr_candidates.items()):
        items.sort(key=lambda x: x[0])
        last_pos = -MIN_SPACING_BP * 2
        for start, og_id, gid, fp in items:
            if start - last_pos >= MIN_SPACING_BP:
                spaced_pool.append((chrom, start, og_id, gid, fp))
                last_pos = start

    print(f"Total matched loci: {sum(len(v) for v in chr_candidates.values())}")
    print(f"Independent loci pool (spacing >= {MIN_SPACING_BP // 1000} kb): {len(spaced_pool)}")

    sampled = random.sample(spaced_pool, min(TARGET_LOCI, len(spaced_pool)))
    sampled.sort(key=lambda x: (x[0], x[1]))

    lens, pis = [], []
    manifest_path = os.path.join(OUT_DIR, "random100_loci_manifest.tsv")
    with open(manifest_path, "w", encoding="utf-8") as out:
        out.write("Orthogroup\tPhrprz_Gene_ID\tChr\tStart\tValid_4D_Len\tPI_Sites\n")
        for chrom, start, og_id, gid, fp in sampled:
            vlen, pi = get_fasta_stats(fp)
            lens.append(vlen)
            pis.append(pi)
            shutil.copy2(fp, os.path.join(OUT_DIR, f"{og_id}.fa"))
            out.write(f"{og_id}\t{gid}\t{chrom}\t{start}\t{vlen}\t{pi}\n")

    print(f"Saved {len(sampled)} random independent loci -> {OUT_DIR}/")
    print(f"  Valid 4D length: min={min(lens)} bp, median={statistics.median(lens):.0f} bp, max={max(lens)} bp")
    print(f"  PI sites count:  min={min(pis)}, median={statistics.median(pis):.0f}, max={max(pis)}")


if __name__ == "__main__":
    main()
