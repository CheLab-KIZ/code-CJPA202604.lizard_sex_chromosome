#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# 0. Input Files and Parameter Settings (Modify paths and thresholds as needed)
# ==============================================================================
THREADS=16
WORKDIR="liftover_PVL_to_PPR"
mkdir -p "${WORKDIR}/tmp"

# Reference genomes
SRC_FA="00_refs/PVL.fa"          # Source species reference genome
TGT_FA="00_refs/PPR.fa"          # Target species reference genome

# Input chain and cohort gVCF files
CHAIN="03_chains/PVL_to_PPR.chain"
SRC_GVCF="01_gvcf/PVL.cohort.g.vcf.gz"
TGT_GVCF="01_gvcf/PPR.cohort.g.vcf.gz"
PAF="02_paf/PVL_to_PPR.paf"
# ==============================================================================
# 1. Export All-sites VCFs (including invariant 0/0 sites) from Cohort gVCFs
# here are examples of PVL and PPR, same pipeline for PER, PPU-N, PPU-S
# ==============================================================================
echo "[Step 1] Exporting all-sites VCFs from gVCFs..."

gatk --java-options "-Xmx32g" GenotypeGVCFs \
    -R "${SRC_FA}" \
    -V "${SRC_GVCF}" \
    -all-sites \
    -O "${WORKDIR}/PVL.raw_allsites.vcf.gz"

gatk --java-options "-Xmx32g" GenotypeGVCFs \
    -R "${TGT_FA}" \
    -V "${TGT_GVCF}" \
    -all-sites \
    -O "${WORKDIR}/PPR.raw_allsites.vcf.gz"

# ==============================================================================
# 2. Quality Filtering and Pre-expansion of Invariant Sites (ALT=.) in Source Species
#    Purpose: Allow transanno to recognize fixed differences at ALT=. sites and flip genotypes to 1/1
#  here is an example of PVL, same pipeline for PER, PPU-N, PPU-S
# ==============================================================================
echo "[Step 2] Filtering and preparing all-sites VCFs..."

# 2.1 Process source species PVL (quality filter + expand ALT=. to all non-REF bases)
bcftools view -m1 -M2 -v snps,ref "${WORKDIR}/PVL.raw_allsites.vcf.gz" \
  | bcftools filter -i 'INFO/DP > 0 && (TYPE="ref" || (TYPE="snp" && QUAL >= 30 && QD >= 2.0 && MQ >= 40.0))' \
  | python3 -c '
import sys

bases = {"A", "C", "G", "T"}
for line in sys.stdin:
    if line.startswith("#"):
        sys.stdout.write(line)
        continue
    cols = line.rstrip("\n").split("\t")
    ref = cols[3].upper()
    alt = cols[4]
    if ref not in bases:
        continue
    if alt == ".":
        # Temporarily expand ALT to the other three bases so the target reference allele is included
        cols[4] = ",".join(sorted(bases - {ref}))
        # Retain only DP in INFO to avoid allele-count (Number=A/R) mismatch errors
        info_dp = [x for x in cols[7].split(";") if x.startswith("DP=")]
        cols[7] = info_dp[0] if info_dp else "."
        # Retain only GT:DP in FORMAT (drop allele-length-dependent fields such as AD and PL)
        fmt_keys = cols[8].split(":")
        gt_idx = fmt_keys.index("GT")
        dp_idx = fmt_keys.index("DP") if "DP" in fmt_keys else -1
        cols[8] = "GT:DP" if dp_idx != -1 else "GT"
        for i in range(9, len(cols)):
            vals = cols[i].split(":")
            gt = vals[gt_idx]
            cols[i] = f"{gt}:{vals[dp_idx]}" if (dp_idx != -1 and len(vals) > dp_idx) else gt
    sys.stdout.write("\t".join(cols) + "\n")
' | bgzip -@ ${THREADS} > "${WORKDIR}/PVL.for_liftover.vcf.gz"
tabix -p vcf "${WORKDIR}/PVL.for_liftover.vcf.gz"

# 2.2 Process target reference species PPR (already on PPR coordinates; apply standard filters only)
bcftools view -m1 -M2 -v snps,ref "${WORKDIR}/PPR.raw_allsites.vcf.gz" \
  | bcftools filter -i 'INFO/DP > 0 && (TYPE="ref" || (TYPE="snp" && QUAL >= 30 && QD >= 2.0 && MQ >= 40.0))' \
  | bgzip -@ ${THREADS} > "${WORKDIR}/PPR.on_PPR.clean.vcf.gz"
tabix -p vcf "${WORKDIR}/PPR.on_PPR.clean.vcf.gz"

# ==============================================================================
# 3. Liftover PVL Coordinates to PPR and Automatically Flip Alleles via transanno
#  here is an example of PVL, same pipeline for PER, PPU-N, PPU-S
# ==============================================================================
echo "Converting PAF to UCSC chain format via transanno..."

transanno minimap2chain \
    "${PAF}" \
    --output "${CHAIN}"

echo "[Step 3] Running transanno liftvcf..."

transanno liftvcf \
    --chain "${CHAIN}" \
    --original-assembly "${SRC_FA}" \
    --new-assembly "${TGT_FA}" \
    --vcf "${WORKDIR}/PVL.for_liftover.vcf.gz" \
    --output "${WORKDIR}/PVL.on_PPR.raw_lifted.vcf.gz" \
    --fail "${WORKDIR}/PVL.on_PPR.rejected.vcf.gz"

# ==============================================================================
# 4. Trim Unused Expanded ALT Alleles, Sort by PPR Coordinates, and Index
#  here is an example of PVL, same pipeline for PER, PPU-N, PPU-S
# ==============================================================================
echo "[Step 4] Trimming unused alleles and sorting lifted VCF..."

bcftools view -a "${WORKDIR}/PVL.on_PPR.raw_lifted.vcf.gz" \
  | bcftools sort -m 16G -T "${WORKDIR}/tmp/sort_PVL" -Oz -o "${WORKDIR}/PVL.on_PPR.clean.vcf.gz"
tabix -p vcf "${WORKDIR}/PVL.on_PPR.clean.vcf.gz"

# ==============================================================================
# 5. Merge Species VCFs and Extract High-Quality Biallelic SNPs for Downstream Analyses
# ==============================================================================
echo "[Step 5] Merging PVL and PPR VCFs on PPR coordinates..."

bcftools merge --threads ${THREADS} \
    "${WORKDIR}/PVL.on_PPR.clean.vcf.gz" \
    "${WORKDIR}/PER.on_PPR.clean.vcf.gz" \
    "${WORKDIR}/PPU-N.on_PPR.clean.vcf.gz" \
    "${WORKDIR}/PPU-S.on_PPR.clean.vcf.gz" \
    "${WORKDIR}/PPR.on_PPR.clean.vcf.gz" \
    -Oz -o "${WORKDIR}/merged_all.on_PPR.allsites.vcf.gz"
tabix -p vcf "${WORKDIR}/merged_all.on_PPR.allsites.vcf.gz"

# Extract strictly biallelic polymorphic SNPs with low missingness (<10%)
bcftools view -m2 -M2 -v snps -i 'F_MISSING < 0.10' \
    --threads ${THREADS} \
    "${WORKDIR}/merged_all.on_PPR.allsites.vcf.gz" \
    -Oz -o "${WORKDIR}/merged_all.on_PPR.biallelic_snps.vcf.gz"
tabix -p vcf "${WORKDIR}/merged_all.on_PPR.biallelic_snps.vcf.gz"
