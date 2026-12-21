#!/usr/bin/env bash
set -euo pipefail

# Usage: bash script.ATAC-seq_analysis.PPUN.sh <sample_id>
# Dependencies: FastQC, Trimmomatic, Bowtie2, SAMtools, Picard, deepTools (bamCoverage), MACS2
# Note: Replace chr_w/chr_z below with the actual chromosome/scaffold IDs in your phased assembly.

sample="${1:?Usage: bash $0 <sample_id>}"

## 0. Environment 
base_dir="/home/ATAC/PPUN"
genome="${base_dir}/00.genome/PPUN.genome.fasta"
genome_bowtie2_index="${base_dir}/00.genome/Phrput_PPUN"
chr_w="ChrW"
chr_z="ChrZ"
gsize_w="0.227e9"
gsize_z="0.225e9"

rawdata_dir="${base_dir}/00.Rawdata_dir"
cleandata_dir="${base_dir}/01.Cleandata_dir_ne"
fastqc_dir="${base_dir}/02.fastqc"
bam_dir="${base_dir}/03.bam"
bw_dir="${base_dir}/03.bwdir"
peak_dir="${base_dir}/04.peaks"

mkdir -p "${cleandata_dir}" \
         "${fastqc_dir}/raw_qc1" \
         "${fastqc_dir}/clean_qc2" \
         "${bam_dir}" \
         "${bw_dir}" \
         "${peak_dir}/W" "${peak_dir}/Z"

## 1. FastQC for raw data
fastqc -t 10 -o "${fastqc_dir}/raw_qc1" \
    "${rawdata_dir}/${sample}/${sample}_R1.fastq.gz" \
    "${rawdata_dir}/${sample}/${sample}_R2.fastq.gz"

## 2. Trim adapters and low-quality bases
JAVA_TOOL_OPTIONS="-Xmx16g" trimmomatic PE -phred33 -threads 4 \
    "${rawdata_dir}/${sample}/${sample}_R1.fastq.gz" \
    "${rawdata_dir}/${sample}/${sample}_R2.fastq.gz" \
    -baseout "${cleandata_dir}/${sample}.clean.fq.gz" \
    ILLUMINACLIP:NexteraPE-PE.fa:2:30:10:2:true \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

## 3. FastQC for clean data
cleanR1="${cleandata_dir}/${sample}.clean_1P.fq.gz"
cleanR2="${cleandata_dir}/${sample}.clean_2P.fq.gz"
fastqc -t 10 -o "${fastqc_dir}/clean_qc2" "${cleanR1}" "${cleanR2}"

## 4. Align reads to the phased reference genome (autosomes + Z + W)
if [[ ! -f "${genome_bowtie2_index}.1.bt2" && ! -f "${genome_bowtie2_index}.1.bt2l" ]]; then
    bowtie2-build "${genome}" "${genome_bowtie2_index}"
fi

bowtie2 --very-sensitive -p 30 --phred33 -I 10 -X 1000 \
    -x "${genome_bowtie2_index}" \
    -1 "${cleanR1}" -2 "${cleanR2}" \
    -S "${bam_dir}/${sample}.sam" \
    2> "${bam_dir}/${sample}_Align_Summary.log"

samtools sort -O bam -@ 30 -o "${bam_dir}/${sample}.sorted.bam" "${bam_dir}/${sample}.sam"
samtools index -@ 30 "${bam_dir}/${sample}.sorted.bam"
rm -f "${bam_dir}/${sample}.sam"

samtools view -@ 30 -q 10 -b "${bam_dir}/${sample}.sorted.bam" > "${bam_dir}/${sample}.sorted.q10.bam"
samtools index -@ 30 "${bam_dir}/${sample}.sorted.q10.bam"

## 5. Remove PCR duplicates and index
picard MarkDuplicates \
    INPUT="${bam_dir}/${sample}.sorted.q10.bam" \
    OUTPUT="${bam_dir}/${sample}.sorted.q10.rmdup.bam" \
    METRICS_FILE="${bam_dir}/${sample}.sorted.q10.rmdup.metrics" \
    VALIDATION_STRINGENCY=LENIENT \
    REMOVE_DUPLICATES=TRUE \
    MAX_FILE_HANDLES_FOR_READ_ENDS_MAP=1000

samtools index -@ 10 "${bam_dir}/${sample}.sorted.q10.rmdup.bam"

## 6. Extract Z/W chromosome BAMs and generate per-chromosome RPKM signal tracks
samtools view -b "${bam_dir}/${sample}.sorted.q10.rmdup.bam" "${chr_w}" > "${bam_dir}/${sample}.sorted.q10.rmdup.W.bam"
samtools index -@ 10 "${bam_dir}/${sample}.sorted.q10.rmdup.W.bam"
bamCoverage -b "${bam_dir}/${sample}.sorted.q10.rmdup.W.bam" \
    -o "${bw_dir}/${sample}.sorted.q10.rmdup.W.RPKM.bw" \
    -p 40 --binSize 10 --extendReads --normalizeUsing RPKM

samtools view -b "${bam_dir}/${sample}.sorted.q10.rmdup.bam" "${chr_z}" > "${bam_dir}/${sample}.sorted.q10.rmdup.Z.bam"
samtools index -@ 10 "${bam_dir}/${sample}.sorted.q10.rmdup.Z.bam"
bamCoverage -b "${bam_dir}/${sample}.sorted.q10.rmdup.Z.bam" \
    -o "${bw_dir}/${sample}.sorted.q10.rmdup.Z.RPKM.bw" \
    -p 40 --binSize 10 --extendReads --normalizeUsing RPKM

## 7. MACS2 peak calling for W and Z chromosomes
macs2 callpeak -t "${bam_dir}/${sample}.sorted.q10.rmdup.W.bam" \
    -f BAM -g "${gsize_w}" -n "${sample}" \
    -B -q 0.05 --SPMR --nomodel --shift 100 --extsize 200 --call-summits \
    --outdir "${peak_dir}/W"

macs2 callpeak -t "${bam_dir}/${sample}.sorted.q10.rmdup.Z.bam" \
    -f BAM -g "${gsize_z}" -n "${sample}" \
    -B -q 0.05 --SPMR --nomodel --shift 100 --extsize 200 --call-summits \
    --outdir "${peak_dir}/Z"