# Single-cell RNA-seq reference construction and read mapping.


source ~/biosoft/seeksoultools.1.2.2/bin/activate

~/biosoft/seeksoultools.1.2.2/bin/STAR \
  --runMode genomeGenerate \
  --runThreadN 16 \
  --genomeDir /workdir/PV/1-mkref/star \
  --genomeFastaFiles /workdir/PV/1-mkref/Phr_vla.fasta \
  --sjdbGTFfile /workdir/PV/1-mkref/Phr_vla.gtf \
  --sjdbOverhang 149 \
  --limitGenomeGenerateRAM 17179869184


seeksoultools rna run \
--fq1 /workdir/PV/sample1_S01_L000_R1_001.fastq.gz \
--fq2 /workdir/PV/sample1_S01_L000_R2_001.fastq.gz \
--samplename sample1 \
--genomeDir /workdir/PV/1-mkref/star \
--gtf /workdir/PV/1-mkref/Phr_vla.gtf \
--chemistry DDV2 \
--core 10 \
--include-introns 
