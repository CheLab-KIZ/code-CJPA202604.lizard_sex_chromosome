# Single-cell RNA-seq reference construction and read mapping.


source ~/biosoft/seeksoultools.1.2.2/bin/activate

~/biosoft/seeksoultools.1.2.2/bin/STAR \
  --runMode genomeGenerate \
  --runThreadN 16 \
  --genomeDir /workdir/PPN/1-mkref/star \
  --genomeFastaFiles /workdir/PPN/1-mkref/Phr_put.fasta \
  --sjdbGTFfile /workdir/PPN/1-mkref/Phr_put.gtf \
  --sjdbOverhang 149 \
  --limitGenomeGenerateRAM 17179869184     


seeksoultools rna run \
--fq1 /workdir/PPN/fastq/sample1_S01_L000_R1_001.fastq.gz \
--fq2 /workdir/PPN/fastq/sample1_S01_L000_R2_001.fastq.gz \
--samplename sample1 \
--genomeDir /workdir/PPN/1-mkref/star \
--gtf /workdir/PPN/1-mkref/Phr_put.gtf \
--chemistry DDV2 \
--core 10 \
--include-introns 