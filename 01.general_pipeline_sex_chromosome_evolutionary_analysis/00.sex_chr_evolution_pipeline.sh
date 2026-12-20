###################################################################################################################
######## 1. Species tree construction

### Calculate Single Copy Orthologues of five species/lineages
orthofinder  -f ./protein_per_species -t 36 -a 36

### Align CDS sequence
prank -d=$inFile -o=$outFile -codon -F -quiet

### Trim the alignment
Gblocks $file -t=c -b5=h -e=.gb

### Extract four-fold degenerate (4D) sites using FasParser2 (GUI)
### Concatenate 4Dsite alignments to FASTA format (use catfasta2phyml.pl from https://github.com/nylander/catfasta2phyml)
catfasta2phyml.pl --intersect -f ./*.4Dsite.fas > 01.conca_cds_4d_intersect_phrynocephalus_5sp.fas 2> 01.conca_cds_4d_intersect_phrynocephalus_5sp.partitions.txt

### Convert to Phylip format (use Fasta2Phylip.pl from https://github.com/jvollme/fasta2phylip)
Fasta2Phylip.pl 01.conca_cds_4d_intersect_phrynocephalus_5sp.fas 01.conca_cds_4d_intersect_phrynocephalus_5sp.phy

### Maximum likelihood (ML) phylogenetic reconstruction
iqtree2 -s 01.conca_cds_4d_intersect_phrynocephalus_5sp.fas -o PPR -T 36 -m MFP -B 1000 --bnni --prefix res_tree.4d.phrynocephalus_5sp

### Divergence times estimation
baseml baseml.ctl
mcmctree mcmctree-step1.ctl
mcmctree mcmctree-step2.ctl

### Filt the CDS alignment and coalescent species tree using ASTRAL-hybrid
python cs.01.filt_4d_alignments.py
iqtree2 -S 05.single_copy_orthologue.aligned.rename.trim_gb_file.4d.filter -m GTR+G -abayes -T 16 --prefix Phryno_4d_6157
sed 's/)\//)/g' Phryno_4d_6157.treefile > Phryno_4d_6157.clean.treefile
astral-hybrid -B -i Phryno_4d_6157.clean.treefile -o Phryno_4d_6157_wASTRAL.tre --root PPR -t 16 -u 1

### Estimate species tree using 100 randomly sampled independent 4D loci by StarBEAST3 
python cs.02.sample_random100_loci.py
beast -java -threads 8 -overwrite starbeast3_random100_loci.xml
treeannotator -burnin 20 -height mean species.trees starbeast3_random100_loci_MCC.tre

#################################################################################################################
###### 2. Sexually differentiated region (SDR) identification

### Calculate FST between male and female
vcftools --gzvcf species.female_male.vcf.gz --weir-fst-pop list_female --weir-fst-pop list_male --fst-window-size 50000 --out res.FST.male_female.win50k

### Identify sex-specific heterozygous sites and calculate 50 kb window statistics 
python cs.03.windowed_Identify_sex-specific_heterozygous_sites.py -i species.female_male.vcf.gz -m male_list -f female_list -p Prefix

###################################################################################################################
######## Sequence alignment and format conversion

### Pairwise alignment 
minimap2 -cx asm10 -t 20 --cs=long genome1.fasta genome2.fasta > res.genome1.genome2.paf

### Alignment quality filtering
perl cs.04.filt_paf.pl 10000 50

### Convert paf to maf
paftools.js view -f maf res.genome1.genome2.paf > res.genome1.genome2.convert.maf
single_cov2  res.genome1.genome2.convert.maf >  res.genome1.genome2.convert.sing.maf

### Change name
while read -r s1 s2 || [ -n "$s1" ]
do
    s1=${s1%$'\r'}
    s2=${s2%$'\r'}
    [ -z "$s1" ] && continue
    awk "/^s/ {\$2 = (++s % 2 ? \"${s1}.\" : \"${s2}.\") \$2} 1" "res.${s1}.${s2}.convert.sing.maf" > "res.${s1}.${s2}.convert.sing.chn.maf" &
done < names.txt
wait

### Convert maf to haplotype format
echo genome2 > indv.genome1_genome2.txt
python cs.04.maf2tab.py -i res.genome1.genome2.convert.sing.chn.maf -I indv.genome1_genome2.txt
sed "s/ref/genome1/g" res.genome1.genome2.convert.sing.chn.tab > res.genome1.genome2.convert.sing.chn.haplo

### Get multiple alignments using ROAST (MULTIZ) and convert to haplotype format
roast + E=PVL_hap2 "(((PPUN_hap1 PPUN_hap2) PPUS) ((PVL_hap1 PVL_hap2) PER)) PPR" *.sing.chn.maf Phrynocephalus_7genome.roast.maf
python cs.05.maf2tab.py -i Phrynocephalus_7genome.roast.maf -I indv.TNAME.txt --n2g
sed "s/ref/PVL_hap2/g" Phrynocephalus_7genome.roast.tab > Phrynocephalus_7genome.roast.haplo

###################################################################################################################
########  3. Genetic Distance and Mapping Depth analysis

### Calculate pairwise sequence divergence
python cs.06.calculate_Genetic_Divergence.py -i res.genome1.genome2.convert.sing.chn.haplo -c chromlen.genome1.txt -o gen_div.genome1_genome2.50kw.tsv -s1 genome1 -s2 genome2 -w 50000 -t 50000

### Mapping depth analysis
for i in $(cat Windows.txt);do samtools coverage sample.bam -r ${i} | sed '1d' >> sample.coverage.out;done
awk 'BEGIN{OFS="\t"} FNR==1{s=FILENAME; sub(/.*\//,"",s); sub(/\.coverage\.out$/,"",s); h=h OFS s; f++} {a[FNR]=(f==1?$1 OFS $2 OFS $3:a[FNR]) OFS $7; if(f==1) n=FNR} END{print "Chrom\tStart\tEnd" h; for(i=1;i<=n;i++) print a[i]}' *.coverage.out > res_ref.combined_all_samples.coverage.txt
# for reference Z+W+autosomes
perl cs.07.depth_norm_sex_stats_ZW_auto_ref.pl res_refZW.combined_all_samples.coverage.txt gender_file.txt res_refZW.combined_all_samples.coverage.norm 
# for reference Z+autosomes
perl cs.08.depth_norm_sex_stats_Z_auto_ref.pl res_refZ.combined_all_samples.coverage.txt gender_file.txt res_refZ.combined_all_samples.coverage.norm 


###################################################################################################################
######## 4. Synteny analysis by NGenomeSyn

### Convert paf file to link file
GetTwoGenomeSyn.pl Paf2Link $file 10000 $file.link

### Synteny plot by NGenomeSyn
NGenomeSyn -InConf $file.conf -OutPut $file


###################################################################################################################
######## 5. LD analysis

### Extract High-Quality Biallelic SNPs on Chr01
bcftools view -r Chr01:1-35000000 -m2 -M2 -v snps "${VCF}" | bcftools view -i 'F_MISSING<=0.1 && MAF>=0.05' -Oz -o Chr01_35Mb.clean.vcf.gz

### Thin SNPs at Uniform Physical Intervals for Global LD Heatmap
plink --vcf Chr01_35Mb.clean.vcf.gz --double-id --allow-extra-chr --bp-space 25000 --make-bed --out Chr01_35Mb.thin25kb

### Compute Pairwise r^2 Matrix for All Individuals (F + M)
plink --bfile Chr01_35Mb.thin25kb --keep "all_FM_samples.txt" --allow-extra-chr --r2 square --out Chr01_35Mb.FM_r2


###################################################################################################################
######## 6. Master sex determining region (MSDR) identification

### Extract orthologous base-pair matches from maf
python cs.09.maf2base_map.py -i res.genome1.genome2.convert.sing.chn.maf -o res.genome1.genome2.base_map.tsv

### Calculate shared female-specific heterozygous SNPs
python cs.10.count_shared_heterozygous_snps.py --pv_vcf MaleHomFemhet.PVL.Chr01.vcf --ppn_vcf MaleHomFemhet.PPUN.Chr01.vcf --homology res.PVL.PPUN.base_map.tsv --pv_stat_out res.stat_shared_SNP.win50kb.PVL.txt --ppn_stat_out res.stat_shared_SNP.win50kb.PPUN.txt --pv_vcf_out MaleHomFemhet.PVL.Chr01.shared.vcf --ppn_vcf_out MaleHomFemhet.PPUN.Chr01.shared.vcf


###################################################################################################################
######## 7. Evolutionary analysis of MSDR

### Extract MSDR alignment and convert to fasta format
python cs.11.HaploExtrMRNA.py -i Phrynocephalus_7genome.roast.haplo -g MSDR_region.gff -o MSDR_region -p Phrynocephalus_7genome.MSDR --all --fasta --no-ref

### Trim MSDR alignment fasta
trimal -in Phrynocephalus_7genome.MSDR.fasta -out Phrynocephalus_7genome.MSDR.trim.gt08.fasta -gt 0.8

### Phylogeny construction and divergence time estimation
iqtree2 -s Phrynocephalus_7genome.MSDR.trim.gt08.fasta --seqtype DNA -T 20 -m MFP -B 1000 --bnni --prefix Phrynocephalus_7genome.MSDR
baseml baseml.ctl
mcmctree mcmctree-step1.ctl
mcmctree mcmctree-step2.ctl

### Pairwise genetic divergence of MSDR
python cs.12.cal_pdistance_MSDR.py Phrynocephalus_7genome.MSDR.trim.gt08.fasta


###################################################################################################################
######## 8. Introgression analysis

### Merge the vcf files of all species
bash ./sub_script.01.get_merged_vcf.sh

### Patterson's D statistics 
Dsuite Dtrios merged_all.on_PPR.biallelic_snps.vcf.gz Group_sets.txt

### Windowed introgression statistics including f_dM
Dsuite Dinvestigate -w 100,25 merged_all.on_PPR.biallelic_snps.vcf.gz Group_sets.txt test_trios.txt


###################################################################################################################
######## 9. Sliding-window tree construction for the SDR

### Extract SDR haplotype alignment 
perl cs.13.extract_SDR_haplo.PVL.pl

### Split the alignment in 50 kb sliding windows and convert to fasta format
python cs.14.HaploSlidWind-v2.3.py -i Phrynocephalus_7genome.roast.SDR.haplo  -o ./windows_fasta_SDR.50k/Phr_7genome.win50k -w 50000 --fasta --no-ref -c PVL_hap2.Chr.length

### Trim fasta
for file in *.fasta; do
    trimal -in $file -out ${file%.fasta}.trim.gt08.fasta -gt 0.8
done

### Build tree
for file in *.gt08.fasta; do
    iqtree2 -s $file --seqtype DNA -T 20 -m MFP -B 1000 --prefix ../dir_res_tree/res_tre.${file%.trim.gt08.fasta}
done


###################################################################################################################
######## 10. Ancestral state reconstruction analysis of climatic niches

R CMD BATCH sub_script.02.Ancestral_state_reconstruction_analysis.R
