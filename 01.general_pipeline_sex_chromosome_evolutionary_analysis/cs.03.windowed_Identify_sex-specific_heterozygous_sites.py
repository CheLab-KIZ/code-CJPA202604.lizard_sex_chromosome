#!/usr/bin/env python3
import argparse
import gzip
import sys

def parse_args():
    parser = argparse.ArgumentParser(description="Identify sex-specific heterozygous sites and calculate 50Kb window statistics in VCF (XY & ZW)")
    parser.add_argument("-i", "--input", required=True, help="Path to input VCF file (supports .vcf or .vcf.gz)")
    parser.add_argument("-m", "--male_list", required=True, help="Text file containing male sample names (one per line)")
    parser.add_argument("-f", "--female_list", required=True, help="Text file containing female sample names (one per line)")
    parser.add_argument("-p", "--prefix", required=True, help="Prefix for output files")
    return parser.parse_args()

def read_samples(file_path):
    with open(file_path, 'r') as f:
        return [line.strip() for line in f if line.strip()]

def normalize_gt(gt_raw):
    """Normalize genotypes, handle different separators, and filter out missing data."""
    if gt_raw == "." or "./." in gt_raw or ".|." in gt_raw or "." in gt_raw:
        return None
    
    if "/" in gt_raw:
        alleles = gt_raw.split("/")
    elif "|" in gt_raw:
        alleles = gt_raw.split("|")
    else:
        return None
        
    if len(alleles) != 2:
        return None
        
    try:
        alleles = sorted([int(a) for a in alleles])
        return f"{alleles[0]}/{alleles[1]}"
    except ValueError:
        return None

def is_heterozygous(gt):
    alleles = gt.split("/")
    return alleles[0] != alleles[1]

def is_homozygous(gt):
    alleles = gt.split("/")
    return alleles[0] == alleles[1]

def write_window_stats(out_file, chrom, wind_num, start, end, mid, site_num, valid_site_num):
    """Write window statistics to the output file."""
    prop = (site_num / valid_site_num) if valid_site_num > 0 else 0.0
    out_file.write(f"{chrom}\t{wind_num}\t{start}\t{end}\t{mid}\t{site_num}\t{valid_site_num}\t{prop:.4f}\n")

def main():
    args = parse_args()
    
    male_samples = read_samples(args.male_list)
    female_samples = read_samples(args.female_list)
    
    # Smart open for input file
    if args.input.endswith('.gz'):
        infile = gzip.open(args.input, 'rt')
    else:
        infile = open(args.input, 'r')
        
    # Prepare output files
    vcf_xy_out = open(f"{args.prefix}_XY.vcf", 'w')
    stat_xy_out = open(f"{args.prefix}_XY_50Kb_windows.txt", 'w')
    vcf_zw_out = open(f"{args.prefix}_ZW.vcf", 'w')
    stat_zw_out = open(f"{args.prefix}_ZW_50Kb_windows.txt", 'w')
    
    # Write headers for the statistics files
    stat_header = "CHROM\tWIND_NUM\tSTART\tEND\tMID\tSITE_NUM\tVALID_SITE_NUM\tPROP\n"
    stat_xy_out.write(stat_header)
    stat_zw_out.write(stat_header)
    
    male_indices = []
    female_indices = []
    
    # Window tracking variables
    window_size = 50000
    curr_chrom = None
    curr_wind_idx = None
    
    valid_sites_count = 0
    xy_sites_count = 0
    zw_sites_count = 0
    
    total_sites_scanned = 0
    
    for line in infile:
        if line.startswith('##'):
            vcf_xy_out.write(line)
            vcf_zw_out.write(line)
            continue
            
        if line.startswith('#CHROM'):
            vcf_xy_out.write(line)
            vcf_zw_out.write(line)
            header = line.strip().split('\t')
            
            for m in male_samples:
                if m in header:
                    male_indices.append(header.index(m))
                else:
                    print(f"[WARNING] Male sample {m} is not in the VCF header!", file=sys.stderr)
                    
            for f in female_samples:
                if f in header:
                    female_indices.append(header.index(f))
                else:
                    print(f"[WARNING] Female sample {f} is not in the VCF header!", file=sys.stderr)
            continue
            
        parts = line.strip().split('\t')
        chrom = parts[0]
        pos = int(parts[1])
        format_fields = parts[8].split(':')
        
        if 'GT' not in format_fields:
            continue
        gt_idx = format_fields.index('GT')
        
        # Calculate the window index for the current site
        wind_idx = (pos - 1) // window_size
        
        # If entering a new window (or switching chromosomes), output the stats of the previous window
        if curr_chrom is not None and (chrom != curr_chrom or wind_idx != curr_wind_idx):
            start = curr_wind_idx * window_size + 1
            end = start + window_size - 1
            mid = start + (window_size / 2) - 0.5
            wind_num = curr_wind_idx + 1
            
            write_window_stats(stat_xy_out, curr_chrom, wind_num, start, end, mid, xy_sites_count, valid_sites_count)
            write_window_stats(stat_zw_out, curr_chrom, wind_num, start, end, mid, zw_sites_count, valid_sites_count)
            
            # Reset counters
            valid_sites_count = 0
            xy_sites_count = 0
            zw_sites_count = 0
            
        curr_chrom = chrom
        curr_wind_idx = wind_idx
        total_sites_scanned += 1
        
        # Extract genotypes
        male_gts = set()
        female_gts = set()
        
        for idx in male_indices:
            sample_data = parts[idx].split(':')
            if len(sample_data) > gt_idx:
                gt = normalize_gt(sample_data[gt_idx])
                if gt is not None:
                    male_gts.add(gt)
                    
        for idx in female_indices:
            sample_data = parts[idx].split(':')
            if len(sample_data) > gt_idx:
                gt = normalize_gt(sample_data[gt_idx])
                if gt is not None:
                    female_gts.add(gt)
        
        # 1. Skip if all genotypes in the subset are missing
        if len(male_gts) == 0 and len(female_gts) == 0:
            continue
            
        # 2. Check if the site is a true variant in the target subset (VALID_SITE)
        all_alleles = set()
        for gt in male_gts.union(female_gts):
            all_alleles.update(gt.split('/'))
            
        # Only count as a valid site if there are at least two alleles (i.e., a true variant) in the subset
        if len(all_alleles) > 1:
            valid_sites_count += 1
        else:
            continue # Skip fixed sites with no variation
            
        # 3. Determine if it is a sex-chromosome-specific site
        # Males must be uniform, and females must be uniform
        if len(male_gts) == 1 and len(female_gts) == 1:
            m_gt = list(male_gts)[0]
            f_gt = list(female_gts)[0]
            
            m_is_het = is_heterozygous(m_gt)
            m_is_hom = is_homozygous(m_gt)
            f_is_het = is_heterozygous(f_gt)
            f_is_hom = is_homozygous(f_gt)
            
            # XY system: All males heterozygous, all females homozygous
            if m_is_het and f_is_hom:
                xy_sites_count += 1
                vcf_xy_out.write(line)
                
            # ZW system: All females heterozygous, all males homozygous
            elif f_is_het and m_is_hom:
                zw_sites_count += 1
                vcf_zw_out.write(line)

    # After the loop, do not forget to output the information for the last remaining window
    if curr_chrom is not None:
        start = curr_wind_idx * window_size + 1
        end = start + window_size - 1
        mid = start + (window_size / 2) - 0.5
        wind_num = curr_wind_idx + 1
        
        write_window_stats(stat_xy_out, curr_chrom, wind_num, start, end, mid, xy_sites_count, valid_sites_count)
        write_window_stats(stat_zw_out, curr_chrom, wind_num, start, end, mid, zw_sites_count, valid_sites_count)

    infile.close()
    vcf_xy_out.close()
    stat_xy_out.close()
    vcf_zw_out.close()
    stat_zw_out.close()
    
    print(f"\n[Processing Complete] Scanned {total_sites_scanned} sites with GT information.", file=sys.stderr)
    print(f"Please check the 4 output files starting with '{args.prefix}'.", file=sys.stderr)

if __name__ == "__main__":
    main()