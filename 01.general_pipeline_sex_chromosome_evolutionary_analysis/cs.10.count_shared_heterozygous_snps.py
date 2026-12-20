import argparse
import gzip
import bisect
import sys

def open_file(filename):
    """Support automatic recognition and reading of gzip compressed files or plain text files."""
    if filename.endswith('.gz'):
        return gzip.open(filename, 'rt')
    return open(filename, 'r')

def load_vcf_positions(vcf_file):
    """Read VCF file and return a set of 1-based SNP positions."""
    snps = set()
    print(f"Index positions from: {vcf_file}")
    with open_file(vcf_file) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) > 1:
                pos = int(parts[1])
                snps.add(pos)
    return snps

def filter_and_save_vcf(input_vcf, output_vcf, shared_pos_set):
    """Read input VCF and write lines to output if the position is in shared_pos_set."""
    print(f"Generating filtered VCF: {output_vcf}")
    with open_file(input_vcf) as fin, open(output_vcf, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                fout.write(line)
                continue
            parts = line.split('\t')
            if int(parts[1]) in shared_pos_set:
                fout.write(line)

def count_in_windows(outfile, start_range, end_range, total_set, same_base_set, window_size=50000):
    """
    Statistically count SNPs in windows.
    - Total_Shared_Count: Any shared SNP.
    - SameBase_Shared_Count: Shared SNPs where bases match (a subset of Total).
    """
    total_list = sorted(list(total_set))
    same_list = sorted(list(same_base_set))

    print(f"Writing window statistics to: {outfile}")
    with open(outfile, 'w') as f:
        # Updated header names to reflect the new logic
        f.write("Chromosome\tWindow_Start\tWindow_End\tTotal_Shared_SNP_Count\tSameBase_Shared_SNP_Count\n")
        
        for w_start in range(start_range, end_range + 1, window_size):
            w_end = min(w_start + window_size - 1, end_range)
            
            # Count for Total Shared
            c_total = bisect.bisect_right(total_list, w_end) - bisect.bisect_left(total_list, w_start)
            # Count for Same-Base (Subset)
            c_same = bisect.bisect_right(same_list, w_end) - bisect.bisect_left(same_list, w_start)
            
            f.write(f"Chr01\t{w_start}\t{w_end}\t{c_total}\t{c_same}\n")

def main():
    parser = argparse.ArgumentParser(description="Analyze shared SNPs: Total shared vs Same-base subset.")
    parser.add_argument("--pv_vcf", required=True, help="Input: PV female-specific VCF")
    parser.add_argument("--ppn_vcf", required=True, help="Input: PPN female-specific VCF")
    parser.add_argument("--homology", required=True, help="Input: Homology mapping file")
    parser.add_argument("--pv_stat_out", required=True, help="Output: PV window stats")
    parser.add_argument("--ppn_stat_out", required=True, help="Output: PPN window stats")
    parser.add_argument("--pv_vcf_out", required=True, help="Output: PV shared SNPs VCF")
    parser.add_argument("--ppn_vcf_out", required=True, help="Output: PPN shared SNPs VCF")
    args = parser.parse_args()

    # 1. Load SNP positions
    pv_all_pos = load_vcf_positions(args.pv_vcf)
    ppn_all_pos = load_vcf_positions(args.ppn_vcf)

    # Sets to store results
    pv_total_shared, pv_same_shared = set(), set()
    ppn_total_shared, ppn_same_shared = set(), set()

    # 2. Process homology file
    print(f"Processing homology mapping from: {args.homology}")
    with open_file(args.homology) as f:
        header = f.readline().strip().split('\t')
        idx = {col: i for i, col in enumerate(header)}
        
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) <= max(idx.values()): continue
            
            try:
                ref_pos = int(parts[idx['ref_pos_1based']])
                query_pos = int(parts[idx['query_pos_1based']])
            except ValueError: continue
            
            # Logic: If both exist at homologous sites
            if (ref_pos in pv_all_pos) and (query_pos in ppn_all_pos):
                # This is a 'Total Shared SNP'
                pv_total_shared.add(ref_pos)
                ppn_total_shared.add(query_pos)
                
                # Further check if bases are the same
                ref_base = parts[idx['ref_base']].upper()
                query_base = parts[idx['query_base']].upper()
                
                if ref_base == query_base:
                    pv_same_shared.add(ref_pos)
                    ppn_same_shared.add(query_pos)

    print(f"Found {len(pv_total_shared)} total shared SNP pairs, {len(pv_same_shared)} of which have same bases.")

    # 3. Output filtered VCFs (Containing all shared SNPs)
    filter_and_save_vcf(args.pv_vcf, args.pv_vcf_out, pv_total_shared)
    filter_and_save_vcf(args.ppn_vcf, args.ppn_vcf_out, ppn_total_shared)

    # 4. Output window statistics
    # PV range: 1 to 30,100,000
    count_in_windows(args.pv_stat_out, 1, 30100000, pv_total_shared, pv_same_shared)
    # PPN range: 7,300,001 to 31,600,000
    count_in_windows(args.ppn_stat_out, 7300001, 31600000, ppn_total_shared, ppn_same_shared)
    
    print("\nProcessing complete.")

if __name__ == "__main__":
    main()