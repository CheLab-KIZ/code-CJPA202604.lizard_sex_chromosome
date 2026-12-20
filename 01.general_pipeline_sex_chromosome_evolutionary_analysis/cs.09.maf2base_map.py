import sys
import argparse

def parse_maf_to_list(input_maf, output_tsv):
    with open(input_maf, 'r') as maf, open(output_tsv, 'w') as out:
        out.write("ref_chr\tref_pos_1based\tref_strand\tquery_chr\tquery_pos_1based\tquery_strand\tref_base\tquery_base\n")

        block_count = 0
        s_lines = []

        def process_block(lines):
            ref_line = lines[0]
            query_line = lines[1]

            ref_chr = ref_line[1]
            ref_start = int(ref_line[2])
            ref_strand = ref_line[4]
            ref_src_size = int(ref_line[5])
            ref_seq = ref_line[6]

            query_chr = query_line[1]
            query_start = int(query_line[2])
            query_strand = query_line[4]
            query_src_size = int(query_line[5])
            query_seq = query_line[6]

            if ref_strand == '+':
                curr_ref_pos = ref_start
            else:
                curr_ref_pos = ref_src_size - ref_start - 1

            if query_strand == '+':
                curr_query_pos = query_start
            else:
                curr_query_pos = query_src_size - query_start - 1

            for r_char, q_char in zip(ref_seq, query_seq):
                if r_char != '-' and q_char != '-':
                    out.write(f"{ref_chr}\t{curr_ref_pos + 1}\t{ref_strand}\t"
                              f"{query_chr}\t{curr_query_pos + 1}\t{query_strand}\t"
                              f"{r_char}\t{q_char}\n")

                if r_char != '-':
                    if ref_strand == '+':
                        curr_ref_pos += 1
                    else:
                        curr_ref_pos -= 1

                if q_char != '-':
                    if query_strand == '+':
                        curr_query_pos += 1
                    else:
                        curr_query_pos -= 1

        for line in maf:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            if line.startswith('a'):
                if len(s_lines) >= 2:
                    process_block(s_lines)
                    block_count += 1
                s_lines = []
                
            elif line.startswith('s'):
                s_lines.append(line.split())

        if len(s_lines) >= 2:
            process_block(s_lines)
            block_count += 1

    print(f"Done! Processed {block_count} blocks. File saved to: {output_tsv}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="MAF to 1-based base-mapping with strand info.")
    parser.add_argument("-i", "--input", required=True, help="Input .maf file")
    parser.add_argument("-o", "--output", required=True, help="Output .tsv file")

    args = parser.parse_args()
    parse_maf_to_list(args.input, args.output)
