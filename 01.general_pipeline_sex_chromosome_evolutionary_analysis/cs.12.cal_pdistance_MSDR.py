import itertools
import sys


def read_fasta(fasta_path):
    seqs = {}
    curr = None
    buf = []
    with open(fasta_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if curr is not None:
                    seqs[curr] = "".join(buf).upper()
                curr = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if curr is not None:
            seqs[curr] = "".join(buf).upper()
    return seqs


def calc_pairwise_pdist(fasta_path):
    seqs = read_fasta(fasta_path)
    names = list(seqs.keys())
    valid_bases = {"A", "T", "C", "G"}

    mat = {n1: {n2: 0.0 for n2 in names} for n1 in names}
    rows = []

    for s1_name, s2_name in itertools.combinations(names, 2):
        s1 = seqs[s1_name]
        s2 = seqs[s2_name]
        n_valid = 0
        n_diff = 0
        for b1, b2 in zip(s1, s2):
            if b1 in valid_bases and b2 in valid_bases:
                n_valid += 1
                if b1 != b2:
                    n_diff += 1

        pdist = (n_diff / n_valid) if n_valid > 0 else float("nan")
        mat[s1_name][s2_name] = pdist
        mat[s2_name][s1_name] = pdist
        rows.append({
            "Seq1": s1_name,
            "Seq2": s2_name,
            "Valid_bp": n_valid,
            "Diff_bp": n_diff,
            "p_distance": pdist,
        })

    return names, mat, rows


def write_outputs(prefix, names, mat, rows):
    mat_file = f"{prefix}_pairwise_pdist_matrix.tsv"
    with open(mat_file, "w") as out:
        out.write("\t" + "\t".join(names) + "\n")
        for n1 in names:
            vals = [f"{mat[n1][n2]:.6f}" for n2 in names]
            out.write(n1 + "\t" + "\t".join(vals) + "\n")

    sum_file = f"{prefix}_pairwise_pdist_summary.tsv"
    with open(sum_file, "w") as out:
        out.write("Seq1\tSeq2\tValid_bp\tDiff_bp\tp_distance\n")
        for r in rows:
            out.write(
                f"{r['Seq1']}\t{r['Seq2']}\t{r['Valid_bp']}\t"
                f"{r['Diff_bp']}\t{r['p_distance']:.6f}\n"
            )


if __name__ == "__main__":
    msdr_fasta = sys.argv[1] if len(sys.argv) >= 2 else "MSDR_trimmed.fa"

    names, msdr_mat, msdr_rows = calc_pairwise_pdist(msdr_fasta)
    write_outputs("MSDR", names, msdr_mat, msdr_rows)
    print("Done: MSDR_pairwise_pdist_matrix.tsv & MSDR_pairwise_pdist_summary.tsv")