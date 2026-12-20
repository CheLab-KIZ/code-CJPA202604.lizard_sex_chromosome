#!/usr/bin/env python3
# -*- coding:utf-8 -*-

# Func: Calculate genetic divergence between two species using sliding windows.
# Usage: haploGenDivSlidWind.py [-h] -i INPUT -c CHROM_LENGTH -o OUTPUT -s1 SPECIES1 -s2 SPECIES2
#                               -w WINDOW_SIZE -t STEP_SIZE [-m MIN_SITENUM]


import argparse
import math
import gzip


def open_file(filename):
    # Determine if input file is gzipped
    if filename.endswith(".gz"):
        return gzip.open(filename, 'rt')  # Open gzipped file in text mode
    else:
        return open(filename, 'r')  # Open regular text file


def process_completed_windows(windows_data, chrom, chrom_end, window_size, step_size, min_sitenum, outfile, current_windows, complete_all=False):
    """
    Process all the completed windows and calculate genetic divergence.
    If `complete_all` is True, output all windows, otherwise only output windows that have finished counting.
    """
    if complete_all:
        # Output all windows in the dictionary, regardless of whether they are completed
        for k in windows_data.keys():
            variant_sites, total_sites = windows_data[k]
            # Skip the window if total_sites is less than the minimum allowed
            if total_sites < min_sitenum:
                continue

            # Calculate the start and end positions of the window
            window_start = 1 + (k - 1) * step_size
            window_end = (k - 1) * step_size + window_size

            if chrom_end < window_end:
                window_end = chrom_end

            # Calculate genetic divergence
            genetic_divergence = variant_sites / total_sites

            # Output the result
            outfile.write(f"{chrom}\t{window_start}\t{window_end}\t{genetic_divergence}\t{total_sites}\n")
            outfile.flush()
    else:
        # Otherwise, process only the completed windows (those not in current_windows)
        completed_windows = [k for k in windows_data.keys() if k not in current_windows]

        for k in completed_windows:
            variant_sites, total_sites = windows_data[k]

            # Skip the window if total_sites is less than the minimum allowed
            if total_sites < min_sitenum:
                continue

            # Calculate the start and end positions of the window
            window_start = 1 + (k - 1) * step_size
            window_end = (k - 1) * step_size + window_size

            if chrom_end < window_end:
                window_end = chrom_end

            # Calculate genetic divergence
            genetic_divergence = variant_sites / total_sites

            # Output the result
            outfile.write(f"{chrom}\t{window_start}\t{window_end}\t{genetic_divergence}\t{total_sites}\n")
            outfile.flush()

            # Remove the processed window from the dictionary
            del windows_data[k]


def calculate_genetic_divergence(haploid_file, species1, species2, window_size, step_size, min_sitenum, output_file,
                                 chrom_length_file):
    # Read chromosome length file
    chrom_lengths = {}
    with open(chrom_length_file, 'r') as chrom_file:
        for line in chrom_file:
            chrom_name, length = line.strip().split("\t")
            chrom_lengths[chrom_name] = int(length)

    # Open input and output files
    with open_file(haploid_file) as infile, open(output_file, 'w') as outfile:
        print(f"Calulating genetic divergences between {species1} and {species2} using [{window_size}:{step_size}] sliding windows.")
        # Write header
        outfile.write("chorm\tstart\tend\tgen_div\tsite_num\n")

        # Read header
        header = infile.readline().strip().split("\t")

        # Get the index of the species1 and species2 columns
        species1_index = header.index(species1)  # Get the index of species1
        species2_index = header.index(species2)  # Get the index of species2

        # Initialize variables
        windows_data = {}
        current_windows = set()  # a set to keep track of currently active windows
        last_chr = None
        chrom_end = 0

        for line in infile:
            line = line.strip().split("\t")
            chrom = line[0]
            pos = float(line[1])
            alleles = line[2:]

            # Get the base for both species and convert to uppercase
            species1_base = alleles[species1_index - 2].upper()
            species2_base = alleles[species2_index - 2].upper()

            # Skip gap, missing, and ambiguous bases
            discard = {'N', '?', '-', 'R', 'Y', 'S', 'W', 'K', 'M', 'B', 'D', 'H', 'V'}
            if species1_base in discard or species2_base in discard:
                continue  # Skip this position

            if chrom in chrom_lengths:
                chrom_end = chrom_lengths[chrom]
                if not last_chr:
                    last_chr = chrom
                # If a new chromosome is encountered, process the previously completed windows
                if chrom != last_chr:
                    process_completed_windows(windows_data, last_chr, chrom_end, window_size, step_size, min_sitenum, outfile,
                                              current_windows, complete_all=True)
                    # Reset collection of windows for new chromosome
                    windows_data.clear()
                    last_chr = chrom

                # Calculate the window indices for the current position
                min_k = math.ceil((pos - window_size) / step_size) + 1
                max_k = math.floor((pos - 1) / step_size) + 1
                current_windows.clear()

                # Skip the position if it is not within any valid window range
                if min_k <= max_k:
                    for k in range(min_k, max_k + 1):
                        # Add the data for this position to the corresponding window
                        if k not in windows_data:
                            windows_data[k] = [0, 0]  # [variant_sites, total_sites]
                        # Add k to the list of currently active windows
                        current_windows.add(k)

                        windows_data[k][1] += 1  # Increase the total sites count
                        if species1_base != species2_base:  # If the genotypes are different
                            windows_data[k][0] += 1  # Increase the variant sites count

                    # After processing the current line, check for completed windows and output them
                    process_completed_windows(windows_data, chrom, chrom_end, window_size, step_size, min_sitenum, outfile, current_windows)

        # After finishing the file, process remaining windows that were not output yet
        if windows_data and last_chr in chrom_lengths:
            process_completed_windows(windows_data, last_chr, chrom_end, window_size, step_size, min_sitenum, outfile,
                                      current_windows, complete_all=True)


def main():
    parser = argparse.ArgumentParser(description="haploGenDivSlidWind: Calculate genetic divergence between two species using sliding windows.",
                                     formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("-i", "--input", required=True, help="input haploid file (uncompressed or gz-compressed)")
    parser.add_argument("-c", "--chrom-length", required=True, help="chromosome length file (two columns: chrom length; tab-separated)")
    parser.add_argument("-o", "--output", required=True, help="output file to save genetic divergence results")
    parser.add_argument("-s1", "--species1", required=True, help="first species or sample name")
    parser.add_argument("-s2", "--species2", required=True, help="second species or sample name")
    parser.add_argument("-w", "--window-size", type=int, required=True, help="size of the sliding window (physical genomic window; bp)")
    parser.add_argument("-t", "--step-size", type=int, required=True, help="step size for the sliding window (bp)")
    parser.add_argument("-m", "--min-sitenum", type=int, default=0, help="minimum total sites number for a window to be considered")

    args = parser.parse_args()

    # Call the function to calculate genetic divergence
    calculate_genetic_divergence(args.input, args.species1, args.species2, args.window_size, args.step_size,
                                 args.min_sitenum, args.output, args.chrom_length)


if __name__ == "__main__":
    main()
