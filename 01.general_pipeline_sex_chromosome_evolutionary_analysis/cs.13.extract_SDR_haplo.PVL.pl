#!/usr/bin/perl
use strict;
use warnings;

my $input_file = "Phrynocephalus_7genome.roast.haplo";
my $output_file = "Phrynocephalus_7genome.roast.SDR.haplo";
my $target_chr = "Chr01";
my $start_pos = 1;
my $end_pos = 30100000;

open my $in_fh, '<', $input_file or die "Cannot open input file: $!";
open my $out_fh, '>', $output_file or die "Cannot create output file: $!";

while (my $line = <$in_fh>) {
    chomp $line;
    
    if ($. == 1) {
        print $out_fh "$line\n";
        next;
    }
    
    my @fields = split(/\t/, $line);
    my $chromosome = $fields[0];
    my $position = $fields[1];
    
    if ($chromosome eq $target_chr && $position >= $start_pos && $position <= $end_pos) {
        print $out_fh "$line\n";
    }
}

close $in_fh;
close $out_fh;

print "Extraction completed!\n";
