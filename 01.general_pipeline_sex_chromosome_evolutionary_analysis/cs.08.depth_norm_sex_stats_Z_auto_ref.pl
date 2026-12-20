#!/usr/bin/perl
use strict;
use warnings;


if (@ARGV != 3) {
    die "Usage: $0 <depth_file> <gender_file> <output_prefix>\n";
}

my ($depth_file, $gender_file, $output_prefix) = @ARGV;


my %gender;
open my $gender_fh, '<', $gender_file or die "Cannot open $gender_file: $!";
while (<$gender_fh>) {
    chomp;
    my ($sample, $sex) = split /\s+/;  
    $gender{$sample} = $sex if $sex;  
}
close $gender_fh;


open my $depth_fh, '<', $depth_file or die "Cannot open $depth_file: $!";
my $header = <$depth_fh>;
chomp $header;
my @fields = split /\t/, $header;


if (@fields < 4) {
    die "Input file must have at least 4 columns (Chrom, Start, End, and at least one sample)\n";
}


my @samples = @fields[3..$#fields];

print "Found " . scalar(@samples) . " samples in depth file\n";
print "Found " . scalar(keys %gender) . " samples in gender file\n";


my @samples_without_gender;
foreach my $sample (@samples) {
    if (!exists $gender{$sample}) {
        push @samples_without_gender, $sample;
    }
}

if (@samples_without_gender) {
    print "Warning: The following samples have no gender information:\n";
    foreach my $sample (@samples_without_gender) {
        print "  $sample\n";
    }
}

my %sample_sum;
my %sample_count;
my @chr01_windows;  

seek($depth_fh, 0, 0);
<$depth_fh>; 

# step1
my $autosomal_windows = 0;
my $sex_chrom_windows = 0;

while (<$depth_fh>) {
    chomp;
    my @data = split /\t/;
    my $chrom = $data[0];
    my @depths = @data[3..$#data];
    
    if (@depths != @samples) {
        warn "Warning: Data line has " . scalar(@depths) . " values but expected " . scalar(@samples) . " at line: $_\n";
        next;
    }
    
    if ($chrom ne 'Chr01') {
        $autosomal_windows++;
        for my $i (0..$#samples) {
            my $depth = $depths[$i];
            if (defined $depth && $depth ne '' && $depth =~ /^[\d\.]+$/) {
                $sample_sum{$samples[$i]} += $depth;
                $sample_count{$samples[$i]}++;
            } else {
                # print "Warning: Non-numeric depth for sample $samples[$i] at $chrom:$data[1]-$data[2]: $depth\n";
            }
        }
    } else {
        $sex_chrom_windows++;
        push @chr01_windows, {
            chrom => $chrom,
            start => $data[1],
            end => $data[2],
            depths => \@depths
        };
    }
}

print "\nWindow statistics:\n";
print "  Autosomal windows: $autosomal_windows\n";
print "  Sex chromosome (Chr01) windows: $sex_chrom_windows\n";

my %sample_avg_depth;
foreach my $sample (@samples) {
    if ($sample_count{$sample} && $sample_count{$sample} > 0) {
        $sample_avg_depth{$sample} = $sample_sum{$sample} / $sample_count{$sample};
        print "  Sample $sample: avg depth = " . sprintf("%.2f", $sample_avg_depth{$sample}) . " (based on $sample_count{$sample} windows)\n";
    } else {
        warn "Warning: No valid autosomal data found for sample $sample\n";
        $sample_avg_depth{$sample} = undef;  
    }
}

close $depth_fh;

my $corrected_file = "${output_prefix}_corrected_chr01_depth.txt";
open my $out_fh, '>', $corrected_file or die "Cannot open $corrected_file: $!";

print $out_fh join("\t", @fields[0..2], @samples), "\n";

#step2
print "\nCalculating corrected values for sex chromosome...\n";

my $processed_windows = 0;
foreach my $window (@chr01_windows) {
    $processed_windows++;
    my $chrom = $window->{chrom};
    my $start = $window->{start};
    my $end = $window->{end};
    my @depths = @{$window->{depths}};
    
    my @corrected;
    
    for my $i (0..$#samples) {
        my $sample = $samples[$i];
        my $depth = $depths[$i];
        my $avg_depth = $sample_avg_depth{$sample};
        
        if (defined $depth && $depth ne '' && $depth =~ /^[\d\.]+$/) {
            if (defined $avg_depth && $avg_depth > 0) {
                my $corrected_value = $depth / $avg_depth;
                $corrected_value = sprintf("%.6f", $corrected_value);
                push @corrected, $corrected_value;
            } else {
                push @corrected, 'NA';
            }
        } else {
            push @corrected, 'NA';
        }
    }
    
    print $out_fh join("\t", $chrom, $start, $end, @corrected), "\n";
    
    if ($processed_windows % 1000 == 0) {
        print "  Processed $processed_windows windows...\n";
    }
}

close $out_fh;
print "\nCorrected sex chromosome depth matrix saved to: $corrected_file\n";
print "Total windows processed: $processed_windows\n";

# step3
print "\nCalculating gender-specific averages and ratios...\n";

my %gender_sum;
my %gender_count;

my $gender_processed_windows = 0;
foreach my $window (@chr01_windows) {
    $gender_processed_windows++;
    my $chrom = $window->{chrom};
    my $start = $window->{start};
    my $end = $window->{end};
    my @depths = @{$window->{depths}};
    my $window_id = "$chrom:$start-$end";
    
    for my $i (0..$#samples) {
        my $sample = $samples[$i];
        my $sex = $gender{$sample};
        my $depth = $depths[$i];
        
        if ($sex && ($sex eq 'Female' || $sex eq 'Male')) {
            if (defined $depth && $depth ne '' && $depth =~ /^[\d\.]+$/) {
                my $avg_depth = $sample_avg_depth{$sample};
                if (defined $avg_depth && $avg_depth > 0) {
                    my $corrected_value = $depth / $avg_depth;
                    $gender_sum{$sex}{$window_id} += $corrected_value;
                    $gender_count{$sex}{$window_id}++;
                }
            }
        }
    }
    
    if ($gender_processed_windows % 1000 == 0) {
        print "  Processed $gender_processed_windows windows for gender stats...\n";
    }
}

my $gender_stats_file = "${output_prefix}_gender_stats.txt";
open my $stats_fh, '>', $gender_stats_file or die "Cannot open $gender_stats_file: $!";

print $stats_fh "Chrom\tStart\tEnd\tFemale_Avg\tMale_Avg\tFemale_Male_Ratio\n";

my $stats_windows_written = 0;
foreach my $window (@chr01_windows) {
    my $chrom = $window->{chrom};
    my $start = $window->{start};
    my $end = $window->{end};
    my $window_id = "$chrom:$start-$end";
    
    my $female_avg = 'NA';
    my $male_avg = 'NA';
    my $ratio = 'NA';
    
    if (exists $gender_count{Female}{$window_id} && $gender_count{Female}{$window_id} > 0) {
        $female_avg = $gender_sum{Female}{$window_id} / $gender_count{Female}{$window_id};
        $female_avg = sprintf("%.6f", $female_avg);
    }
    
    if (exists $gender_count{Male}{$window_id} && $gender_count{Male}{$window_id} > 0) {
        $male_avg = $gender_sum{Male}{$window_id} / $gender_count{Male}{$window_id};
        $male_avg = sprintf("%.6f", $male_avg);
    }
    
    if ($female_avg ne 'NA' && $male_avg ne 'NA' && $male_avg > 0) {
        $ratio = $female_avg / $male_avg;
        $ratio = sprintf("%.6f", $ratio);
    }
    
    print $stats_fh join("\t", $chrom, $start, $end, $female_avg, $male_avg, $ratio), "\n";
    $stats_windows_written++;
}

close $stats_fh;
print "Gender statistics saved to: $gender_stats_file\n";
print "Total windows in gender stats: $stats_windows_written\n";

print "\n=== Final Processing Summary ===\n";
print "Total samples in depth file: " . scalar(@samples) . "\n";
print "Sex chromosome (Chr01) windows processed: " . scalar(@chr01_windows) . "\n";

my (%gender_dist, %gender_avg_depth);
foreach my $sample (@samples) {
    if ($gender{$sample}) {
        $gender_dist{$gender{$sample}}++;
        if (defined $sample_avg_depth{$sample}) {
            $gender_avg_depth{$gender{$sample}} += $sample_avg_depth{$sample};
        }
    }
}

print "\nGender distribution:\n";
foreach my $sex (sort keys %gender_dist) {
    my $avg_depth = $gender_avg_depth{$sex} ? $gender_avg_depth{$sex} / $gender_dist{$sex} : 0;
    printf "  %-10s: %3d samples, avg autosomal depth: %.2f\n", 
           $sex, $gender_dist{$sex}, $avg_depth;
}

print "\n=== Quality Check ===\n";
print "Samples with valid autosomal average depth: " . 
      scalar(grep { defined $sample_avg_depth{$_} } @samples) . "/" . scalar(@samples) . "\n";

my $samples_with_gender = scalar(grep { $gender{$_} } @samples);
print "Samples with gender information: $samples_with_gender/" . scalar(@samples) . "\n";

print "\nProcessing completed successfully!\n";
