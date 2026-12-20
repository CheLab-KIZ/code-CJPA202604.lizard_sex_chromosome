#!/usr/bin/perl
use strict;
use warnings;

# 检查命令行参数
if (@ARGV != 3) {
    die "Usage: $0 <depth_file> <gender_file> <output_prefix>\n";
}

my ($depth_file, $gender_file, $output_prefix) = @ARGV;

# 读取性别文件
my %gender;
open my $gender_fh, '<', $gender_file or die "Cannot open $gender_file: $!";
while (<$gender_fh>) {
    chomp;
    my ($sample, $sex) = split /\s+/;
    $gender{$sample} = $sex if $sex;
}
close $gender_fh;

# 读取深度文件，计算每个样本的常染色体平均深度
open my $depth_fh, '<', $depth_file or die "Cannot open $depth_file: $!";
my $header = <$depth_fh>;
chomp $header;
my @fields = split /\t/, $header;

# 验证列数
if (@fields < 4) {
    die "Input file must have at least 4 columns (Chrom, Start, End, and at least one sample)\n";
}

# 提取样本名称（从第4列开始）
my @samples = @fields[3..$#fields];

print "Found " . scalar(@samples) . " samples in depth file\n";
print "Found " . scalar(keys %gender) . " samples in gender file\n";

# 检查哪些样本没有性别信息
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

# 初始化统计变量
my %sample_sum;
my %sample_count;
my @sex_chrom_windows;  # 存储性染色体的窗口信息

# 重新打开文件进行第一遍读取
seek($depth_fh, 0, 0);
<$depth_fh>;  # 跳过标题行

# 第一遍读取：计算每个样本的常染色体平均深度
my $autosomal_windows = 0;
my $sex_chrom_windows_count = 0;

while (<$depth_fh>) {
    chomp;
    my @data = split /\t/;
    my $chrom = $data[0];
    my @depths = @data[3..$#data];
    
    # 确保数据长度与样本数匹配
    if (@depths != @samples) {
        warn "Warning: Data line has " . scalar(@depths) . " values but expected " . scalar(@samples) . " at line: $_\n";
        next;
    }
    
    # 如果是性染色体（ChrZ或ChrW）
    if ($chrom eq 'ChrZ' || $chrom eq 'ChrW') {
        $sex_chrom_windows_count++;
        # 保存性染色体窗口信息
        push @sex_chrom_windows, {
            chrom => $chrom,
            start => $data[1],
            end => $data[2],
            depths => \@depths
        };
    } else {
        # 常染色体
        $autosomal_windows++;
        for my $i (0..$#samples) {
            my $depth = $depths[$i];
            # 检查是否为有效数字
            if (defined $depth && $depth ne '' && $depth =~ /^[\d\.]+$/) {
                $sample_sum{$samples[$i]} += $depth;
                $sample_count{$samples[$i]}++;
            }
        }
    }
}

print "\nWindow statistics:\n";
print "  Autosomal windows: $autosomal_windows\n";
print "  Sex chromosome (ChrZ/ChrW) windows: $sex_chrom_windows_count\n";

# 计算每个样本的常染色体平均深度
my %sample_avg_depth;
foreach my $sample (@samples) {
    if ($sample_count{$sample} && $sample_count{$sample} > 0) {
        $sample_avg_depth{$sample} = $sample_sum{$sample} / $sample_count{$sample};
        print "  Sample $sample: avg depth = " . sprintf("%.2f", $sample_avg_depth{$sample}) . " (based on $sample_count{$sample} windows)\n";
    } else {
        warn "Warning: No valid autosomal data found for sample $sample\n";
        $sample_avg_depth{$sample} = undef;  # 设置为未定义
    }
}

close $depth_fh;

# 准备输出文件：校正后的性染色体深度矩阵
my $corrected_file = "${output_prefix}_corrected_sex_chrom_depth.txt";
open my $out_fh, '>', $corrected_file or die "Cannot open $corrected_file: $!";

# 写入标题行
print $out_fh join("\t", @fields[0..2], @samples), "\n";

# 处理性染色体窗口，计算校正值
print "\nCalculating corrected values for sex chromosomes (ChrZ/ChrW)...\n";

my $processed_windows = 0;
foreach my $window (@sex_chrom_windows) {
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
    
    # 显示进度
    if ($processed_windows % 1000 == 0) {
        print "  Processed $processed_windows windows...\n";
    }
}

close $out_fh;
print "\nCorrected sex chromosome depth matrix saved to: $corrected_file\n";
print "Total windows processed: $processed_windows\n";

# 第三步：计算性别特异的平均校正深度和比值
print "\nCalculating gender-specific averages and ratios...\n";

# 初始化性别统计
my %gender_sum;
my %gender_count;

# 处理性染色体窗口，计算性别特异的平均值
my $gender_processed_windows = 0;
foreach my $window (@sex_chrom_windows) {
    $gender_processed_windows++;
    my $chrom = $window->{chrom};
    my $start = $window->{start};
    my $end = $window->{end};
    my @depths = @{$window->{depths}};
    my $window_id = "$chrom:$start-$end";
    
    # 计算每个样本在这个窗口的校正值并累加到对应的性别组
    for my $i (0..$#samples) {
        my $sample = $samples[$i];
        my $sex = $gender{$sample};
        my $depth = $depths[$i];
        
        # 只处理有性别信息且性别为Female或Male的样本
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
    
    # 显示进度
    if ($gender_processed_windows % 1000 == 0) {
        print "  Processed $gender_processed_windows windows for gender stats...\n";
    }
}

# 输出性别特异的统计结果
my $gender_stats_file = "${output_prefix}_gender_stats.txt";
open my $stats_fh, '>', $gender_stats_file or die "Cannot open $gender_stats_file: $!";

# 写入标题行
print $stats_fh "Chrom\tStart\tEnd\tFemale_Avg\tMale_Avg\tFemale_Male_Ratio\n";

# 计算并输出每个窗口的性别平均和比值
my $stats_windows_written = 0;
foreach my $window (@sex_chrom_windows) {
    my $chrom = $window->{chrom};
    my $start = $window->{start};
    my $end = $window->{end};
    my $window_id = "$chrom:$start-$end";
    
    my $female_avg = 'NA';
    my $male_avg = 'NA';
    my $ratio = 'NA';
    
    # 计算女性平均值
    if (exists $gender_count{Female}{$window_id} && $gender_count{Female}{$window_id} > 0) {
        $female_avg = $gender_sum{Female}{$window_id} / $gender_count{Female}{$window_id};
        $female_avg = sprintf("%.6f", $female_avg);
    }
    
    # 计算男性平均值
    if (exists $gender_count{Male}{$window_id} && $gender_count{Male}{$window_id} > 0) {
        $male_avg = $gender_sum{Male}{$window_id} / $gender_count{Male}{$window_id};
        $male_avg = sprintf("%.6f", $male_avg);
    }
    
    # 计算比值（female/male）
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

# 输出统计摘要
print "\n=== Final Processing Summary ===\n";
print "Total samples in depth file: " . scalar(@samples) . "\n";
print "Sex chromosome (ChrZ/ChrW) windows processed: " . scalar(@sex_chrom_windows) . "\n";

# 统计性别分布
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

# 检查结果质量
print "\n=== Quality Check ===\n";
print "Samples with valid autosomal average depth: " . 
      scalar(grep { defined $sample_avg_depth{$_} } @samples) . "/" . scalar(@samples) . "\n";

my $samples_with_gender = scalar(grep { $gender{$_} } @samples);
print "Samples with gender information: $samples_with_gender/" . scalar(@samples) . "\n";

print "\nProcessing completed successfully!\n";

# 如果有问题，提供调试建议
if (@samples_without_gender) {
    print "\nNote: To fix gender information issues:\n";
    print "1. Check that sample names in gender file match exactly those in depth file\n";
    print "2. Check for extra spaces or tabs in the gender file\n";
    print "3. Ensure gender is exactly 'Female' or 'Male' (case-sensitive)\n";
}