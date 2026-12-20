#!/usr/bin/perl

system("ls *.paf > paf_list");

open IN, "<paf_list";

my $len_t=$ARGV[0] or die "Usage: perl $0 mini_align_length nimi_align_quality\n\n";
my $qua_t=$ARGV[1] or die "Usage: perl $0 mini_align_length nimi_align_quality\n\n";

while(<IN>){
	chomp;
	if(/^(.*).paf/){
		my $na=$1;
		open IN1, "<$_";
		open OUT, ">$na.filt.len$len_t\_qua$qua_t.paf";
		while(<IN1>){
			chomp;
			my @a=split/\s+/,$_;
			if($a[10]>=$len_t && $a[11] >= $qua_t){
				print OUT "$_\n";
			}else{
				next;
			}
		}
		close IN1;
		close OUT;
		system("sort -k6,6 -k8n,8 $na.filt.len$len_t\_qua$qua_t.paf > $na.filt.len$len_t\_qua$qua_t.sorted.paf");
		 system("rm $na.filt.len$len_t\_qua$qua_t.paf");
	}
}
close IN;

