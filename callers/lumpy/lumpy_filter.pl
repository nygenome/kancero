#!/nfs/sw/perl/perl-5.22.0/bin/perl

# Version 1.0
# USAGE: perl lumpy_filter.pl -in IN -out OUT -tumor TUMOR -normal NORMAL
# DESCRIPTION: Filters calls with fewer than 2 paired-end supporting reads. Each
# passing call must also have no paired-end or split-read support in the normal.
use Getopt::Long;
use FileHandle;
use strict;
use warnings;
use Vcf;
use List::MoreUtils qw(firstidx);



my $opt = {
    'in' => undef,
    'out' => undef,
    'tumor' => undef,
    'normal' => undef
};

my $result = GetOptions($opt,
    'out=s',
    'in=s',
    'tumor=s',
    'normal=s'
);



# TUMOR--NORMAL FILTERING
# PE and SR info for tumor will be in COL #10
# PE and SR info for normal will be in COL #11


my $in_vcf = Vcf->new(file=>$opt->{'in'});
my $fh_out = new FileHandle;
$fh_out->open(">$opt->{'out'}") or die "Cannot open $opt->{'out'} for writing\n";

my $tumor = $opt->{'tumor'};
my $normal = $opt->{'normal'};

my $tumor_index;
my $normal_index;
my $format_index;
my @format_arr;
my $PE_index;
my $SR_index;
my @temp;
while (my $x=$in_vcf->next_line) {
    chomp $x;
    if ($x =~ /^#/) {
	print $fh_out "$x\n";
	if ($x =~ /^#CHROM/) {
	    @temp = split(/\t/, $x);
	    $tumor_index = firstidx {$_ eq $tumor} @temp;
	    $normal_index = firstidx {$_ eq $normal} @temp;
	    $format_index = firstidx {$_ eq "FORMAT"} @temp;
	}
	else {
	    next;
	}
    }
    else {
	@temp = split(/\t/, $x);
	@format_arr = split(/:/,$temp[$format_index]);
	$PE_index = firstidx {$_ eq "PE"} @format_arr;
	$SR_index = firstidx {$_ eq "SR"} @format_arr;
	#print "$format_index $PE_index $SR_index \n";
	my @tumor_info = split(/:/, $temp[$tumor_index]);
	my @normal_info = split(/:/, $temp[$normal_index]);
	my $tumor_PE = $tumor_info[$PE_index];
	my $normal_PE = $normal_info[$PE_index];
	my $tumor_SR = $tumor_info[$SR_index];
	my $normal_SR = $normal_info[$SR_index];
	#print "$tumor_PE $normal_PE $tumor_SR $normal_SR \n";
	if ($tumor_PE >= 2 && $tumor_SR >=1 && $normal_PE == 0 && $normal_SR == 0) {
	    print $fh_out "$x\n";
	}
	else {
	    next;
	}
    }
}

$in_vcf->close();
$fh_out->close();
