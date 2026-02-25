#!/usr/bin/perl

use strict;
use warnings;
use FileHandle;
use Getopt::Long;
use Pod::Usage;
use File::Basename;
use Vcf;

if (@ARGV == 0) {pod2usage(-verbose => 0);}
my $opt = {
    'vcf' => undef,
    'output_bedpe' => undef
};

my $result = GetOptions($opt,
'vcf=s',
'output_bedpe=s') || pod2usage(-verbose => 0);


my $vcf = Vcf->new(file=>$opt->{'vcf'});
$vcf->parse_header();


my ($filename, $path, $suff) = fileparse("$opt->{'output_bedpe'}", ".bedpe");
my $output_bedpe_main = $path . $filename . ".main.bedpe";
my $output_bedpe_supp = $path . $filename . ".supplemental.bedpe";
my $fh_out_main = new FileHandle;
my $fh_out_supp = new FileHandle;
$fh_out_main->open(">$output_bedpe_main") || die "Cannot open file $output_bedpe_main for reading\n";
$fh_out_supp->open(">$output_bedpe_supp") || die "Cannot open file $output_bedpe_supp for reading\n";


print $fh_out_main "\#chr1\tstart1\tend1\tchr2\tstart2\tend2\ttype\tscore\tstrand1\tstrand2\tinfo\n";
print $fh_out_supp "\#chr1\tstart1\tend1\tchr2\tstart2\tend2\ttype\tscore\tstrand1\tstrand2\tinfo\n";


my %chr2num = (
    "X" => 23,
    "Y" => 24
);

my %num2chr = (
    23 => "X",
    24 => "Y"
);

my %strand;
$strand{"DEL"}->[0] = "+";
$strand{"DEL"}->[1] = "-";
$strand{"DUP"}->[0] = "-";
$strand{"DUP"}->[1] = "+";

#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT
#1       10760351        10464:1 T       [13:25665381[T  49      PASS    DISC_MAPQ=60;EVDNC=ASDIS;HOMSEQ=AGAA;MAPQ=60;MATEID=10464:2;MATENM=0;NM=0;NUMPARTS=2;SCTG=c_1_10755501_10780501_81C;SPAN=-1;SVTYPE=BND  GT:AD:DP:GQ:PL:SR:DR:LR:LO      0/0:0:0:99:0,0,0:0:0:0:0        1/1:15:0:4.5:49.5,4.5,0:12:7:-49.51:49.51

# if chr1 == chr2:
# t[p[ = "+-" del
# ]p]t = "-+" dup
# t]p] = "++" inversion
# [p[t = "--" inversion

# else: TRA


while (my $x=$vcf->next_line) {
    chomp $x;
    my @items = split(/\t/,$x);

    # only run if PASS and chr 1-22 or X
    # next if ($items[6] ne "PASS");
    # will do chr filter later

    my $chr1;
    my $chr1_final;
    my $chr2_final;
    my $chr1_temp = $items[0];
    if ($chr1_temp =~ /^chr/ ) {
	$chr1 = substr $items[0], 3;
    }
    else {
	$chr1 = $items[0];
    }
    
    if ($chr1 eq "X" or $chr1 eq "Y") {
	$chr1 = $chr2num{$chr1};
    }
    my $start1 = $items[1] - 1;
    my $end1 = $items[1];

    my ($chr2, $start2, $end2, $strand1, $strand2);

    my @chrstartend2;
    if ($items[4] =~ /\[/) {
	@chrstartend2 = split(/\[/,$items[4]);
    }
    else {
	@chrstartend2 = split(/\]/,$items[4]);
    }
    my @chr_pos = split(/:/,$chrstartend2[1]);

    # get chr2
    my $chr2_temp = $chr_pos[0];
    if ($chr2_temp =~ /^chr/ ) {
	$chr2 = substr $chr_pos[0], 3;
    }
    else {
	$chr2 = $chr_pos[0];
    }
    
    if ($chr2 eq "X" or $chr2 eq "Y") {
	$chr2 = $chr2num{$chr2};
    }
    next unless (($chr1 =~ /^\d+?$/ and $chr1 >=1 and $chr1 <= 24) and ($chr2 =~ /^\d+?$/ and $chr2 >=1 and $chr2 <= 24));
    $start2 = $chr_pos[1] - 1;
    $end2 = $chr_pos[1];

    if ($items[4] =~ /^\[/ or $items[4] =~ /^\]/) {
	$strand1 = "-";
	if ($items[4] =~ /^\[/) {
	    $strand2 = "-";
	}
	else {
	    $strand2 = "+";
	}
    }
    elsif ($items[4] =~ /\[$/ or $items[4] =~ /\]$/) {
	$strand1 = "+";
	if ($items[4] =~ /\[$/) {
	    $strand2 = "-";
	}
	else {
	    $strand2 = "+";
	}
    }

    # items[10] is tumor evidence; items[9] is normal evidence 
    my @evidence = split(/:/,$items[10]);
    my $SR = $evidence[5];
    my $DR = $evidence[6];
    my $score = $SR + $DR;
    my $LO = $evidence[8]; #log odds that variant is real vs artifact
    my $GT = $evidence[0]; #genotype
    my $AD = $evidence[1]; #alt allele depth -- number of reads supporting variant
    my $DP = $evidence[2]; #depth of coverage at site
    
    
    # TRA
    if ($chr1 != $chr2) {

	next if ($chr1 > $chr2);
	
	if ($chr1 eq 23 or $chr1 eq 24) {
	    $chr1 = $num2chr{$chr1};
	}
	if ($chr2 eq 23 or $chr2 eq 24) {
	    $chr2 = $num2chr{$chr2};
	}

        # add back chr prefix if GRCh38:
	if ($chr1_temp =~ /^chr/ ) {
	    $chr1_final = "chr" . $chr1;
	    $chr2_final = "chr" . $chr2;
	}
	else {
	    $chr1_final = $chr1;
	    $chr2_final = $chr2;
	}
	
	print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tTRA\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR]\n";
	print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tTRA\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR,Svaba_AD=$AD,Svaba_DP=$DP,Svaba_LO=$LO,Svaba_GT=$GT]\n";
    }
    # DEL, DUP, INV
    else {

	next if ($start1 > $start2);
	next if (($start2 - $start1) < 500);
	
	if ($chr1 eq 23 or $chr1 eq 24) {
	    $chr1 = $num2chr{$chr1};
	}
	if ($chr2 eq 23 or $chr2 eq 24) {
	    $chr2 = $num2chr{$chr2};
	}

	# add back chr prefix if GRCh38:
	if ($chr1_temp =~ /^chr/ ) {
	    $chr1_final = "chr" . $chr1;
	    $chr2_final = "chr" . $chr2;
	}
	else {
	    $chr1_final = $chr1;
	    $chr2_final = $chr2;
	}
	
	if ($strand1 eq $strand2) {
	    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tINV\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR]\n";
	    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tINV\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR,Svaba_AD=$AD,Svaba_DP=$DP,Svaba_LO=$LO,Svaba_GT=$GT]\n";
	}
	elsif ($strand1 eq "+" and $strand2 eq "-") {
	    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tDEL\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR]\n";
	    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tDEL\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR,Svaba_AD=$AD,Svaba_DP=$DP,Svaba_LO=$LO,Svaba_GT=$GT]\n";
	}
	elsif ($strand1 eq "-" and $strand2 eq "+") {
	    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tDUP\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR]\n";
	    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\tDUP\t$score\t$strand1\t$strand2\t[Svaba_SR=$SR,Svaba_PE=$DR,Svaba_AD=$AD,Svaba_DP=$DP,Svaba_LO=$LO,Svaba_GT=$GT]\n";
	}
    } 
}

$vcf->close();
$fh_out_main->close();
$fh_out_supp->close();


=head1 NAME

svaba_tobedpe.pl

=head1 SYNOPSIS
B<svaba_tobedpe.pl> B<-vcf> B<-output_bedpe>


