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

#mainly for inter-chrom translocations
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

# Do some simple parsing. Most thorough but slowest way how to get the data.
# 1       8411313 MantaDUP:TANDEM:470:0:1:0:0:0   A       <DUP:TANDEM>    .       PASS    END=8419870;SVTYPE=DUP;SVLEN=8557;SOMATIC;SOMATICSCORE=55       PR:SR    12,0:20,0       5,5:14,8
#    1       10856998        MantaINV:563:0:1:1:0:0  C       <INV>   .       PASS    END=10864731;SVTYPE=INV;SVLEN=7733;CIPOS=0,5;CIEND=-5,0;HOMLEN=5;HOMSEQ=CCCCC;INV5;EVENT=MantaINV:563:0:1:0:0:0;SOMATIC;SOMATICSCORE=79;JUNCTION_SOMATICSCORE=30        PR:SR   7,0:15,0        2,6:10,8
#    8       28408035        MantaBND:827:1:11:0:0:0:0       G       G[6:160521690[  .       MinSomaticScore SVTYPE=BND;MATEID=MantaBND:827:1:11:0:0:0:1;IMPRECISE;CIPOS=-93,93;SOMATIC;SOMATICSCORE=10;BND_DEPTH=18;MATE_BND_DEPTH=28       PR      8,0     11,4 

# weird format for some small deletions:
# chr14    104093749    MantaDEL:1:104731:104731:2:0:0    GGGAGTGTGGGTGGGGCTTGGAGTGTGGGCGGGGCTGTGGAGTGTGGGTGGGGCTGT    G    .    PASS    SVTYPE=DEL;SVLEN=-56;CIGAR=1M56D;CIPOS=0,4;HOMLEN=4;HOMSEQ=GGAG;SOMATIC;SOMATICSCORE=44    PR:SR    16,0:51,0    0,0:0,51

#    t[p[  =  “+”
#    ]p]t  =  “-"
#    t]p]  =  “+”
#    [p[t  =  “-“

while (my $x=$vcf->next_line)
{
    chomp $x;
    my @items = split(/\t/,$x);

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
    # only run through if chrom 1-22 or X and variant has PASS for manta filters
    # unnecessary with vcf final PASS filter
    # next if ($items[6] ne "PASS");
    next unless (($chr1 =~/^\d+?$/ and $chr1 >= 1 and $chr1<= 22) or ($chr1 eq "X"));
	
    my $sv_type = $vcf->get_info_field($items[7], 'SVTYPE');

    # get all the evidence info
    my @normal_ev;
    my @tumor_ev;
    my @tumor_pr;
    my @tumor_sr;
    my $tumor_pr_ref = 0;
    my $tumor_pr_alt = 0;
    my $tumor_sr_ref = 0;
    my $tumor_sr_alt = 0;
    my @pr_sr = split(/:/, $items[8]);
    if (scalar @pr_sr == 1) {
	@normal_ev = split(/,/, $items[9]);
	@tumor_ev = split(/,/, $items[10]);
	if ($pr_sr[0] eq "PR") {
	    $tumor_pr_ref = $tumor_ev[0];
	    $tumor_pr_alt = $tumor_ev[1];
	}
	elsif ($pr_sr[0] eq "SR") {
	    $tumor_sr_ref = $tumor_ev[0];
	    $tumor_sr_alt = $tumor_ev[1];
	}
    }
    elsif (scalar @pr_sr == 2) {
	@normal_ev = split(/:/, $items[9]);
	@tumor_ev = split(/:/, $items[10]);
	@tumor_pr = split(/,/, $tumor_ev[0]);
	@tumor_sr = split(/,/, $tumor_ev[1]);
	$tumor_pr_ref = $tumor_pr[0];
	$tumor_pr_alt = $tumor_pr[1];
	$tumor_sr_ref = $tumor_sr[0];
	$tumor_sr_alt = $tumor_sr[1];
    }
	

    if ($sv_type eq "DEL" || $sv_type eq "DUP" || $sv_type eq "INV")
    {
	my $start1 = $items[1] - 1;
	my $end1 = $items[1];
	my $chr2 = $chr1;
	my $start2;
	my $start2_temp = $vcf->get_info_field($items[7], 'END');
	my $end2 = $vcf->get_info_field($items[7], 'END');
	# check for small DEL format:
	if (! defined $start2_temp) {
	    print "small del format\n";
	    $start2_temp = $vcf->get_info_field($items[7], 'SVLEN');
	    print "$start2_temp\n";
	    $start2 = $start1 + abs(0 + $start2_temp);
	    print "$start2\n";
	    $end2 = $start2 + 1;		    
	}
	else {
	    $start2 = $start2_temp - 1;
	}
	my $somatic_score = $vcf->get_info_field($items[7], 'SOMATICSCORE');

	my $strand1;
	my $strand2;
	if ($sv_type eq "INV")
	{
	    if ($vcf->get_info_field($items[7], 'INV5')) # verified these labels are correct
	    {
		$strand1 = "-";
		$strand2 = "-";
	    }
	    elsif ($vcf->get_info_field($items[7], 'INV3'))
	    {
		$strand1 = "+";
		$strand2 = "+";
	    }
	    else
	    {
		die "Error, should either be INV3 or INV5\n";
	    }
	}
	else
	{
	    $strand1 = $strand{$sv_type}->[0];
	    $strand2 = $strand{$sv_type}->[1];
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
	
	if ($start1 <= $start2)
	{
	    next if (($start2 - $start1) < 500);
	    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$sv_type\t$somatic_score\t$strand1\t$strand2\t[Manta_PE=$tumor_pr_alt,Manta_SR=$tumor_sr_alt]\n";
	    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$sv_type\t$somatic_score\t$strand1\t$strand2\t[Manta_PE=$tumor_pr_alt,Manta_SR=$tumor_sr_alt,Manta_Somatic_Score=$somatic_score]\n";
	}
	else
	{
	    next if (($start1 - $start2) < 500);
	    print "Flipping format. Start1 < Start2.";
	    print $fh_out_main "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$sv_type\t$somatic_score\t$strand2\t$strand1\t[Manta_PE=$tumor_pr_alt,Manta_SR=$tumor_sr_alt]\n";
	    print $fh_out_supp "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$sv_type\t$somatic_score\t$strand2\t$strand1\t[Manta_PE=$tumor_pr_alt,Manta_SR=$tumor_sr_alt,Manta_Somatic_Score=$somatic_score]\n";
	}
    }
    elsif ($sv_type eq "BND")
    {
	if ($chr1 eq "X" or $chr1 eq "Y")
	{
	    $chr1 = $chr2num{$chr1};
	}
	my $start1 = $items[1] - 1;
	my $end1 = $items[1];
	my $somatic_score = $vcf->get_info_field($items[7], 'SOMATICSCORE');

	#getting chr2, start2, end2
	my ($chr2, $start2, $end2, $strand1, $strand2);

	my @chrstartend2;
	if ($items[4] =~ /\[/)
	{
	    @chrstartend2 = split(/\[/, $items[4]);
	}
	else
	{
	    @chrstartend2 = split(/\]/, $items[4]);
	}
	my @chr_pos = split(/:/, $chrstartend2[1]);
	my $chr2_temp = $chr_pos[0];
	if ($chr2_temp =~ /^chr/ ) {
	    $chr2 = substr $chr_pos[0], 3;
	}
	else {
	    $chr2 = $chr_pos[0];
	}
	#only go to next step if the chromosome partner is 1-22 or X
	next unless (($chr2 =~ /^\d+?$/ and $chr2 >= 1 and $chr2 <= 22) or ($chr2 eq "X"));
	$start2 = $chr_pos[1] - 1;
	$end2 = $chr_pos[1];

	if ($chr2 eq "X" or $chr2 eq "Y")
	{
	    $chr2 = $chr2num{$chr2};
	}

	next if ($chr1 > $chr2);

	if ($items[4] =~ /^\[/ or $items[4] =~ /^\]/)
	{
	    $strand1 = "-";
	    if($items[4] =~ /^\[/)
	    {
		$strand2 = "-";
	    }
	    else
	    {
		$strand2 = "+";
	    }
	}
	elsif ($items[4] =~ /\[$/ or $items[4] =~ /\]$/)
	{
	    $strand1 = "+";
	    if ($items[4] =~ /\[$/)
	    {
		$strand2 = "-";
	    }
	    else
	    {
		$strand2 = "+";
	    }
	}

	if ($chr1 eq 23 or $chr1 eq 24)
	{
	    $chr1 = $num2chr{$chr1};
	}
	if ($chr2 eq 23 or $chr2 eq 24)
	{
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
	
	$sv_type = "TRA";
	print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$sv_type\t$somatic_score\t$strand1\t$strand2\t[Manta_PE=$tumor_pr_alt,Manta_SR=$tumor_sr_alt]\n"; 
	print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$sv_type\t$somatic_score\t$strand1\t$strand2\t[Manta_PE=$tumor_pr_alt,Manta_SR=$tumor_sr_alt,Manta_Somatic_Score=$somatic_score]\n";
    }
}

$vcf->close();
$fh_out_main->close();
$fh_out_supp->close();

=head1 NAME

manta_tobedpe.pl - read vcf and convert to bedpe file

=head1 SYNOPSIS

B<manta_tobedpe.pl> B<-vcf> B<-output_bedpe>
