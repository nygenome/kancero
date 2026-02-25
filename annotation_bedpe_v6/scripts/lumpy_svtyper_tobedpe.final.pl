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

##CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  10      11      20      21
#1       755410  1       N       <DUP>   .       .       SVTYPE=DUP;STRANDS=-+:30;SVLEN=1140;END=756550;CIPOS=-142,9;CIEND=-10,240;CIPOS95=-19,3;CIEND95=-4,13;IMPRECISE;SU=30;PE=30;SR=0        GT:SU:PE:SR     ./.:0:0:0       ./.:18:18:0     ./.:0:0:0       ./.:12:12:0

#Tumor (PE: 11, SR: 10), Normal (PE: 21, SR: 20)

# ADDING SVTYPE FORMAT
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  Tumor_SR        Tumor_PE        Normal_SR       Normal_PE       CA-0134T-D-W    CA-0134N-D-W
#1       755410  1       N       <DUP>   950.43  .       SVTYPE=DUP;SVLEN=1140;END=756550;STRANDS=-+:30;IMPRECISE;CIPOS=-142,9;CIEND=-10,240;CIPOS95=-19,3;CIEND95=-4,13;SU=30;PE=30;SR=0        GT:SU:PE:SR:GQ:SQ:GL:DP:RO:AO:QR:QA:RS:AS:RP:AP:AB      ./.:0:0:0:.:.:.:.:.:.:.:.:.:.:.:.:.     ./.:18:18:0:.:.:.:.:.:.:.:.:.:.:.:.:.   ./.:0:0:0:.:.:.:.:.:.:.:.:.:.:.:.:.     ./.:12:12:0:.:.:.:.:.:.:.:.:.:.:.:.:.   0/1:.:.:.:149:950.43:-98,-3,-24:385:291:94:291:94:0:0:291:94:0.24       0/1:.:.:.:136:384.05:-41,-3,-17:199:157:42:157:42:0:0:157:42:0.21

my ($filename, $path, $suff) = fileparse("$opt->{'output_bedpe'}", ".bedpe");
my $output_bedpe_main = $path . $filename . ".main.bedpe";
my $output_bedpe_supp = $path . $filename . ".supplemental.bedpe";
my $fh_out_main = new FileHandle;
my $fh_out_supp = new FileHandle;
$fh_out_main->open(">$output_bedpe_main") || die "Cannot open file $output_bedpe_main for reading\n";
$fh_out_supp->open(">$output_bedpe_supp") || die "Cannot open file $output_bedpe_supp for reading\n";

print $fh_out_main "\#chr1\tstart1\tend1\tchr2\tstart2\tend2\ttype\tscore\tstrand1\tstrand2\tinfo\n";
print $fh_out_supp "\#chr1\tstart1\tend1\tchr2\tstart2\tend2\ttype\tscore\tstrand1\tstrand2\tinfo\n";

# for translocations
my %chr2num = (
    "X" => 23,
    "Y" => 24,
);
my %num2chr = (
    23 => "X",
    24 => "Y"
);

my $vcf = Vcf->new(file=>$opt->{'vcf'});
$vcf->parse_header();

while (my $x=$vcf->next_line)
{
    chomp $x;
    my @tmp = split (/\t/, $x);

    my $chr1;
    my $chr1_final;
    my $chr2_final;
    my $chr1_temp = $tmp[0];
    if ($chr1_temp =~ /^chr/ ) {
	$chr1 = substr $tmp[0], 3;
    }
    else {
	$chr1 = $tmp[0];
    }
    
    next unless (($chr1 =~ /^\d+?$/ and $chr1 >= 1 and $chr1 <= 22) or ($chr1 eq "X"));

    my @format = split(/:/,$tmp[8]);
    my ($PEindex) = grep { $format[$_] eq 'PE' } (0 .. @format-1);
    my ($SRindex) = grep { $format[$_] eq 'SR' } (0 .. @format-1);
    my ($ROindex) = grep { $format[$_] eq 'RO' } (0 .. @format-1);
    my ($AOindex) = grep { $format[$_] eq 'AO' } (0 .. @format-1);
    my ($GTindex) = grep { $format[$_] eq 'GT' } (0 .. @format-1);
    my ($DPindex) = grep { $format[$_] eq 'DP' } (0 .. @format-1);
    
    print "$PEindex\t$SRindex\n";

    my @tumor_info = split(/:/,$tmp[10]);
    my @normal_info = split(/:/,$tmp[9]);
    #my @tum_sr = split(/:/,$tmp[9]);
    #my @tum_pr = split(/:/,$tmp[10]);
    #my @norm_sr = split(/:/,$tmp[11]);
    #my @norm_pr = split(/:/,$tmp[12]);
    #my @tum_svtype = split(/:/,$tmp[13]);
    #my @norm_svtype = split(/:/,$tmp[14]);
    
    my $pe=$tumor_info[$PEindex];
    my $sr=$tumor_info[$SRindex];
    my $tum_genotype=$tumor_info[$GTindex];
    my $norm_altdepth=$normal_info[$AOindex];
    my $norm_refdepth=$normal_info[$ROindex];
    my $tum_altdepth=$tumor_info[$AOindex];
    my $tum_refdepth=$tumor_info[$ROindex];
    my $tum_depth=$tumor_info[$DPindex];

    #GT:SU:PE:SR

    #if ($normal_info[$SRindex] > 0 || $normal_info[$PEindex] > 0 || $normal_info[$AOindex]!=0)
    #{#kick out all variants with normal evidence
	#next;
    #}
    
    #if ($tum_svtype[$GTindex] eq "0/0") {
	#next;
    #}
    #if ($norm_svtype[$ROindex] < 40 ) {
	#print "RO";
	#next;
    #}

    #if (($pe >=2 && $sr >=1))
    #{
	my $id = $tmp[2]; # use for BND inversion as they are listed twice
	my $sv_type = $vcf->get_info_field($tmp[7], 'SVTYPE');
	my $final_sv_type = $sv_type;
	my $strands = $vcf->get_info_field($tmp[7], 'STRANDS');
	my @strands_arr = split(//, $strands);
	my $strand1 = $strands_arr[0];
	my $strand2 = $strands_arr[1];
	print "$strand1\t$strand2\n";
	my $evidence_set_score = $pe + $sr; # no score reported in vcf... just adding up evidence for now
 
	if ($sv_type ne "BND")
	{
	    #getting start and end, MAX
	    my $start1 = $tmp[1];
	    my $end1 = $start1 + 1;
	    my $chr2 = $chr1;
	    my $start2 = $vcf->get_info_field($tmp[7], 'END');
	    my $end2 = $start2 + 1;

	    #remove calls < 500 bp
	    if (($start2 - $start1) < 500) {next;}

	    # add back chr prefix if GRCh38:
	    if ($chr1_temp =~ /^chr/ ) {
		$chr1_final = "chr" . $chr1;
		$chr2_final = "chr" . $chr2;
	    }
	    else {
		$chr1_final = $chr1;
		$chr2_final = $chr2;
	    }

	    # it looks like their vcf is always sorted so start 1 will always be < start2, but just in case...
            if ($start1 < $start2)
	    {
		if ($strand1 eq "+" and $strand2 eq "-") {
		    $final_sv_type = "DEL";
		}
		elsif ($strand1 eq "-" and $strand2 eq "+") {
		    $final_sv_type = "DUP";
		}
		elsif ($strand1 eq $strand2) {
		    $final_sv_type = "INV";
		}
		
		if ($final_sv_type eq "INV") {
		# print both orientations for INVs for now, with total evidence
		    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t+\t+\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
		    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t+\t+\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n";
		    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t-\t-\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
		    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t-\t-\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n";

		}
		else {
		    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t$strand1\t$strand2\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
		    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t$strand1\t$strand2\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n";
		}
	    }
	    else
	    { # just in case strand1 > strand2, flip orientations
		if ($strand2 eq "+" and $strand1 eq "-") {
		    $final_sv_type = "DEL";
		}
		elsif ($strand2 eq "-" and $strand1 eq "+") {
		    $final_sv_type = "DUP";
		}
		elsif ($strand1 eq $strand2) {
		    $final_sv_type = "INV";
		}
		if ($final_sv_type eq "INV") {
		    # print both orientations for INVs for now, with total evidence
		    print $fh_out_main "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$final_sv_type\t$evidence_set_score\t+\t+\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
		    print $fh_out_supp "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$final_sv_type\t$evidence_set_score\t+\t+\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n";
		    print $fh_out_main "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$final_sv_type\t$evidence_set_score\t-\t-\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
		    print $fh_out_supp "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$final_sv_type\t$evidence_set_score\t-\t-\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n"; 
		}
		else {
		    print $fh_out_main "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$final_sv_type\t$evidence_set_score\t$strand2\t$strand1\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
		    print $fh_out_supp "$chr2_final\t$start2\t$end2\t$chr1_final\t$start1\t$end1\t$final_sv_type\t$evidence_set_score\t$strand2\t$strand1\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n";
		}
	    }
	}
	elsif ($sv_type eq "BND")
	{
	    if ($chr1 eq "X" or $chr1 eq "Y")
	    {
	        $chr1 = $chr2num{$chr1};
	    }
	    my $start1 = $tmp[1];
	    my $end1 = $start1 + 1;
	    my ($chr2, $start2, $end2);

	    my @chrstartend2;
	    if ($tmp[4] =~ /\[/)
	    {
	        @chrstartend2 = split(/\[/, $tmp[4]);
	    }
	    else
	    {
		@chrstartend2 = split(/\]/, $tmp[4]);
	    }
	    my @chr_pos = split(/:/, $chrstartend2[1]);

	    my $chr2_temp = $chr_pos[0];
	    if ($chr2_temp =~ /^chr/ ) {
		$chr2 = substr $chr_pos[0], 3;
	    }
	    else {
		$chr2 = $chr_pos[0];
	    }

	    next unless (($chr2 =~ /^\d+?$/ and $chr2 >= 1 and $chr2 <= 22) or ($chr2 eq "X"));
	    
	    $start2 = $chr_pos[1];
	    $end2 = $chr_pos[1] + 1;

	    if ($chr2 eq "X" or $chr2 eq "Y")
	    {
		$chr2 = $chr2num{$chr2};
	    }

	    next if ($chr1 > $chr2);

	    # BND can be either inversion (with only 1 orientation support) or translocation
	    # if variant is listed as INV in lumpy it has support for both orientations (reciprocal) 
            if ($chr1 == $chr2 and $strand1 eq $strand2) {
		$final_sv_type = "INV";
		if ($id =~ /_2$/ ) {
		    next;
		}
		if ($start1 > $start2) {
		    # flip orientation if event listed with start1 > start2
		    # chr==chr2 so don't need to switch chroms
		    my $larger_start=$start1;
		    my $larger_end=$end1;
		    $start1=$start2;
		    $end1=$end2;
		    $start2=$larger_start;
		    $end2=$larger_end;
		    if ($strand1 eq "+") {
			$strand1="-";
			$strand2="-";
		    }
		    else {
			$strand1="+";
			$strand2="+";
		    }
		}
		if (($start2 - $start1) < 500) {
		    next;
		}
	    }
	    else {
		$final_sv_type = "TRA";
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
	    
	    print $fh_out_main "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t$strand1\t$strand2\t[Lumpy_PE=$pe,Lumpy_SR=$sr]\n";
	    print $fh_out_supp "$chr1_final\t$start1\t$end1\t$chr2_final\t$start2\t$end2\t$final_sv_type\t$evidence_set_score\t$strand1\t$strand2\t[Lumpy_PE=$pe,Lumpy_SR=$sr,Lumpy_RO=$tum_refdepth,Lumpy_AO=$tum_altdepth,Lumpy_DP=$tum_depth,Lumpy_GT=$tum_genotype]\n";
	}
    #}
    #else
    #{# go to the next variant if PR < 2 or SR < 1
	#next;
    #}
}


$vcf->close();
$fh_out_main->close();
$fh_out_supp->close();

=head1 NAME

lumpy_tobedpe.pl

=head1 SYNOPSIS

B<lumpy_tobed.pl> B<-sv> B<-output_bedpe>
