#!/usr/bin/perl
use strict;
use warnings;
use FileHandle;
use Getopt::Long;
use Pod::Usage;
use File::Basename;
#
if (@ARGV == 0) {pod2usage(-verbose => 0);}
my $opt = {
'sv' => undef,
'output_bed' => undef,
'build' => undef
};

my $result = GetOptions($opt,
'sv=s',
'output_bed=s',
'build=s') || pod2usage(-verbose => 0);

#"chrom"	"seg"	"num.mark"	"nhet"	"cnlr.median"	"mafR"	"segclust"	"cnlr.median.clust"	"mafR.clust"	"start"	"end"	"cf.em"	"tcn.em"	"lcn.em"	"clonal.cluster"
#1	1	109856	17021	0.0916773069057565	-0.00283792959583325	35	0.0770565160918386	-0.00300894366124776	10583	47127069	1	2	1	1
#1	2	39513	5052	0.0758478851224599	-0.00729801964065637	35	0.0770565160918386	-0.00300894366124776	47127448	63502668	1	2	1	1
#1	3	5404	971	0.091036803256964	-0.00704204410218805	35	0.0770565160918386	-0.00300894366124776	63503085	65765551	1	2	1	1

my %chr_list;
for (my $i = 1; $i <= 23; $i++)
{
	$chr_list{$i} = 1; 
}

my $fh_out = new FileHandle;
$fh_out->open(">$opt->{'output_bed'}") || die "Cannot open file $opt->{'output_bed'} for writing\n";

print $fh_out "\#chr\tstart\tend\ttype\tlog2\n";

my $fh = new FileHandle;
$fh->open($opt->{'sv'}) || die "Cannot open file $opt->{'sv'} for reading\n";

my $genome_build = $opt->{'build'};

while (<$fh>){
	next if ($_ =~ /^\#/);
	next if ($_ =~ /^\"chrom/);
	chomp;
	my @tmp = split (/\t/, $_);
	my $chr = $tmp[0];
	if ($tmp[0] eq "X") {$chr = "23";}
	next if (not defined($chr_list{$chr}));

	if ($genome_build eq "GRCh38") {
	    $chr = "chr$tmp[0]";
	    if ($tmp[0] eq "23") {$chr = "chrX";}
	}
	else {
	    if ($tmp[0] eq "23") {$chr = "X";}
	}
	
	if ($tmp[4] < -0.235) #based on 15% VAF, 30% purity, log2(8.5/10)
	{
		print $fh_out "$chr\t$tmp[9]\t$tmp[10]\tDEL\t$tmp[4]\n";
	}
	elsif ($tmp[4] > 0.2) #based on 15% VAF, 30% purity, log2(11.5/10)
	{
		print $fh_out "$chr\t$tmp[9]\t$tmp[10]\tDUP\t$tmp[4]\n";
	}
	else
	{
		print $fh_out "$chr\t$tmp[9]\t$tmp[10]\tNEU\t$tmp[4]\n";
	}	 
}

$fh->close();
$fh_out->close();

=head1 NAME

FACETs_tobed.pl - read CNV file and convert to bed format

=head1 SYNOPSIS

B<FACETs_tobed.pl> B<-sv> B<-output_bed>

