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
'output_bed' => undef
};

my $result = GetOptions($opt,
'sv=s',
'output_bed=s') || pod2usage(-verbose => 0);

#chrom	start	end	binNum	tumor	tumor_expect	normal	normal_expect	log2.copyRatio	log2.TumorExpectRatio
#1	10025	6407723	51725	1163984	1155744.219	1162340	1157420.134	0.00878510049123452	0.058650694392232
#1	6407724	6413223	55	522	1115.8	1082	1122.27	-1.03858192519726	-1.04755513101171
#1	6413224	10839767	43272	1088897	1111004.318	1088158	1112083.7177	0.00703592997710863	0.0194046838910633
#1	10839768	10843884	41	330	936.326	888	940.531	-1.41697356377725	-1.45614328129274
#1	10843885	16253904	44443	1137111	1145440.327	1139755	1146490.716	0.00262723496755534	0.037872402568739

my $fh_out = new FileHandle;
$fh_out->open(">$opt->{'output_bed'}") || die "Cannot open file $opt->{'output_bed'} for writing\n";

print $fh_out "\#chr\tstart\tend\ttype\tinfo\n";

my $fh = new FileHandle;
$fh->open($opt->{'sv'}) || die "Cannot open file $opt->{'sv'} for reading\n";

while (<$fh>)
{
    next if ($_ =~ /^\#/);
    next if ($_ =~ /^chrom/);
    chomp;
    my @tmp = split (/\t/, $_);
    my $chr1;
    my $chr1_temp = $tmp[0];
    if ($chr1_temp =~ /^chr/ ) {
	$chr1 = substr $tmp[0], 3;
    }
    else {
	$chr1 = $tmp[0];
    }
    
	next unless (($chr1 =~/^\d+?$/ and $chr1 >= 1 and $chr1<= 22) or ($chr1 eq "X"));

	if ($tmp[8] < -0.235) #based on 15% VAF, 30% purity, log2(8.5/10)
	{
		print $fh_out "$tmp[0]\t$tmp[1]\t$tmp[2]\tDEL\t$tmp[8]\n";
	}
	elsif ($tmp[8] > 0.2) #based on 15% VAF, 30% purity, log2(11.5/10)
	{
		print $fh_out "$tmp[0]\t$tmp[1]\t$tmp[2]\tDUP\t$tmp[8]\n";
	}
	else
	{
		print $fh_out "$tmp[0]\t$tmp[1]\t$tmp[2]\tNEU\t$tmp[8]\n";
	}	 
}

$fh->close();
$fh_out->close();

=head1 NAME

bicseq2_tobed.pl - read CNV file and convert to bed format

=head1 SYNOPSIS

B<bicseq2_tobed.pl> B<-sv> B<-output_bed>

