#!/usr/bin/perl
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.1
# Author: NYGC CompBio and Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
use strict;
use warnings;
use FileHandle;
use Getopt::Long;
use Pod::Usage;

if (@ARGV == 0) {pod2usage(-verbose => 0);}
my $opt = {
'input' => undef
};

my $result = GetOptions($opt,
'input=s') || pod2usage(-verbose => 0);

my $input = $opt->{'input'};
my $fh = new FileHandle;
$fh->open($input) || die "ERROR: Cannot open file $input for reading\n";
my $cnt = 1;
#chrom   start   end     length  name    %gc     mean_coverage   normalized_coverage
#1       762097  762270  174     target  0.54023 61.545977       0.876966
print "cnv.id\tchr\tpos\tnormalized_coverage\n";
while (<$fh>)
{
	next if ($_ =~ /^chrom/);
	chomp;
	my @tmp = split(/\t/, $_);
	print "$cnt\t$tmp[0]\t$tmp[1]\t$tmp[-1]\n";
	$cnt++;

}
$fh->close();

=head1 NAME

create_refseq.pl

=head1 SYNOPSIS

B<create_autocorrelation_input.pl> B<-input.HsMetrics.perTargetCoverage.txt>
