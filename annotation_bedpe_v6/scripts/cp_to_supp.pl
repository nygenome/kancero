#!/usr/bin/perl

use strict;
use warnings;
use FileHandle;
use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path;

my $splazers_bedpe = "";
my $supplemental_bedpe = "";
my $supp_out_bedpe = "";

GetOptions("splazers_bedpe|i=s" => \$splazers_bedpe,
	   "supplemental_bedpe|s:s" => \$supplemental_bedpe,
	   "supp_out_bedpe|o:s" => \$supp_out_bedpe
);


($splazers_bedpe ne "") or die "No input splazerS bedpe file\n" ;
($supplemental_bedpe ne "") or die "No input supplemental bedpe file\n" ;
($supp_out_bedpe ne "") or die "No output bedpe file\n" ;

# take splazerS columns from main bedpe and add them to supp bedpe using keys
my %splazers_main_hash;
my $fh = new FileHandle;
$fh->open("$splazers_bedpe") || die "Cannot open file $splazers_bedpe for reading\n";
while (<$fh>) {
    chomp;
    my @tmp = split(/\t/, $_);
    my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
    $splazers_main_hash{$key}->[0] = $tmp[$#tmp-1];
    $splazers_main_hash{$key}->[1] = $tmp[$#tmp];
}
$fh->close();

$fh->open("$supplemental_bedpe") || die "Cannot open file $supplemental_bedpe for reading\n";
open(my $fh2,">","$supp_out_bedpe") || die "Cannot open file $supp_out_bedpe for writing\n";
while (<$fh>) {
    chomp;
    my @tmp = split(/\t/, $_);
    my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
    my $tumor_splazers = $splazers_main_hash{$key}->[0];
    my $normal_splazers = $splazers_main_hash{$key}->[1];
    print $fh2 "$_\t$tumor_splazers\t$normal_splazers\n";
}
$fh->close();
close($fh2);

