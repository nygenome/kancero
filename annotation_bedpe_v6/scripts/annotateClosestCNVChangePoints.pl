
use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path ;
use List::Util qw(min max);
use strict ;
use POSIX "fmod";

my $name = "anno=";
my $sep = '\t';

my $BEDTOOLS="/data/NYGC/Software/bedtools/bedtools-2.17.0/bin/bedtools";

my $inputBedpe = "";
my $outputBedpe = "";
my $tempBedpe = "";
my $cnv = "";


### Get command line options
my $usage = "$0 \n".
	    "-i|--inputBedpe <input bedpe file to annotate>\n".
	    "-o|--outputBedpe <output bedpe file>\n".
            "-t|--tempBedpe <temp file> \n".
            "-s|--sep <separator>\n".
	    "-c|--inputCNV <CNV regions>\n";


GetOptions("inputBedpe|i=s" => \$inputBedpe,
    "outputBedpe|o=s" => \$outputBedpe,
    "tempBedpe|t=s" => \$tempBedpe,
    "sep|s=s" => \$sep,
    "inputCNV|c=s" => \$cnv,
    "help|h" => sub {print "$usage\n" ; exit ;}
) ;

####

($inputBedpe ne "") or die "No input BEDPE file supplied, Usage:\n$usage\n" ;
($outputBedpe ne "") or die "No output BEDPE file supplied, Usage:\n$usage\n" ;
($cnv ne "") or die "No input CNV file supplied, Usage:\n$usage\n" ;
($tempBedpe ne "") or die "No temp file supplied, Usage:\n$usage\n" ;


my $tempBedpe2=$tempBedpe.".anno.bed";

# 1. make bed file of flanking intervals

open IN, "$inputBedpe" or die "Unable to open $inputBedpe \n" ;
open OUT, '>'."$tempBedpe" or die "Unable to open $tempBedpe \n" ;
my $linenumber = 1;
while (my $line=<IN>)
{
    if ($line =~ /^#/m) {next;}
    chomp $line ;
    my @col = split /\s+/, $line  ;
    my $chr1 = $col[0]; chomp $chr1;
    my $start1 = $col[1]; chomp $start1;
    my $end1 = $col[2]; chomp $end1;
    my $chr2 = $col[3]; chomp $chr2;
    my $start2 = $col[4]; chomp $start2;
    my $end2 = $col[5]; chomp $end2;
    
    print OUT "$chr1\t$start1\t$end1\t$col[6]\t$linenumber\n";
    print OUT "$chr2\t$start2\t$end2\t$col[6]\t$linenumber.5\n";
    $linenumber +=1;
    
}
close IN;
close OUT;
print "$linenumber variants.\n";

# 2. annotate flanking intervals with closest CNV change points (annotateBed)

# get those that have any overlap with gap regions
# and put into order of linenumbers of original file....  dangerous! each variant should get ID, features should be collected in a map (ID->feature) and then assigned to correct variant
my $cnv_temp = $tempBedpe.".cnv.bed";
my $cmd = "cut -f \'1-5\' $cnv > $cnv_temp";
system("$cmd");

print "$BEDTOOLS closest -t all -a $tempBedpe -b $cnv_temp | sort -k 5,5n -k 2,2n > $tempBedpe2";
system("$BEDTOOLS closest -t all -a $tempBedpe -b $cnv_temp | sort -k 5,5n -k 2,2n > $tempBedpe2");

open IN, "$inputBedpe" or die "Unable to open $inputBedpe \n" ;
open INWITH, "$tempBedpe2" or die "Unable to open $tempBedpe2 \n" ;
open OUT, '>'."$outputBedpe" or die "Unable to open $outputBedpe \n" ;

print "\nAnnotating $inputBedpe with $tempBedpe2\n";

my %hash_left;
my %hash_right;

#getting all left breakpoint coordinates
while(my $line=<INWITH>)
{
	next if ($line =~ /\^#/);
	chomp $line;
	my @col = split /\s+/, $line;
	my $linenumber = $col[4];
	my $mod = fmod($linenumber,2);
	if (($mod == 0) || ($mod == 1))
	{
	    my $chra = $col[0];
	    my $begina = $col[1];
	    my $enda = $col[2];
	
	    my $key = "$chra.$begina.$enda";
	    push (@{ $hash_left{$key} }, $col[6]);
	    push (@{ $hash_left{$key} }, $col[7]);
	}
}
close INWITH;

#foreach my $key (keys %hash_left)
#{
#	print "$key\t@{$hash_left{$key}->[0]}\t@{$hash_left{$key}->[1]}\n";
#}

#getting all right breakpoint coordinates
open INWITH, "$tempBedpe2" or die "Unable to open $tempBedpe2 \n" ;
while(my $line=<INWITH>)
{
    next if ($line =~ /\^#/);
    chomp $line;
    my @col = split /\s+/, $line;
    my $linenumber = $col[4];
    my $mod = fmod($linenumber,2);
    if (($mod == 0.5) || ($mod == 1.5))
    {
	my $chra = $col[0];
    	my $begina = $col[1];
	my $enda = $col[2];

    	my $key = "$chra.$begina.$enda";
	push @{ $hash_right{$key} }, $col[6];
    	push @{ $hash_right{$key} }, $col[7];
    }
}
close INWITH;

while (my $line=<IN>)
{
    if ($line =~ /^#/m) {next;}
    chomp $line ;
    my @col = split /\s+/, $line;
    my $chra = $col[0];
    my $begina = $col[1];
    my $enda = $col[2];
    my $chrb = $col[3];
    my $beginb = $col[4];
    my $endb = $col[5];

    #annotation for left flank
    my $annoLeft = "";
    my $annoRight = "";
    
    my $diff = 999999999999999;
    my $left_change_pt;
    foreach my $c (@{$hash_left{"$chra.$begina.$enda"}})
    {
	if (abs($c - $begina) <= $diff)
	{
	    $left_change_pt = $c;
	    $diff = abs($c - $begina);
	}
    }
    $annoLeft = "$left_change_pt";

    #annotation for right flank
    my $diff = 999999999999999;
    my $right_change_pt;
    foreach my $c (@{$hash_right{"$chrb.$beginb.$endb"}})
    {
        if (abs($c - $beginb) <= $diff)
        {
            $right_change_pt = $c;
            $diff = abs($c - $beginb);
        }
    }
    $annoRight = "$right_change_pt";   
 
    print OUT "$line\t$annoLeft\t$annoRight\n";
}
close IN;
close OUT;	
