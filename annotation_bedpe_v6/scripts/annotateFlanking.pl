
use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path ;
use File::Copy;
use File::Find ;

use strict ;

# +- flanking
my $flanking = 100;
my $name = "anno=";
my $sep = '\t';

my $BEDTOOLS="/data/NYGC/Software/bedtools/bedtools-2.17.0/bin/bedtools";


my $inputBed = "";
my $outputBed = "";
my $annoBed = "";
my $tempBed = "";


### Get command line options
my $usage = "$0 -i|--inputBed <input bed file to annotate> -o|--outputBed <output bed file>\n".
            "-a|--annoBed <bed file to annote with> -t|--tempBed <temp file> \n".
            "-n|--name <name tag of annotated feature> -s|--sep <separator> -f|--flank <bp flanking start and end>\n";


GetOptions("inputBed|i=s" => \$inputBed,
    "outputBed|o=s" => \$outputBed,
    "annoBed|a=s" => \$annoBed,
    "tempBed|t=s" => \$tempBed,
    "name|n=s" => \$name,
    "sep|s=s" => \$sep,
    "flank|f=s" => \$flanking,
    "help|h" => sub {print "$usage\n" ; exit ;}
) ;

####

($inputBed ne "") or die "No input BED file supplied, Usage:\n$usage\n" ;
($outputBed ne "") or die "No output BED file supplied, Usage:\n$usage\n" ;
($annoBed ne "") or die "No annotation BED file supplied, Usage:\n$usage\n" ;
($tempBed ne "") or die "No temp file supplied, Usage:\n$usage\n" ;


my $tempBed2=$tempBed.".anno.bed";

# 1. make bed file of flanking intervals

open IN, "$inputBed" or die "Unable to open $inputBed \n" ;
open OUT, '>'."$tempBed" or die "Unable to open $tempBed \n" ;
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
    
    my $starta = $start1 - $flanking;
    if ($starta < 1 ) {$starta = 1;}
    my $enda = $start1 + $flanking;
    my $startb = $end2 - $flanking;
    if ($startb < 1 ) {$startb = 1;}
    my $endb = $end2 + $flanking;
    
    print OUT "$chr1\t$starta\t$enda\t$col[6]\t$linenumber\n";
    print OUT "$chr2\t$startb\t$endb\t$col[6]\t$linenumber.5\n";
    $linenumber +=1;
    
}
close IN;
close OUT;
print "$linenumber variants.\n";

# 2. annotate flanking intervals with % overlap with annotated intervals (annotateBed)

# get those that have any overlap with gap regions
# and put into order of linenumbers of original file....  dangerous! each variant should get ID, features should be collected in a map (ID->feature) and then assigned to correct variant 
print "$BEDTOOLS annotate -i $tempBed -files $annoBed | sort -k 5,5n -k 2,2n > $tempBed2";
system("$BEDTOOLS annotate -i $tempBed -files $annoBed | sort -k 5,5n -k 2,2n > $tempBed2");

# 3. add % overlap back to original inputBed -> outputBed


open IN, "$inputBed" or die "Unable to open $inputBed \n" ;
open INWITH, "$tempBed2" or die "Unable to open $tempBed2 \n" ;
open OUT, '>'."$outputBed" or die "Unable to open $outputBed \n" ;

print "\nAnnotating $inputBed with $tempBed2\n";


my $linenumber = 1;
while (my $line=<IN>)
{
    if ($line =~ /^#/m) {next;}
    # check left flank
    my $lineWith = <INWITH>;
    chomp $line ;
    chomp $lineWith ;
    my @colWith = split /\s+/, $lineWith  ;
    my @col = split /\s+/, $line  ;
    my $numFields = scalar @colWith;
    my $begina=$col[1]-$flanking;
    if ($begina < 1) {$begina= 1;}
    my $enda=$col[1]+$flanking;
    # security checks:
    #print $colWith[$numFields-2]." to $linenumber and $begin1 to ".$colWith[1]." and $end1 to ".$colWith[2]."/n";

    if( ($colWith[$numFields-2] ne $linenumber) || ($begina ne $colWith[1]) || ($enda ne $colWith[2]) )
    {
        print "$line\n";
        print "$lineWith\n";
        print "begina=$begina  colwith1=$colWith[1]\n";
        print "enda=$enda  colwith2=$colWith[2]\n";
	print "\nLines don't match. Exiting...\n";
        exit(1);
    }
    # annotation for left flank
    my $annoLeft = $colWith[$numFields-1]; chomp $annoLeft;

    # check right flank
    $lineWith = <INWITH>;
    chomp $lineWith ;
    @colWith = split /\s+/, $lineWith  ;
    my $beginb=$col[5]-$flanking;
    if ($beginb < 1) {$beginb= 1;}
    my $endb=$col[5]+$flanking;
    # security checks:
    if( ($colWith[$numFields-2] ne "$linenumber.5") || ($beginb ne $colWith[1]) || ($endb ne $colWith[2]) )
    {
        print "$line\n";
        print "$lineWith\n";
        print "beginB=$beginb  colwith1=$colWith[1]\n";
        print "endB=$endb  colwith2=$colWith[2]\n";
	print "\nLines don't match. Exiting...\n";
        exit(1);
    }
    my $annoRight = $colWith[$numFields-1]; chomp $annoRight;

    #print OUT "$line$sep$name=$annoLeft,$annoRight\n";
    print OUT "$line\t$name=$annoLeft,$annoRight\n";
    $linenumber +=1;
    
}
close IN;
close INWITH;
close OUT;



