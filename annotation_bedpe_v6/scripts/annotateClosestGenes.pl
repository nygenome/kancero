
use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path ;
use File::Copy;
use File::Find ;

use strict ;

my $name = "anno=";
my $sep = '\t';

my $BEDTOOLS="/data/NYGC/Software/bedtools/bedtools-2.17.0/bin/bedtools";


my $inputBedpe = "";
my $outputBedpe = "";
my $tempBedpe = "";
my $refseq = "";


### Get command line options
my $usage = "$0 \n".
	    "-i|--inputBedpe <input bedpe file to annotate>\n".
	    "-o|--outputBedpe <output bedpe file>\n".
            "-t|--tempBedpe <temp file> \n".
            "-s|--sep <separator>\n".
	    "-r|--refseq <refseq genes>\n";


GetOptions("inputBedpe|i=s" => \$inputBedpe,
    "outputBedpe|o=s" => \$outputBedpe,
    "tempBedpe|t=s" => \$tempBedpe,
    "sep|s=s" => \$sep,
    "refseq|r=s" => \$refseq,
    "help|h" => sub {print "$usage\n" ; exit ;}
) ;

####

($inputBedpe ne "") or die "No input BEDPE file supplied, Usage:\n$usage\n" ;
($outputBedpe ne "") or die "No output BEDPE file supplied, Usage:\n$usage\n" ;
($refseq ne "") or die "No refseq file supplied, Usage:\n$usage\n" ;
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

# 2. annotate flanking intervals with % overlap with annotated intervals (annotateBed)

# get those that have any overlap with gap regions
# and put into order of linenumbers of original file....  dangerous! each variant should get ID, features should be collected in a map (ID->feature) and then assigned to correct variant
print "$BEDTOOLS closest -d -io -t first -a $tempBedpe -b $refseq | sort -k 5,5n -k 2,2n > $tempBedpe2";
system("$BEDTOOLS closest -d -io -t first -a $tempBedpe -b $refseq | sort -k 5,5n -k 2,2n > $tempBedpe2");

# 3. add % overlap back to original inputBed -> outputBed


open IN, "$inputBedpe" or die "Unable to open $inputBedpe \n" ;
open INWITH, "$tempBedpe2" or die "Unable to open $tempBedpe2 \n" ;
open OUT, '>'."$outputBedpe" or die "Unable to open $outputBedpe \n" ;

print "\nAnnotating $inputBedpe with $tempBedpe2\n";

#10	13031487	13031488	INV,INV,ITX,ITX	1	10	13142081	13180276	+	OPTN	13151122	13178866	16	13142081,13150137,13150961,13151096,13152273,13154452,13158266,13160887,13164384,13165994,13167417,13167945,13169744,13174066,13175501,13178744	13142302,13150289,13151015,13151288,13152476,13154635,13158340,13161040,13164487,13166110,13167567,13168039,13169903,13174197,13175581,13180276	-	13142303,13150290,13151016,13151289,13152477,13154636,13158341,13161041,13164488,13166111,13167568,13168040,13169904,13174198,13175582,	13150136,13150960,13151095,13152272,13154451,13158265,13160886,13164383,13165993,13167416,13167944,13169743,13174065,13175500,13178743,	110594
#10	11494488	11494489	INV,INV,ITX,ITX	1.5	10	11502508	11653788	-	USP6NL	11504439	11653788	17	11502508,11523768,11526969,11527167,11527815,11531100,11532830,11535117,11543099,11551593,11560533,11567384,11569498,11574176,11606122,11639629,11653441	11505848,11523921,11527069,11527233,11527910,11531221,11532879,11535227,11543207,11551674,11560573,11567467,11569566,11574279,11607637,11639716,11653788	-	11505849,11523922,11527070,11527234,11527911,11531222,11532880,11535228,11543208,11551675,11560574,11567468,11569567,11574280,11607638,11639717,	11523767,11526968,11527166,11527814,11531099,11532829,11535116,11543098,11551592,11560532,11567383,11569497,11574175,11606121,11639628,11653440,	8020
my $linenumber = 1;
while (my $line=<IN>)
{
    if ($line =~ /^#/m) {next;}
    my $lineWith = <INWITH>;
    chomp $line ;
    chomp $lineWith ;
    my @colWith = split /\s+/, $lineWith  ;
    my @col = split /\s+/, $line  ;
    my $numFields = scalar @colWith;
    my $begina=$col[1];
    my $enda=$col[2];
    # security checks:
    #print $colWith[$numFields-2]." to $linenumber and $begin1 to ".$colWith[1]." and $end1 to ".$colWith[2]."/n";

    if( ($colWith[4] ne $linenumber) || ($begina ne $colWith[1]) || ($enda ne $colWith[2]) )
    {
        print "$line\n";
        print "$lineWith\n";
        print "begina=$begina  colwith1=$colWith[1]\n";
        print "enda=$enda  colwith2=$colWith[2]\n";
		print "\nLines don't match. Exiting...\n";
        exit(1);
    }
    # annotation for left flank
    my $closest = $colWith[-1];
	my $annoLeft = "";
	my $annoRight = "";
	if ($closest <= 20000)
	{
		$annoLeft = ";ClosestL=$colWith[9]"; chomp $annoLeft;
	}
	else
	{
		$annoLeft = ";ClosestL=";
	}


    # check right flank
    $lineWith = <INWITH>;
    chomp $lineWith ;
    @colWith = split /\s+/, $lineWith  ;
    my $beginb=$col[4];
    my $endb=$col[5];
    # security checks:
    if( ($colWith[4] ne "$linenumber.5") || ($beginb ne $colWith[1]) || ($endb ne $colWith[2]) )
    {
        print "$line\n";
        print "$lineWith\n";
        print "beginB=$beginb  colwith1=$colWith[1]\n";
        print "endB=$endb  colwith2=$colWith[2]\n";
		print "\nLines don't match. Exiting...\n";
        exit(1);
    }

	# annotation for right flank
	$closest = $colWith[-1];
    if ($closest <= 20000)
    {
        $annoRight = ";ClosestR=$colWith[9]"; chomp $annoLeft;
    }
    else
    {
        $annoRight = ";ClosestR=";
    }
    print OUT "$line$annoLeft$annoRight\n";
    $linenumber +=1;
    
}
close IN;
close INWITH;
close OUT;



