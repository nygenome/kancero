#!/nfs/sw/perl/perl-5.26.0/bin/perl -w -I /nfs/sw/perl/perl-5.26.0/lib/5.26.0/x86_64-linux/


use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path ;
use File::Copy;
use File::Find ;

use strict;
use warnings;

use Graph;


my @mergeCols; # exclude "varscan" and "bicseq" for now
my $keepCols = 8;
my $mergedPos = 0; # 0 is max, 1 is avg, (2 is min for score only, clusters of components may not be mutually intersecting, ie min for pos might be empty)
my $mergedScore = 0;
my $numericScore = "1";
my $numCols = 12;
my $doNonNumericScore = "";

### Get command line options
my $usage = "$0 -m|--mergeCol <merge columns>  -n|--numCols <number of columns that represent A entry> \n".
            " --mergedPos <0 for max, 1 for avg>  --mergedScore <0 for max, 1 for avg, 2 for min, 3 for numMerged>\n";

my $sampleFile;
my $posPrior = "1";

GetOptions("mergeCol|m=i" => \@mergeCols,
    "numCols|n=i" => \$numCols,
    "keepCols|k=i" => \$keepCols,
    "mergedPos=i" => \$mergedPos,
    "mergedScore=i" => \$mergedScore,
    "concatScore" => \$doNonNumericScore,
    "help|h" => sub {print "$usage\n" ; exit ;}
) ;

# removed parameter posPrior, always switched on
#    "posPrior|p" => \$posPrior,
####

if($doNonNumericScore) { $numericScore = "";}


my @from;
my @to;


my $variantType;
my $first = 1;

while (my $line = <>) {
    my @col = split('\t',$line);
    
    if($first == 1) # we assume no header line
    {
        foreach my $mergeCol (@mergeCols)
        {
            ($mergeCol <= $numCols) or die "Columns that are supposed to be merged don't exist. NumCols=$numCols, mergeCol=$mergeCol\nExiting...\n";
        }
        $first = 0;
    }
   
    # shared between variants

    my $id1 = "$col[0]"; 
    my $id2 = "$col[$numCols]";
    for (my $i = 1; $i < $numCols; $i++)
    {
	chomp($col[$i]);
	chomp($col[$numCols+$i]);
        $id1 .= "\t$col[$i]";
        $id2 .= "\t$col[$numCols+$i]";
    }  
    
    # assuming BEDPE files to be sorted
    # make sure overlap preserves orientation and has at least 50% reciprocal overlap
    if ($col[0] eq $col[3])
    {
	# intrachromosomal -> check reciprocal overlap
	my $len1 = $col[5] - $col[1];
	my $len2 = $col[$numCols + 5] - $col[$numCols + 1];
	my $maxBegin = $col[1];
	($col[$numCols + 1] < $maxBegin) or $maxBegin = $col[$numCols + 1]; 
	my $minEnd = $col[5];
	($col[$numCols + 5] > $minEnd) or $minEnd = $col[$numCols + 5]; 
	my $intersectlen = $minEnd - $maxBegin;
	# at least 50% reciprocal
	(($intersectlen * 2.0)/($len1+$len2) >= 0.5) or next;
	# orientation preserved
	($col[8] eq $col[$numCols+8]) or next;
	($col[9] eq $col[$numCols+9]) or next; # adding double check
    }

    push(@from,$id1);
    push(@to,  $id2);

}

# create graph
my $g = Graph->new( undirected => 1 );

for (my $r = 0; $r <= $#from; $r++) {
    #  print "about to add edge\n";
    $g->add_edge($from[$r], $to[$r]);
}

# get connected components
my @subgraphs = $g->connected_components;

# for each connected component print the union:
# smallest start position, largest end position, highest score of any one individual entry
my @allgraphs;

#print "Number of merged variants: ".$#subgraphs."\n";

for my $subgraph ( @subgraphs ) {
    push @allgraphs, {};
    #        print "\nnew component:\n";
    my $minScore = 0;
    my $maxScore = 0;
    my $sumScore = 0;
    my $concatScore = "";
    my $numMerged = 0;
    my %mergeFields;
    my $step = 0;
    my $keepChr1 = 0;
    my $keepChr2 = 0;
    my $keepBeginPos1 = 0;
    my $keepBeginPos2 = 0;
    my $keepEndPos1 = 0;
    my $keepEndPos2 = 0;
    my $bestScore = 0;
    my $keepStrand1 = "";
    my $keepStrand2 = "";
    my $keepInfoManta = "";
    my $keepInfoSvaba = "";
    my $keepInfoLumpy = "";
    my $keepScoreManta = 0;
    my $keepScoreSvaba = 0;
    my $keepScoreLumpy = 0;
    my @col;
    for my $node ( @$subgraph ) {
        $numMerged += 1;
    
        @col = split('\t',$node);
        my $chr1 = $col[0];
        my $begin1 = $col[1]; 
	chomp($begin1);
        my $end1 = $col[2]; 
	chomp($end1);
        my $chr2 = $col[3];
        my $begin2 = $col[4]; 
	chomp($begin2);
        my $end2 = $col[5]; 
	chomp($end2);
        my $score = $col[7]; 
	chomp($score);
	my $strand1 = $col[8];
	chomp($strand1);
	my $strand2 = $col[9];
	chomp($strand2);
	my $info = $col[10];
	chomp($info);
	my $tag = $col[11]; 
	chomp($tag);
        
        #collect score info
	if ($numericScore ne ""){
	        ($score < $maxScore) or $maxScore = $score;
        	$sumScore += $score;
        	($score > $minScore) or $minScore = $score;
        }
        else{
		$concatScore .= "$score,";
	}

	if ($keepBeginPos1 == 0)
	{
		$keepBeginPos1 = $begin1; 
		$keepBeginPos2 = $begin2; 
		$keepChr1 = $chr1; 
		$keepEndPos1 = $end1; 
		$keepEndPos2 = $end2; 
		$keepChr2 = $chr2;
		$keepStrand1 = $strand1;
		$keepStrand2 = $strand2;
		if ($tag =~ /svaba/) {
		    $keepInfoSvaba = $info;
		    $keepScoreSvaba = $score
		}
		elsif ($tag =~ /manta/) {
		    $keepInfoManta = $info;
		    $keepScoreManta = $score;
		}
		elsif ($tag =~ /lumpy/) {
		    $keepInfoLumpy = $info;
		    $keepScoreLumpy = $score;
		}
	}
        
	# collect pos info
	if ($posPrior)
	{
	    #if($tag =~ /svaba/ && ($step < 3 || ($step == 3 && $score > $bestScore)) )
	    if($tag =~ /svaba/ && $step <= 3)
	    {
		if ($score > $keepScoreSvaba) {
		    $keepScoreSvaba = $score;
		    $keepInfoSvaba = $info;
		}
		# if it's already been called by svaba and the scores are the same, choose the min start breakpoint and take the endpoint/info partner
		if ($step == 3 && $score == $bestScore) {
		    if ($begin1 < $keepBeginPos1) {
			$keepBeginPos1 = $begin1;
			$keepBeginPos2 = $begin2;
			$keepChr1 = $chr1;
			$keepEndPos1 = $end1;
			$keepEndPos2 = $end2;
			$keepStrand1 = $strand1;
			$keepStrand2 = $strand2;
			$keepInfoSvaba = $info;
		    }
		    # if starting breakpoints are the same, choosing max end breakpoint and take the startpoint/info partner
		    elsif ($begin1 == $keepBeginPos1 && $begin2 > $keepBeginPos2) {
			$keepBeginPos1 = $begin1;
			$keepBeginPos2 = $begin2;
			$keepChr1 = $chr1;
			$keepEndPos1 = $end1;
			$keepEndPos2 = $end2;
			$keepStrand1 = $strand1;
			$keepStrand2 = $strand2;
			$keepInfoSvaba = $info;
		    }
		}
		# original: if it hasn't been called by svaba before, or if it has been but this score is better, update the final variables
		elsif ($step < 3 || ($step == 3 && $score > $bestScore)) {    
		    $step = 3;
		    $keepBeginPos1 = $begin1; 
		    $keepBeginPos2 = $begin2; 
		    $keepChr1 = $chr1; 
		    $keepEndPos1 = $end1; 
		    $keepEndPos2 = $end2; 
		    $keepChr2 = $chr2;
		    $keepStrand1 = $strand1;
		    $keepStrand2 = $strand2;
		    $keepInfoSvaba = $info;
		    $keepScoreSvaba = $score;
		    $bestScore = $score;
		}
	    }
	    if ($tag =~ /manta/) {
		if ($score > $keepScoreManta) {
		    $keepScoreManta = $score;
		    $keepInfoManta = $info;
		}
		if ($step <= 2) {
		    if ($step == 2 && $score == $bestScore) {
			if ($begin1 < $keepBeginPos1) {
			    $keepBeginPos1 = $begin1;
			    $keepBeginPos2 = $begin2;
			    $keepChr1 = $chr1;
			    $keepEndPos1 = $end1;
			    $keepEndPos2 = $end2;
			    $keepChr2 = $chr2;
			    $keepStrand1 = $strand1;
			    $keepStrand2 = $strand2;
			    $keepInfoManta = $info;
			}
			elsif ($begin1 == $keepBeginPos1 && $begin2 > $keepBeginPos2) {
			    $keepBeginPos1 = $begin1;
			    $keepBeginPos2 = $begin2;
			    $keepChr1 = $chr1;
			    $keepEndPos1 = $end1;
			    $keepEndPos2 = $end2;
			    $keepStrand1 = $strand1;
			    $keepStrand2 = $strand2;
			    $keepInfoManta = $info;
			}
		    }
		    elsif ($step < 2 || ($step == 2 && $score > $bestScore)) {
			$step = 2;
			$keepBeginPos1 = $begin1; 
			$keepBeginPos2 = $begin2; 
			$keepChr1 = $chr1; 
			$keepEndPos1 = $end1; 
			$keepEndPos2 = $end2; 
			$keepChr2 = $chr2;
			$keepStrand1 = $strand1;
			$keepStrand2 = $strand2;
			$keepInfoManta = $info;
			$keepScoreManta = $score;
			$bestScore = $score;
		    }
		}
	    }
	    if ($tag =~ /lumpy/) {
		if ($score > $keepScoreLumpy) {
		    $keepScoreLumpy = $score;
		    $keepInfoLumpy = $info;
		}
		if ($step <= 1) {	
		#if($tag =~ /lumpy/ && ($step < 1 || ($step == 1 && $score > $bestScore)))
		    if ($step == 1 && $score == $bestScore) {
			if ($begin1 < $keepBeginPos1) {
			    $keepBeginPos1 = $begin1;
			    $keepBeginPos2 = $begin2;
			    $keepChr1 = $chr1;
			    $keepEndPos1 = $end1;
			    $keepEndPos2 = $end2;
			    $keepChr2 = $chr2;
			    $keepStrand1 = $strand1;
			    $keepStrand2 = $strand2;
			    $keepInfoLumpy = $info;
			}
			elsif ($begin1 == $keepBeginPos1 && $begin2 > $keepBeginPos2) {
			    $keepBeginPos1 = $begin1;
			    $keepBeginPos2 = $begin2;
			    $keepChr1 = $chr1;
			    $keepEndPos1 = $end1;
			    $keepEndPos2 = $end2;
			    $keepStrand1 = $strand1;
			    $keepStrand2 = $strand2;
			    $keepInfoLumpy = $info;
			}
		    }
		    elsif ($step < 1 || ($step == 1 && $score > $bestScore)) {   
			$step = 1;
			$keepBeginPos1 = $begin1; 
			$keepBeginPos2 = $begin2; 
			$keepChr1 = $chr1; 
			$keepEndPos1 = $end1; 
			$keepEndPos2 = $end2; 
			$keepChr2 = $chr2;
			$keepStrand1 = $strand1;
			$keepStrand2 = $strand2;
			$keepInfoLumpy = $info;
			$keepScoreLumpy = $score;
			$bestScore = $score;
		    }
		}
	    }
	}

        # these are the cols we just want to drag with us
        foreach my $mergeCol (@mergeCols)
        {
            ($mergeCol <= $numCols) or next;
	    # only take if it's the first to be added or if it's unique (hasn't already been added)
	    if ($numMerged == 1) {
		$mergeFields{$mergeCol-1} .= $col[$mergeCol-1]; 
	    }
	    elsif ($numMerged != 1 && $mergeFields{$mergeCol-1} !~ /$col[$mergeCol-1]/){
		$mergeFields{$mergeCol-1} .= ",";
		$mergeFields{$mergeCol-1} .= $col[$mergeCol-1];
	    }
	    #($numMerged == 1) or $mergeFields{$mergeCol-1} .= ",";
            #$mergeFields{$mergeCol-1} .= $col[$mergeCol-1];
        }
        
    }
    
    my ($chr1, $begin1, $end1, $chr2, $begin2, $end2, $strand1, $strand2, $svtype, $finalScore, $finalInfo);
  
    # position
    #if($posPrior && $step > 0)   # always switched on
    #{
    $chr1 = $keepChr1;
    $begin1 = $keepBeginPos1;
    $begin2 = $keepBeginPos2;
    $chr2 = $keepChr2;
    $end1 = $keepEndPos1;
    $end2 = $keepEndPos2;
    $strand1 = $keepStrand1;
    $strand2 = $keepStrand2;
    $finalInfo = "";
    if ($keepInfoSvaba ne "") {
	$finalInfo .= $keepInfoSvaba;
    }
    if ($keepInfoManta ne "") {
	if ($finalInfo ne "") {
	    $finalInfo .= ",$keepInfoManta";
	}
	else {
	    $finalInfo = $keepInfoManta;
	}
    }
    if ($keepInfoLumpy ne "") {
	if ($finalInfo ne "") {
	    $finalInfo .= ",$keepInfoLumpy";
	}
	else {
	    $finalInfo = $keepInfoLumpy;
	}
    }
    $svtype = "";
    if ($chr1 eq $chr2) {
	if ($strand1 eq $strand2) {
	    $svtype = "INV";
	}
	elsif ($strand1 eq "+" && $strand2 eq "-") {
	    $svtype = "DEL";
	}
	elsif ($strand1 eq "-" && $strand2 eq "+") {
	    $svtype = "DUP";
	}
    }
    else {
	$svtype = "TRA";
    }
    #}
  

    # score
   if ($numericScore ne "")
   {
    	if ($mergedScore == 0) # max
    	{
    	    $finalScore = $maxScore;
    	}
    	elsif ($mergedScore == 1) # avg
    	{
    	    $finalScore = $sumScore/$numMerged;
    	}
    	elsif ($mergedScore == 2) # min
    	{
    	    $finalScore = $minScore;
   	}
    	elsif ($mergedScore == 3) # number of merged variants
    	{
	    $finalScore = $numMerged;
    	}
    }
    else
    {
	# get rid of the last comma
	chop($concatScore);
	$finalScore=$concatScore;
    }
 
    # make variant ready for output
    #my $mergedVariant = "$chr1\t$begin1\t$end1\t$chr2\t$begin2\t$end2";
    # use score as NA for now... we may use scoring tool at some point
    my $mergedVariant = "$chr1\t$begin1\t$end1\t$chr2\t$begin2\t$end2\t$svtype\tNA\t$strand1\t$strand2\t$finalInfo";  
    #for (my $i=6; $i<$keepCols; $i++)
    for (my $i=11; $i<$keepCols; $i++) 
    {
	if (exists $mergeFields{$i})
	{
	    $mergedVariant .= "\t".$mergeFields{$i};
	}
	else
	{
	    $mergedVariant .= "\t".$col[$i];
	}

    }
    
    print "$mergedVariant\n";
    
}
