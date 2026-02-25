#!/nfs/sw/perl/perl-5.26.0/bin/perl

use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path ;
use File::Copy;
use File::Find ;
use strict ;
use Config::General;

# input bed file is in format:
# chr start end [flank]

my $outDir=""; 
my $bedpeFile="";

my $bamFile = "";
my $readLen = 151;
my $runID = "spiral";
my $maxNumErrors = 10;
my $fh;
my $batchNum = 0;
my $script;
my $shortID;

my $doAllSteps = "";
#my $step = 1; # step 1 split mapping, sends to cluster
my $step = 2; # step 2 just parses results from step 1

my $buff = 100 ; # buffer in between ref segments
my $minLength = 18;
my $maxSplitErr = 2;
my $scriptDir="/nethome/akemde/pipelines/somatic"; 
my $samtools = "/data/NYGC/Software/samtools/samtools-0.1.19/samtools";
my $bam2fastq = "bam2fastq";
my $splazers = "splazers";
my $gappedParamsDir = "/nfs/sweng/tools/seqan-tools/releases/release-20160628.01/gapped_params/";
my $sample = "sample";
# flank 500 is more precise
my $flank = 500;
my $bpPosFlank = 250;
my $force = "";
my $finalOut2 = "";
my $minMapQ = 10;
my $splitPenalty = 10;
my $batch = 1;
my $log = "";
my $stop_flag;
# NEW
my $build = "GRCh37";
my $configfile = "";

### Get command line options
# TODO update usage message
my $usage = "$0  --bam <bamfile>   -of|--outputFile <output bedpe file>\n".
"\t   -readlen <readlen>   -sample <sampleID (for outputfilenames)>   -o|--outputDir <outputDirectory for temp files>\n".
"\t   -bp|--bedpe <BEDPE file with candidate SVs> --build <GRCh37/GRCh38> --configfile <configfile> \n".
"\t   -flg|--stop_flag --build <genome_build>\n";


GetOptions(
"outputDir|o=s" => \$outDir,
"outputFile|of=s" => \$finalOut2,
"bedpe|bp=s" => \$bedpeFile,
"bam=s" => \$bamFile,
"sample|s=s" => \$sample,
"force" => \$force,
"readlen=i" => \$readLen,
"build=s" => \$build, # NEW
"configfile=s" => \$configfile, #NEW
"slop=i" => \$flank,
"minsplitlen=i" => \$minLength,
"maxspliterr=i" => \$maxSplitErr,
"mapQ=i" => \$minMapQ,
"step=i" => \$step,
"batch=i" => \$batch,
"runID=s" => \$runID,
"log=s" => \$log,
"stop_flag|flg" => \$stop_flag,
"help|h" => sub {print "$usage\n" ; exit ;}
) ;

####

($bamFile ne "") or die "No BAM file supplied, Usage:\n$usage\n" ;

unless (-e "$configfile")
{
    die "Config file $configfile does not exist\n";
}
my $conf = Config::General->new($configfile);
my %config = $conf->getall;


# if no bed file given:
#    get all intervals in hg that are connected with virus
#    make bed file (merged with bedtools merge)
# open bed file, and for each entry:
# 1. do SplazerSplit read search
#    a. make combined virus + chr_fragment reference sequences (4 combos)
#    b. extract reads from bam file
#    c. run SplazerS
#    d. get unique reads --> transform coordinates
# 2. plot NBICseq read depth segments for that region (and genotype intensities if available)
# 3. make IGV batch script to produce IGV snapshots




if ($finalOut2 eq "")
{
    $finalOut2 = "$outDir/$runID.$sample.final.out";
}

if (! -d "$outDir/tmp")
{
	mkpath("$outDir/tmp");
}
open IN, "$bedpeFile" or die "Unable to open $bedpeFile \n" ;

my $append = "";
my $appendReport = "";
my $candCount = 0;
my $finalOut = $finalOut2.".all.bedpe";

if ((-e "$finalOut" || -e $finalOut2) && ($force eq ""))
{
	print("Result files $finalOut and $finalOut2 exist!\n");
	print("Use parameter -f to force overwriting.\n");
	exit(0);
}
if (-e "$finalOut2")
{
	system("rm $finalOut");
	system("rm $finalOut2");
	if ($step == 1) {system("rm $outDir/$runID.$sample.holdIds.txt");}
}

my $logfile;
my $logprefix = "$outDir/$runID.$sample.log";

while (my $line = (<IN>)){

   # print "Candidate: $line\n";
    !($line =~ /^#/m) or next;
    chomp $line ;
    my @col = split /\s+/, $line  ;
    $candCount += 1;
    # extract info for this SV
    my $chr1 = $col[0];
    my $chr2 = $col[3];
    my $start1 = $col[1];
    my $start2 = $col[4];
    my $end1 = $col[2];
    my $end2 = $col[5];
    my $type = $col[6];
    # keeping evidence column
    my $support = $col[7];
    my $ori1 = $col[8];
    my $ori2 = $col[9]; 
    chomp($start1); chomp($end1);
    chomp($start2); chomp($end2);
    #my $flank = $col[4];
    #my $flank = int(($end-$start)/10);
    #if ($flank < ($end-$start)/4)
    #    {
    #            $flank = int(($end-$start)/4);
    #    }
    #my @samples = split /,/, $col[5]  ;

    my $ID = "$runID"."_"."$sample"."_"."$chr1"."_"."$start1"."_"."$end1"."_"."$chr2"."_"."$start2"."_"."$end2";  # this will be used in the filenames

    # STEP 1: make reference sequence
    my $pos1a = $start1 - $flank;
    ($pos1a > 0) or ($pos1a = 0 );
    my $pos1b = $end1 + $flank;
    my $pos2a = $start2 - $flank;
    ($pos2a > 0) or ($pos2a = 0 );
    my $pos2b = $end2 + $flank;

    my $innerFlank1 = $flank;
    my $innerFlank2 = $flank;
    

    # make sure intervals don't overlap (for small deletions)
    # NEW: updating for chr prefix
    #if (($pos1b >= $pos2a) && ($chr1 == $chr2) && ($ori1 != $ori2) && ($ori1 eq "+" ))
    if (($pos1b >= $pos2a) && ($chr1 eq $chr2) && ($ori1 != $ori2) && ($ori1 eq "+" ))
    {
	$pos1b = $start1 + ($start2 - $start1)/2;
	$pos2a = $start1 + ($start2 - $start1)/2 + 1;
	$innerFlank1 = ($start2 - $start1)/2;
	$innerFlank2 = ($start2 - $start1 + 1)/2;
    }
    
    my $ref = "$outDir/$ID"."_combined_refs.fa";
    my $len = $pos1b - $pos1a;
    my $args = "";
    ($ori1=~/\+/m) or $args = $args." -rc1 ";
    ($ori2=~/\-/m) or $args = $args." -rc2 ";

    my $typeOfRef = 1;
    if (($ori1=~/\+/m) && ($ori2=~/\-/m)){ $typeOfRef = 1; }
    if (($ori1=~/\+/m) && ($ori2=~/\+/m)){ $typeOfRef = 2; }
    if (($ori1=~/\-/m) && ($ori2=~/\-/m)){ $typeOfRef = 3; }
    if (($ori1=~/\-/m) && ($ori2=~/\+/m)){ $typeOfRef = 4; }


    if ( $step < 2 )
    {

	# start a new script when multiple of $batch is reached
	if ( ($candCount-1) % $batch == 0 ){
	    $batchNum += 1;
	    $logfile = "$logprefix.batch$batchNum.log";
	    #close previous unless $batchNum == 1 and qsub
    	    if ($batchNum > 1) {  
		print $fh "\n# Finished $batchNum-1 | tee -a $logfile\n"; 
		close $fh;
		if (not defined ($stop_flag))
		{
		    # I'm changing -N $shortID to a stable name for all jobs
		    # also adding time limit to make sure it starts running as soon as possible
		    system("qsub -P compbio -o $outDir/$shortID.out.txt -e $outDir/$shortID.err.txt -N splazerSbatches -l h_rt=5:0:0 -l s_rt=5:0:0 -l h_vmem=16G $script");
		}
	    }

	    $script = "$outDir/$runID.batch$batchNum.run.sh";
	    open($fh, '>', $script) or die "Could not open file $script";
	    system("chmod 775 $script");
	    print $fh "#\!/bin/bash\n";
	    print $fh "#\$ -cwd\n";
	    print $fh "SEQAN_TOOLS=/nfs/sweng/tools/seqan-tools/releases/release-20160628.01/\n";
	    print $fh "SEQAN_TOOLS_BIN=/nfs/sweng/tools/seqan-tools/releases/release-20160628.01/bin\n";
	    print $fh "SEQAN_TOOLS_SCRIPTS=/nfs/sweng/tools/seqan-tools/releases/release-20160628.01/scripts\n";
	    print $fh "export PATH=\$SEQAN_TOOLS:\$SEQAN_TOOLS_BIN:\$SEQAN_TOOLS_SCRIPTS:\$PATH\n";
	    print $fh "echo Starting batch $batchNum on `hostname --short` `date` | tee -a $logfile >&2\n";

    	    $shortID="$runID.$sample.batch$batchNum";
    	    system("echo $shortID >> $outDir/$runID.$sample.holdIds.txt");
	}



	print $fh "echo Next candidate `date` | tee -a $logfile >&2\n";
	print $fh "\n# Make combined reference file | tee -a $logfile\n";
	if ($build eq "GRCh37") {
	    # /gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37_chr$chr1.fasta
	    print $fh "combine_refs $config{'other_resources'}{'GRCh37'}{'per_chrom_fasta_prefix'}$chr1.fasta $config{'other_resources'}{'GRCh37'}{'per_chrom_fasta_prefix'}$chr2.fasta -i1 $pos1a-$pos1b  -i2 $pos2a-$pos2b $args > $ref\n";
	}
	elsif ($build eq "GRCh38") {
	    #/gpfs/commons/home/rsanghvi/repositories/Reference_genomes/Homo_sapiens/GRCh38_full_analysis_set_plus_decoy_hla/chromosomes/GRCh38_full_analysis_set_plus_decoy_hla_$chr1.fasta
	    print $fh "combine_refs $config{'other_resources'}{'GRCh38'}{'per_chrom_fasta_prefix'}$chr1.fasta  $config{'other_resources'}{'GRCh38'}{'per_chrom_fasta_prefix'}$chr2.fasta -i1 $pos1a-$pos1b  -i2 $pos2a-$pos2b $args > $ref\n";
	}
	else {
	    die "ERROR: SplazerS issue with Genome Build\n";
	}

	#print "Made combined reference file.\n";
    

	# STEP 2: extract reads from BAM file
	print $fh "# Extract reads | tee -a $logfile\n";
	my $virusReadsFastq = "$outDir/$ID.side1.reads.fastq";
	my $virusReadsSam = "$outDir/$ID.side1.reads.sam";
	# system("$samtools view -F 1024  $bamFile $chr1:$pos1a-$pos1b | awk \' \$6!=\"".$readLen."M\" {print \"\@\"\$1\"_\"\$2\"_\"\$3\"_\"\$4\"_\"\$5\"_\"\$6\"\\n\"\$10\"\\n+\\n\"\$11}\' > $virusReadsFastq");
	#    print $fh "$samtools view -F 1024  $bamFile $chr1:$pos1a-$pos1b | awk \' \$6!=\"".$readLen."M\" {print \"\@\"\$1\"_\"\$2\"_\"\$3\"_\"\$4\"_\"\$5\"_\"\$6\"\\n\"\$10\"\\n+\\n\"\$11}\' > $virusReadsFastq\n";
	print $fh "$samtools view -F 1024  $bamFile $chr1:$pos1a-$pos1b | awk \' \$6!=\"".$readLen."M\" \' | cut -f 1-11   > $virusReadsSam\n";
	print $fh "$bam2fastq -b $virusReadsSam  > $virusReadsFastq\n";


	# extract human reads
	my $humanReadsFastq = "$outDir/$ID.side2.reads.fastq";
	my $humanReadsSam = "$outDir/$ID.side2.reads.sam";
	#system("$samtools view -F 1024  $bamFile $chr2:$pos2a-$pos2b | awk \' \$6!=\"".$readLen."M\" {print \"\@\"\$1\"_\"\$2\"_\"\$3\"_\"\$4\"_\"\$5\"_\"\$6\"\\n\"\$10\"\\n+\\n\"\$11}\' > $humanReadsFastq");
	#    print $fh "$samtools view -F 1024  $bamFile $chr2:$pos2a-$pos2b | awk \' \$6!=\"".$readLen."M\" {print \"\@\"\$1\"_\"\$2\"_\"\$3\"_\"\$4\"_\"\$5\"_\"\$6\"\\n\"\$10\"\\n+\\n\"\$11}\' > $humanReadsFastq\n";
	print $fh "$samtools view -F 1024  $bamFile $chr2:$pos2a-$pos2b | awk \' \$6!=\"".$readLen."M\" \' | cut -f 1-11   > $humanReadsSam\n";
	print $fh "$bam2fastq -b $humanReadsSam  > $humanReadsFastq\n";


	#print  "Extracted reads.\n";


	# concatenate read fastq files
	my $readsFastq = "$outDir/$ID.reads.fastq";
	print $fh "cat $humanReadsFastq $virusReadsFastq > $readsFastq\n";
	#    system("cat $humanReadsFastq $virusReadsFastq > $readsFastq");
    


	# STEP 3: split map reads
	print $fh "# Splitmap reads | tee -a $logfile\n";
	print $fh "if [ -s $readsFastq ] ; then \n";
	my $maxGap = 1000000; # to be on the safe side...
	print $fh "$splazers $ref $readsFastq -sm $minLength -es $maxSplitErr -ep $maxSplitErr -i 95 -maxG $maxGap -pd $gappedParamsDir -pc $splitPenalty -of 3 -o $outDir/$sample.$ID.flanking$flank.fastq.splazers.gff\n";
	#    system("$splazers $ref $readsFastq -sm $minLength -es $maxSplitErr -ep $maxSplitErr -i 95 -maxG $maxGap -pd $gappedParamsDir -pc $splitPenalty -of 3 -o $outDir/$sample.$ID.flanking$flank.fastq.splazers.gff");


	print "Splitmapped reads. | tee -a $logfile\n";
	print $fh "grep uniq $outDir/$sample.$ID.flanking$flank.fastq.splazers.gff | awk -v len=$len '\$4<len && \$5>len ' | sort -k 4,4n -k 5,5n  > $outDir/$sample.$ID.flanking$flank.fastq.splazers.sorted.gff\n";
	#    system("grep uniq $outDir/$sample.$ID.flanking$flank.fastq.splazers.gff | awk -v len=$len '\$4<len && \$5>len ' | sort -k 4,4n -k 5,5n  > $outDir/$sample.$ID.flanking$flank.fastq.splazers.sorted.gff");
    

	print $fh "# Extract calls supported by 2+ reads | tee -a $logfile \n";
	print $fh "perl \$SEQAN_TOOLS_SCRIPTS/parseSplazersToDel.pl -i $outDir/$sample.$ID.flanking$flank.fastq.splazers.sorted.gff -o $outDir/$sample.$ID.flanking$flank.del.out -op $outDir/tmp/$sample.sv.$ID.tmp -t 2 -md 0 -mp 0 -tl $minLength -rl $readLen -te 1 -re $maxNumErrors\n";
	#    system("perl /nethome/akemde/scripts_general/parseSplazersToDel.pl -i $outDir/$sample.$ID.flanking$flank.fastq.splazers.sorted.gff -o $outDir/$sample.$ID.flanking$flank.del.out -op /nethome/akemde/tmp/$sample.sv.$ID.tmp -t 2 -md 0 -mp 0 -tl $minLength -rl $readLen -te 1 -re $maxNumErrors");

	print $fh "rm $outDir/$sample.$ID.flanking$flank.fastq.splazers.gff $outDir/$sample.$ID.flanking$flank.fastq.splazers.sorted.gff $outDir/$sample.$ID.flanking$flank.del.out.test.unfiltered $outDir/$sample.$ID.flanking$flank.del.out.unfiltered \n";

	print $fh "fi \n";
	print $fh "rm $ref $readsFastq $humanReadsFastq $virusReadsFastq $humanReadsSam $virusReadsSam \n";
	#   
	#   my $grepsplit = "grep unique $outDir/$sample.$ID.flanking$flank.fastq.splazers.gff | awk -v len=$len '\$4<len && \$5>len ' | cut -f 1 | sort | uniq -c";
	#    print("Number of uniquely mapping split reads: ");
	#    system("$grepsplit");

	#    print("head $outDir/$sample.$ID.flanking$flank.del.out\n");
	#    system("head $outDir/$sample.$ID.flanking$flank.del.out");
	#    print("\n\n\n");





	# need to look for the split-read based call that is closest to the original coordinates
	# parse through resulting bedpe file, take coordinate that has most split read support, check if +- maxD from reported breakpoints
	# print original entry + splazers=X


	my $ref1 = "chr$chr1"."_for_$chr2"."_for";
	my $ref2 = "chr$chr1"."_for_$chr2"."_rev";
	my $ref3 = "chr$chr1"."_rev_$chr2"."_for";
	my $ref4 = "chr$chr1"."_rev_$chr2"."_rev";

	if (-e "$outDir/$sample.$ID.flanking$flank.del.out" )
	{
	    if ($typeOfRef == 1 )
	    {
		#    print $fh "grep \"^$ref1\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=\$4+$pos1a ; virpos=\$5+$pos2a-$len-$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t+\t-\"}\' >> $finalOut\n";
		system("grep \"^$ref1\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=\$4+$pos1a ; virpos=\$5+$pos2a-$len-$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t+\t-\"}\' >> $finalOut");
		#udpating because no evidence column anymore
		#system("grep \"^$ref1\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v ID=$ID \'{chrpos=\$4+$pos1a ; virpos=\$5+$pos2a-$len-$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\tsupport:\"\$6\"\t+\t-\"}\' >> $finalOut");
	    }
	    if ($typeOfRef == 2)
	    {
		#    print $fh "grep \"^$ref2\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=\$4+$pos1a ; virpos=$pos2b-\$5+$len+$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t+\t+\"}\' >> $finalOut\n";
		system("grep \"^$ref2\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=\$4+$pos1a ; virpos=$pos2b-\$5+$len+$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t+\t+\"}\' >> $finalOut");
		#system("grep \"^$ref2\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v ID=$ID \'{chrpos=\$4+$pos1a ; virpos=$pos2b-\$5+$len+$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\tsupport:\"\$6\"\t+\t+\"}\' >> $finalOut");
	    }

	    if ($typeOfRef == 3)
	    {
		#    print $fh "grep \"^$ref3\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=$pos1b-\$4 ; virpos=\$5+$pos2a-$len-$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t-\t-\"}\' >> $finalOut\n";
		system("grep \"^$ref3\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=$pos1b-\$4 ; virpos=\$5+$pos2a-$len-$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t-\t-\"}\' >> $finalOut");
		#system("grep \"^$ref3\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v ID=$ID \'{chrpos=$pos1b-\$4 ; virpos=\$5+$pos2a-$len-$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\tsupport:\"\$6\"\t-\t-\"}\' >> $finalOut");
	    }

	    if ($typeOfRef == 4)
	    {
		#    print $fh "grep \"^$ref4\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=$pos1b-\$4 ; virpos=$pos2b-\$5+$len+$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t-\t+\"}\' >> $finalOut\n";
		system("grep \"^$ref4\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v support=$support -v ID=$ID \'{chrpos=$pos1b-\$4 ; virpos=$pos2b-\$5+$len+$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\t\"support\":\"\$6\"\t-\t+\"}\' >> $finalOut");
		#system("grep \"^$ref4\" $outDir/$sample.$ID.flanking$flank.del.out | awk -v chr1=$chr1 -v chr2=$chr2 -v ID=$ID \'{chrpos=$pos1b-\$4 ; virpos=$pos2b-\$5+$len+$buff} {print chr1\"\t\"chrpos\"\t\"chrpos\"\t\"chr2\"\t\"virpos\"\t\"virpos\"\t\"ID\"\tsupport:\"\$6\"\t-\t+\"}\' >> $finalOut");
	    }
	}

    }
    elsif ($step > 1 )
    {
	# parse output
	#
	#


	my $newpos1 = 0;
	my $newpos2 = 0;
	my $splitReads = 0;

   
	if (open IN2, "$outDir/$sample.$ID.flanking$flank.del.out")
	{
	    #open IN2, "$outDir/$sample.$ID.flanking$flank.del.out" or die "Unable to open $outDir/$sample.$ID.flanking$flank.del.out \n" ;

	    #my $bestDist = 4*$flank + $buff;
	    my $bestSDist = 2*$flank + $innerFlank1 + $innerFlank2 + $buff + ($end1-$start1) + ($end2-$start2);
	    my $expSize = $buff + $innerFlank1 + $innerFlank2 + 0.5 * ($end1-$start1) + 0.5* ($end2-$start2); # midpoint of two bp intervals
	    my $bestS = 0;
	    my $bestE = $bestSDist;
	    my $offset = $flank + $innerFlank1 + $buff + ($end1 - $start1);
	    while (my $line2 = (<IN2>)){

		print "Candidate: $line2\n";
		!($line2 =~ /^#/m) or next;
		chomp $line2;
		my @col2 = split /\s+/, $line2  ;
		my $s = $col2[3];
		my $e = $col2[4];
		# check if breakpoints close enough to be considered
		print "$start1 $end1 $s\t$start2 $end2 $e\toffset=$offset flank=$flank bpPosFlank=$bpPosFlank\n";
		# 
		# make bpPosFlank the minimum of bpPosFlank and $innerFlank
		my $bpPosFlank1 = $bpPosFlank;
		my $bpPosFlank2 = $bpPosFlank;
		($bpPosFlank1 <= $innerFlank1) or ($bpPosFlank1 = $innerFlank1);
		($bpPosFlank2 <= $innerFlank2) or ($bpPosFlank2 = $innerFlank2);
		(($s < $flank + ($end1-$start1) + $bpPosFlank1) && ($s > $flank - $bpPosFlank) ) or next;
		(($e < $offset + $innerFlank2 + ($end2-$start2) + $bpPosFlank) && ($e > $offset + $innerFlank2 - $bpPosFlank2) ) or next;
		print "-> valid!\n";
		my $size = chomp($e) - chomp($s);
		my $sdist = $size - $expSize; #$buff + 2*$flank + 0.5 * ($end1-$start1) + 0.5* ($end2-$start2);
		if (abs($sdist) < $bestSDist)
		{
		    $bestSDist = $sdist;
		    $bestS = $s;
		    $bestE = $e;
		    $splitReads = $col2[5]; 
		
		}
		chomp($line);
		# get correct coordinates back
		if ($typeOfRef == 1)
		{
		    $newpos1=$bestS+$pos1a; 
		    $newpos2=$bestE+$pos2a-$len-$buff;
		}
		if ($typeOfRef == 2)
		{
		    $newpos1=$bestS+$pos1a; 
		    $newpos2=$pos2b-$bestE+$len+$buff;
		}
		if ($typeOfRef == 3)
		{
		    $newpos1=$pos1b-$bestS; 
		    $newpos2=$bestE+$pos2a-$len-$buff;
		}
		if ($typeOfRef == 4)
		{
		    $newpos1=$pos1b-$bestS; 
		    $newpos2=$pos2b-$bestE+$len+$buff;
		}
		
		$bestSDist = 2*$flank + $innerFlank1 + $innerFlank2 + $buff + ($end1-$start1) + ($end2-$start2);
		if ($bestE == $bestSDist)
		{
		    $bestE = 0;
		    $newpos1=0;
		    $newpos2=0;
		}
	    }
	    close IN2;
	}
	else
	{
	    print "WARNING: Unable to open $outDir/$sample.$ID.flanking$flank.del.out \n" ;
	}


	#print("echo \"$line\t$splitReads\t$newpos1\t$newpos2\" into $finalOut2");
	#system("echo \"$line\t$splitReads\t$newpos1\t$newpos2\" >> $finalOut2");
	# updating columns:
	print("echo \"$line\t$splitReads,$newpos1,$newpos2\" into $finalOut2");
	system("echo \"$line\t$splitReads,$newpos1,$newpos2\" >> $finalOut2"); 
    }
}


if ($step < 2)
{
    print $fh "\n# Finished $batchNum-1 | tee -a $logfile\n"; 
    close ($fh);
    if (not defined ($stop_flag))
    { # change $shortID to stable id splazerSbatches
	system("qsub -P compbio -o $outDir/$shortID.out.txt -e $outDir/$shortID.err.txt -N splazerSbatches -l h_rt=5:0:0 -l s_rt=5:0:0  -l h_vmem=16G $script");
    }
}


print ("\nResults in $finalOut\n\n");
if ($log ne "")
{
    my $cmd = "echo $log >> $outDir/log.txt";
    system($cmd);
}
