#!/usr/bin/perl
#Version 2.0

use strict;
use warnings;
use FileHandle;
use Getopt::Long ;
use File::Basename ;
use File::Path;
use Pod::Usage;
use Config::General;
use Data::Dumper;
use Bio::Range;

if (@ARGV == 0) {pod2usage(-verbose => 0);}
my $opt = {
'config_file|c' => undef,
'input_bed|i' => undef,
'output_dir|o' => undef,
'tumor|t' => undef,
'normal|n' => undef,
'wes|w' => undef,
'build|b' => undef,
'read_len|r' => undef
};

my $result = GetOptions($opt,
'config_file|c=s',
'input_bed|i=s',
'output_dir|o=s',
'tumor|t=s',
'normal|n=s',
'wes|w=s',
'build|b=s',
'read_len|r=i') || pod2usage(-verbose => 0);

my $config_file = $opt->{'config_file'};
unless (-e "$config_file")
{
	die "Config file $config_file does not exist\n";
}
my $conf = Config::General->new($config_file);
my %config = $conf->getall;

my $tools = "meta";
my $input_bed = $opt->{'input_bed'};
my $output_dir = $opt->{'output_dir'};
my $tumor = $opt->{'tumor'};
my $normal = $opt->{'normal'};
my $build = $opt->{'build'}; # adding build (GRCh37/GRCh38) as option
my $read_len = $opt->{'read_len'}; # adding read length as option for cnv pipeline

#Create temp dir
my $temp_dir = "$output_dir/$config{'general'}{'temp_dir'}";
mkpath("$temp_dir");

###Step1###
# Copy input bed file to output dir
my $new_bed_file_main = "$output_dir/$tumor--$normal.meta.merged.main.bed";
my $new_bed_file_supp = "$output_dir/$tumor--$normal.meta.merged.supplemental.bed";
my @cnv_tools;
if ($opt->{'wes'} eq 1)
{
	@cnv_tools = split(/,/,$config{'to_run'}{'tools_to_run_wes'});
}
elsif ($opt->{'wes'} eq 0)
{
	@cnv_tools = split(/,/,$config{'to_run'}{'tools_to_run'});
}
my $cnv_tool_tag = $cnv_tools[0];
my $cmd = "grep -v \"^#\" $input_bed | awk -v a=$tumor--$normal -v b=$cnv_tool_tag \'{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"b\"\t\"a}\' > $new_bed_file_main";
print "$cmd\n";
system("$cmd");
$cmd = "grep -v \"^#\" $input_bed | awk -v a=$tumor--$normal -v b=$cnv_tool_tag \'{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t[LOG2=\"\$5\"]\t\"b\"\t\"a}\' > $new_bed_file_supp";
print "$cmd\n";
system("$cmd");

###Step2###
#annotate with known variants in DGV, 1000G, Coriell, COSMIC, Cancer Gene Census, truth set (if applicable) - type independent overlap
annotate_with_databases(\%config, $tumor, $normal, $output_dir, $temp_dir, $build);	

###Step3###
#overlap with genes - Ensembl
annotate_with_genes(\%config, $tumor, $normal, $output_dir, $temp_dir, $build);

###Step4###
##annotate with sequence features
annotate_with_sequence_features(\%config, $tumor, $normal, $output_dir, $temp_dir, $build, $read_len); 

###Step5###
##annotate with focal (else are large-scale)
annotate_with_focal(\%config, $tumor, $normal, $output_dir, $temp_dir);

###Step6###
##annotate with cytoband chrband1-band2
annotate_with_cytoband(\%config, $tumor, $normal, $output_dir, $temp_dir, $build);


#################################################
#Subroutines start
#################################################

sub annotate_with_cytoband
{
    my %config = %{(shift)};
    my $tumor = shift;
    my $normal = shift;
    my $output_dir = shift;
    my $temp_dir = shift;
    my $build = shift;
    my $cmd;
    
    my $data_dir;
    my $human_cytoband;
    my $bedtools = $config{'general'}{'bedtools'};

    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$human_cytoband = "$data_dir/$config{'databases'}{'GRCh37'}{'human_cytoband'}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$human_cytoband = "$data_dir/$config{'databases'}{'GRCh38'}{'human_cytoband'}";
    }
    else {
	die "ERROR: CNV annotate cytoband -- build not recognized \n";
    }

    
    my $merged_anno_file_genes_main="$output_dir/$tumor--$normal.meta.merged.anno.genes.main.bed";
    my $merged_anno_file_genes_supp="$output_dir/$tumor--$normal.meta.merged.anno.genes.gFeatures.supplemental.bed";
    if ( -e "$merged_anno_file_genes_main" &&  -e "$merged_anno_file_genes_supp")
    {
        #temp files
	my $temp_anno_file_main="$temp_dir/$tumor--$normal.temp.cyto.main.bed";
	my $temp_anno_file_supp="$temp_dir/$tumor--$normal.temp.cyto.supplemental.bed";

	# overall adding +3 cols (+1 sample, +1 tool, +1 focal)
	# new for handling diff builds with chr prefix:
	if ($build eq "GRCh37") {
	    $cmd = "$bedtools intersect -a $merged_anno_file_genes_supp -b $human_cytoband -wo | sort -n -k14,14 -k15,15n -k16,16n";
	}
	elsif ($build eq "GRCh38") {
	    # cytoband file and merged anno files already sorted... should be in correct low-high order of cytobands
	    $cmd = "$bedtools intersect -a $merged_anno_file_genes_supp -b $human_cytoband -wo | awk -v OFS='\t' '{gsub(\"chr\",\"\",\$14)}1' | sort -n -k14,14 -k15,15n -k16,16n";
	}
	else {
	    die "ERROR: Check build... not supported in cytoband CNV annotation\n";
	}
       
	my $fh = new FileHandle;	
	my $fh_out = new FileHandle;
	my $fh_out2 = new FileHandle;
	$fh->open("$cmd|") || die "Cannot open file $cmd for reading\n";
        my %cyto;
	while(<$fh>)
	{
	    next if ($_ =~ /^\#/);
	    chomp;
	    my @tmp = split(/\t/, $_);
	    my $key = "$tmp[0].$tmp[1].$tmp[2]";
	    push (@{$cyto{$key} }, $tmp[16]); 
	}
	$fh->close();
	
        open file1, "$merged_anno_file_genes_main" or die "Cannot open file $merged_anno_file_genes_main for reading\n";
	open file_with, "$merged_anno_file_genes_supp" or die "Cannot open file $merged_anno_file_genes_supp for reading\n";
	$fh_out->open(">$temp_anno_file_main") || die "Cannot open file $temp_anno_file_main for writing\n";
	$fh_out2->open(">$temp_anno_file_supp") || die "Cannot open file $temp_anno_file_supp for writing\n";
	while (my $line=<file1>)
	{
	    my $lineWith=<file_with>;
	    chomp $line;
	    chomp $lineWith;
	    my @tmp = split(/\t/, $line);
	    my @tmp_supp = split(/\t/, $lineWith);
	    my $key = "$tmp[0].$tmp[1].$tmp[2]";
	    my $start_band = "$cyto{$key}[0]";
	    my $end_band = "$cyto{$key}[-1]";
	    if ($start_band eq $end_band)
	    {
		$tmp[9] = "$tmp[0]$start_band";
		$tmp_supp[13] = "$tmp[0]$start_band";
	    }
	    else
	    {
		$tmp[9] = "$tmp[0]$start_band-$end_band";
		$tmp_supp[13] = "$tmp[0]$start_band-$end_band";
	    }
	    print $fh_out join("\t", @tmp), "\n";
	    print $fh_out2 join("\t", @tmp_supp), "\n";
	}
	close file1;
	close file_with;
	$fh_out->close();
	$fh_out2->close();

	$cmd = "cp $temp_anno_file_main $merged_anno_file_genes_main";
	print "$cmd\n";
	system("$cmd");

	$cmd = "cp $temp_anno_file_supp $merged_anno_file_genes_supp";
	print "$cmd\n";
	system("$cmd");
    }
    else
    {
        die "Bed file $output_dir/$tumor--$normal.meta.merged.anno.genes.main.bed or ..meta.merged.anno.genes.gFeatures.supplemental.bed does not exist\n";
    }	
}

sub annotate_with_focal
{
    my %config = %{(shift)};
    my $tumor = shift;
    my $normal = shift;
    my $output_dir = shift;
    my $temp_dir = shift;

    my $merged_anno_file_genes_main="$output_dir/$tumor--$normal.meta.merged.anno.genes.main.bed";
    my $merged_anno_file_genes_supp="$output_dir/$tumor--$normal.meta.merged.anno.genes.gFeatures.supplemental.bed";
    if ( -e "$merged_anno_file_genes_main" && -e "$merged_anno_file_genes_supp")
    {
	#temp files
	my $temp_anno_file_main="$temp_dir/$tumor--$normal.temp.focal.main.bed";
	my $temp_anno_file_supp="$temp_dir/$tumor--$normal.temp.focal.supplemental.bed";

	my $fh_out_main = new FileHandle;
	my $fh_out_supp = new FileHandle;
	$fh_out_main->open(">$temp_anno_file_main") || die "Cannot open file $temp_anno_file_main for writing\n";
	$fh_out_supp->open(">$temp_anno_file_supp") || die "Cannot open file $temp_anno_file_supp for writing\n";
	open file1, "$merged_anno_file_genes_main" or die "Cannot open file $merged_anno_file_genes_main for reading\n";
	open file_with, "$merged_anno_file_genes_supp" or die "Cannot open file $merged_anno_file_genes_supp for reading\n";
	while (my $line=<file1>)
	{
	    my $lineWith=<file_with>;
	    chomp $line;
	    chomp $lineWith;
	    my @tmp = split(/\t/, $line);
	    my @tmp_supp = split(/\t/, $lineWith);
	    my $size = $tmp[2]-$tmp[1];
	    if ($size < 20000000)
	    {
		$tmp[8] = "yes";
		# supplemetal has additional 4 cols: LOG2, 3 seq feature columns
		$tmp_supp[12] = "yes";
	    }
	    else {
		$tmp[8] = "no";
		$tmp_supp[12] = "no";
	    }
	    print $fh_out_main join("\t", @tmp), "\n";
	    print $fh_out_supp join("\t", @tmp_supp), "\n";
        }
	$fh_out_main->close();
	$fh_out_supp->close();
	close file1;
	close file_with;

	$cmd = "cp $temp_anno_file_main $merged_anno_file_genes_main";
	print "$cmd\n";
        system("$cmd");
	$cmd = "cp $temp_anno_file_supp $merged_anno_file_genes_supp";
	print "$cmd\n";
	system("$cmd");
    }
    else
    {
	die "Bed file $output_dir/$tumor--$normal.meta.merged.anno.genes.main.bed or meta.merged.anno.genes.gFeatures.supplemental.bed does not exist\n";
    }
}

sub annotate_with_sequence_features
{
    my %config = %{(shift)};
    my $tumor = shift;
    my $normal = shift;
    my $output_dir = shift;
    my $temp_dir = shift;
    my $build = shift;
    my $read_len = shift;
    
    my $data_dir;
    my $seg_dups;
    my $simple_repeats;
    my $mappability;

    #Determine which mappability file to use
    #if ($read_len <= 51) {$read_len = 50;}
    #elsif ($read_len <= 79 and $read_len > 51) {$read_len = 75;}
    
    if ($read_len <= 112 and $read_len > 79) {$read_len = 100;}
    elsif ($read_len <= 131 and $read_len > 112) {$read_len = 125;}
    elsif ($read_len <= 151 and $read_len > 131) {$read_len = 151;}
    elsif ($read_len <= 251 and $read_len > 200) {$read_len = 250;}
    else {die "This is some new readlength: $read_len\n";}

    my $mappa = "mappability_" . $read_len;
    
    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$seg_dups = "$data_dir/$config{'databases'}{'GRCh37'}{'seg_dups'}";
	$simple_repeats = "$data_dir/$config{'databases'}{'GRCh37'}{'simple_repeats'}";
	$mappability = "$data_dir/$config{'databases'}{'GRCh37'}{$mappa}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$seg_dups = "$data_dir/$config{'databases'}{'GRCh38'}{'seg_dups'}";
	$simple_repeats = "$data_dir/$config{'databases'}{'GRCh38'}{'simple_repeats'}";
	$mappability = "$data_dir/$config{'databases'}{'GRCh38'}{$mappa}";
    }
    else {
	die "ERROR: CNV annotate seq features -- build not recognized\n";
    }
    
    my $flank = $config{'parameters'}{'annotate_flank'};
    my $annotate_flanking = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'annotate_flanking'}";

    # only annotating supplementary file with seq features
    my $merged_anno_file_genes="$output_dir/$tumor--$normal.meta.merged.anno.genes.supplemental.bed";
    if ( -e "$merged_anno_file_genes")
    {
	my $final_merged_anno_file_genes = "$output_dir/$tumor--$normal.meta.merged.anno.genes.gFeatures.supplemental.bed";

	#temp_files
	my $temp_anno_file="$temp_dir/$tumor--$normal.temp.next.bed";
        my $temp_interval_file="$temp_dir/$tumor--$normal.temp.bed";

        #annotate with mappability
	print "cp $merged_anno_file_genes $temp_anno_file\n";
        system("cp $merged_anno_file_genes $temp_anno_file");
        print "perl $annotate_flanking -i $temp_anno_file -o $final_merged_anno_file_genes -t $temp_interval_file -a $mappability -n \"ambig\" -f $flank\n";
   	system("perl $annotate_flanking -i $temp_anno_file -o $final_merged_anno_file_genes -t $temp_interval_file -a $mappability -n \"ambig\" -f $flank");


	#annotate with simple repeats
	print "cp $final_merged_anno_file_genes $temp_anno_file\n";
   	system("cp $final_merged_anno_file_genes $temp_anno_file");
        print "perl $annotate_flanking -i $temp_anno_file -o $final_merged_anno_file_genes -t $temp_interval_file -a $simple_repeats -n \"simRep\" -f $flank\n";
        system("perl $annotate_flanking -i $temp_anno_file -o $final_merged_anno_file_genes -t $temp_interval_file -a $simple_repeats -n \"simRep\" -f $flank");

	#annotate with seg dups
	print "cp $final_merged_anno_file_genes $temp_anno_file\n";
        system("cp $final_merged_anno_file_genes $temp_anno_file");
	print "perl $annotate_flanking -i $temp_anno_file -o $final_merged_anno_file_genes -t $temp_interval_file -a $seg_dups -n \"segDup\" -f $flank\n";
        system("perl $annotate_flanking -i $temp_anno_file -o $final_merged_anno_file_genes -t $temp_interval_file -a $seg_dups -n \"segDup\" -f $flank");

	}
    else
    {
    	die "Bed file $output_dir/$tumor--$normal.meta.merged.anno.genes.supplemental.bed does not exist\n";
    }
}

sub annotate_with_genes
{
    my %config = %{(shift)};
    my $tumor = shift;
    my $normal = shift;
    my $output_dir = shift;
    my $temp_dir = shift;
    # new data dir
    my $build = shift;
    
    my $bedtools = $config{'general'}{'bedtools'};
    my $data_dir;
    my $ensembl;
    
    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$ensembl = "$data_dir/$config{'databases'}{'GRCh37'}{'Ensembl'}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$ensembl = "$data_dir/$config{'databases'}{'GRCh38'}{'Ensembl'}";
    }
    else {
	die "ERROR: CNV gene annotation -- build not recognized \n";
    }


    my $merged_anno_file_main = "$output_dir/$tumor--$normal.meta.merged.anno.main.bed";
    my $merged_anno_file_supp = "$output_dir/$tumor--$normal.meta.merged.anno.supplemental.bed";
    if ( -e "$merged_anno_file_main" && -e "$merged_anno_file_supp")
    {
    	my $fh = new FileHandle;
						
	#genes
	my $merged_anno_file_genes_main="$output_dir/$tumor--$normal.meta.merged.anno.genes.main.bed";
	my $merged_anno_file_genes_supp="$output_dir/$tumor--$normal.meta.merged.anno.genes.supplemental.bed";
	my $genes_overlap_temp_main = "$temp_dir/genes.main.bed";
	my $genes_overlap_temp_supp = "$temp_dir/genes.supplemental.bed";
	my $genes_intergenic_temp_main = "$temp_dir/genes_intergenic.main.bed";
	my $genes_intergenic_temp_supp = "$temp_dir/genes_intergenic.supplemental.bed";
	print "Annotating $merged_anno_file_main with Ensembl genes...\n";
	#TODO
	system("$bedtools intersect -wao -a $merged_anno_file_main -b $ensembl > $genes_overlap_temp_main");
	system("$bedtools intersect -wao -a $merged_anno_file_supp -b $ensembl > $genes_overlap_temp_supp");
	
			
  	#no overlap
	#2       188421540       188422103       DEL     10      1       overlap=;known=DGV,inHouse      [PE=10,MAPQ=29,RC=53,DR=5,DV=17,RR=0,RV=0]      .       -1      -1      .       -1      .       .       .       .       .       .       .       .       0
	#overlap present
	#1       101880400       118268572       DEL     3       1       overlap=test_T_bdtn;gapknown=   [PE=3,MAPQ=37,RC=6500491,DR=18,DV=3,RR=31,RV=3] 1       104112025       104114008       +       ACTG1P4 104114008       104114008       1       104112025,      104114008,      -1,     -       -       1983

	my %gene_overlaps_main;
	my %gene_overlaps_supp;
	my $fh_out3 = new FileHandle;
	my $fh_out4 = new FileHandle;
        $fh_out3->open(">$genes_intergenic_temp_main") || die "Cannot open file $genes_intergenic_temp_main for writing\n";
	$fh_out4->open(">$genes_intergenic_temp_supp") || die "Cannot open file $genes_intergenic_temp_supp for writing\n";
	open file1, "$genes_overlap_temp_main" or die "Cannot open file $genes_overlap_temp_main for reading\n";
	open file_with, "$genes_overlap_temp_supp" or die "Cannot open file $genes_overlap_temp_supp for reading\n";
	while (my $line=<file1>)
	{
	    my $lineWith = <file_with>;
	    chomp $line;
	    chomp $lineWith;
	    my @tmp = split(/\t/, $line);
	    my @tmp_supp = split(/\t/, $lineWith);
	    my $key = "$tmp[0].$tmp[1].$tmp[2]";
	    my $contained = "";
	    my $disruptive_l = "";
	    my $disruptive_r = "";
	    my $intronic = "";
							
	    #no overlap, intergenic? write entries to temp file and run bedtools closest later
	    if ($tmp[-1] eq 0)
	    {
		my $tmp = join("\t", @tmp);
		print $fh_out3 "$tmp\n";
		$tmp = join("\t", @tmp_supp);
		print $fh_out4 "$tmp\n";
		next;
	    }
	    else
	    {#overlap is present
		#annotate the kind of overlap
		if ($tmp[0] eq $tmp[8]) #same chromosomes 
		{
		#1) gene is contained by variant
		if ($tmp[9] >= $tmp[1] and $tmp[10] <= $tmp[2])  
		{
		    $contained = "$tmp[12],";
		}
		#2) variant disrupts the same gene on one or both sides
		my $l_flag = 0;
		my $r_flag = 0;
									
		#1       101880400       118268572       DEL     3       1       overlap=test_T_bdtn;gapknown=   [PE=3,MAPQ=37,RC=6500491,DR=18,DV=3,RR=31,RV=3] 1       104112025       104114008       +       ACTG1P4 104114008       104114008       1       104112025,      104114008,      -1,     -       -       1983
		#if exon count is > 0
		#if ($tmp[15] > 0)
		#{
		#my @exon_starts = split(/\,/, $tmp[16]);
		#my @exon_ends = split(/\,/, $tmp[17]);
		#for (my $i=0; $i<=$#exon_starts; $i++)
                #{		
		
		if ($tmp[1] >= $tmp[9] and $tmp[1] <= $tmp[10]) 
		{
		    $l_flag = 1;
		    $disruptive_l = "$tmp[12],";
		}
		if ($tmp[2] >= $tmp[9] and $tmp[2] <= $tmp[10])
		{
		    $r_flag = 1;
		    $disruptive_r = "$tmp[12],";
		}
		#}
		#}

		#3 variant is contained in intronic region of gene
	        my $intronic_flag = 0;
		if ($tmp[19] ne "-" and $tmp[20] ne "-")
		{
		    my @intron_starts = split(/\,/, $tmp[19]);
		    my @intron_ends = split(/\,/, $tmp[20]);
        	    for (my $i=0; $i<=$#intron_starts; $i++)
            	    {
			if ($tmp[1] >= $intron_starts[$i] and $tmp[2] <= $intron_ends[$i])
                    	{
			    $intronic = "$tmp[12],";
			    $intronic_flag = 1;
                        }
                    }
		 }
		 #die "Not any of the categories, intronic, disruptive, contained etc... check it out\n";
	     }
	     else
	     {
		 die "Overlapping gene on different chromosome $tmp[8]. This could happen. Re-evaluate...\n";
	     }
	 }
	 if (defined($gene_overlaps_main{$key}))
	 {
	     my $tmp = join ("\t", @tmp);
	     $gene_overlaps_main{$key}->[0] = $tmp;
	     $gene_overlaps_main{$key}->[1] .= $contained;
	     $gene_overlaps_main{$key}->[2] .= $intronic;
	     $gene_overlaps_main{$key}->[3] .= $disruptive_l;
	     $gene_overlaps_main{$key}->[4] .= $disruptive_r;
         }
         else
         {
	     my $tmp = join ("\t", @tmp);
	     $gene_overlaps_main{$key}->[0] = $tmp;
	     $gene_overlaps_main{$key}->[1] = ";Contained=$contained";
	     $gene_overlaps_main{$key}->[2] = ";Intronic=$intronic";
	     $gene_overlaps_main{$key}->[3] = ";DisruptL=$disruptive_l";
	     $gene_overlaps_main{$key}->[4] = ";DisruptR=$disruptive_r";
         }

	 if (defined($gene_overlaps_supp{$key}))
	 {
	     my $tmp_supp = join ("\t", @tmp_supp);
	     $gene_overlaps_supp{$key}->[0] = $tmp_supp;
	     $gene_overlaps_supp{$key}->[1] .= $contained;
	     $gene_overlaps_supp{$key}->[2] .= $intronic;
	     $gene_overlaps_supp{$key}->[3] .= $disruptive_l;
	     $gene_overlaps_supp{$key}->[4] .= $disruptive_r;
	 }
	 else
	 {
	     my $tmp_supp = join ("\t", @tmp_supp);
	     $gene_overlaps_supp{$key}->[0] = $tmp_supp;
	     $gene_overlaps_supp{$key}->[1] = ";Contained=$contained";
	     $gene_overlaps_supp{$key}->[2] = ";Intronic=$intronic";
	     $gene_overlaps_supp{$key}->[3] = ";DisruptL=$disruptive_l";
	     $gene_overlaps_supp{$key}->[4] = ";DisruptR=$disruptive_r";
	 }
	   
    }
    
    close file1;
    close file_with;
    $fh_out3->close();
    $fh_out4->close();

    my $temp_genes_next_main = "$temp_dir/genes.next.main.bed";
    my $temp_genes_next_supp = "$temp_dir/genes.next.supplemental.bed";
    $fh->open(">$temp_genes_next_main") || die "Cannot open file $temp_genes_next_main for writing\n";
    my $fh2 = new FileHandle;
    $fh2->open(">$temp_genes_next_supp") || die "Cannot open file $temp_genes_next_supp for writing\n";
    foreach my $key (keys %gene_overlaps_main)
    {
	my @temp = split(/\t/, $gene_overlaps_main{$key}->[0]);
	for (my $i = 1; $i <= 4; $i++)
	{
	    $gene_overlaps_main{$key}->[$i] =~ s/,$//;
	}
	# get rid of contained and intronic in main file
	my $new_temp7 = "$temp[7]$gene_overlaps_main{$key}->[3]$gene_overlaps_main{$key}->[4]";  
        print $fh "$temp[0]\t$temp[1]\t$temp[2]\t$temp[3]\t$temp[4]\t$temp[5]\t$temp[6]\t$new_temp7\n";

	@temp = split(/\t/, $gene_overlaps_supp{$key}->[0]);
	for (my $i = 1; $i <= 4; $i++)
	{
	    $gene_overlaps_supp{$key}->[$i] =~ s/,$//;
	}
	my $new_temp8 = "$temp[8]$gene_overlaps_supp{$key}->[1]$gene_overlaps_supp{$key}->[2]$gene_overlaps_supp{$key}->[3]$gene_overlaps_supp{$key}->[4]";
	print $fh2 "$temp[0]\t$temp[1]\t$temp[2]\t$temp[3]\t$temp[4]\t$temp[5]\t$temp[6]\t$temp[7]\t$new_temp8\n";
	
    }
    $fh->close();
    $fh2->close();
			
    #intergenic
    #1       101880400       118268572       DEL     3       1       overlap=test_T_bdtn;gapknown=   [PE=3,MAPQ=37,RC=6500491,DR=18,DV=3,RR=31,RV=3] 1       101806424       101806451       -       RNU6-31P        101806451       101806451       1       101806424,      101806451,      -1,     -       -       73950

	# NEW: check if there are any intergenic events by making sure intergenic file is not empty:
	if (-s $genes_intergenic_temp_main) { 
	    my $cmd = "$bedtools closest -d -io -t first -a $genes_intergenic_temp_main -b $ensembl | awk '{if(\$NF <= 20000) {print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\";DisruptL=;DisruptR=;Intergenic;Closest=\"\$27} else {print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\";DisruptL=;DisruptR=;Intergenic;Closest=\"}}'"; 
	    system("$cmd >> $temp_genes_next_main");
	}
	else { 
	    print "WARNING: $genes_intergenic_temp_main is empty -- No closest genes \n"; 
	}

	# new sorting based on build:
	if ($build eq "GRCh37") {
	    system("sort -n -k 1,1 -k 2,2n -k 3,3n $temp_genes_next_main > $merged_anno_file_genes_main");
	}
	elsif ($build eq "GRCh38") {
	    system("sed 's/^chr//' $temp_genes_next_main | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $merged_anno_file_genes_main");
	}
	else {
	    die "ERROR: No build found when sorting CNV gene annotation files\n";
	}
	
	    
	if (-s $genes_intergenic_temp_supp) {
	    $cmd = "$bedtools closest -d -io -t first -a $genes_intergenic_temp_supp -b $ensembl | awk '{if(\$NF <= 20000) {print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\";Contained=;Intronic=;DisruptL=;DisruptR=;Intergenic;Closest=\"\$28} else {print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\";Contained=;Intronic=;DisruptL=;DisruptR=;Intergenic;Closest=\"}}'";
	    system("$cmd >> $temp_genes_next_supp");
	}
	else { 
	    print "WARNING: $genes_intergenic_temp_supp is empty -- No closest genes \n"; 
	}

	# new sorting based on build:
	if ($build eq "GRCh37") {
	    system("sort -n -k 1,1 -k 2,2n -k 3,3n $temp_genes_next_supp > $merged_anno_file_genes_supp");
	}
	elsif ($build eq "GRCh38") {
	    system("sed 's/^chr//' $temp_genes_next_supp | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $merged_anno_file_genes_supp");
	}
	else {
	    die "ERROR: No build found when sorting CNV gene annotation files\n";
	}
   }
    else
    {
    	die "Bed file $output_dir/$tumor--$normal.meta.merged.anno.main.bed or .meta.merged.anno.supplemental.bed does not exist\n";
    }
}

sub annotate_with_databases
{
    my %config = %{(shift)};
    my $tumor = shift;
    my $normal = shift;
    my $output_dir = shift;
    my $temp_dir = shift;
    # new data dir
    my $build = shift;
    my $cancer_census;
    my $data_dir;
    my $DGV;
    my $thouG;
    my $cosmic;
    
    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$cancer_census = "$data_dir/$config{'databases'}{'GRCh37'}{'cancer_census'}";
	$DGV = "$data_dir/$config{'databases'}{'GRCh37'}{'DGV'}";
	$thouG = "$data_dir/$config{'databases'}{'GRCh37'}{'1000G'}";
	$cosmic = "$data_dir/$config{'databases'}{'GRCh37'}{'cosmic'}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$cancer_census = "$data_dir/$config{'databases'}{'GRCh38'}{'cancer_census'}";
	$DGV = "$data_dir/$config{'databases'}{'GRCh38'}{'DGV'}";
	$thouG = "$data_dir/$config{'databases'}{'GRCh38'}{'1000G'}";
	$cosmic= "$data_dir/$config{'databases'}{'GRCh38'}{'cosmic'}";
    }
    else {
	die "ERROR: Build and/or data directory path not found\n";
    }
    
    my $bedtools = $config{'general'}{'bedtools'};
    my $bed;

    my $overlap_1000G = $config{'parameters'}{'overlap_1000G'};
    my $overlap_dgv = $config{'parameters'}{'overlap_DGV'};
    my $overlap_cosmic = $config{'parameters'}{'overlap_cosmic'};
    #my $overlap_coriell = $config{'parameters'}{'overlap_Coriell'};
    my $overlap_truth = $config{'parameters'}{'overlap_truth'};

    my $current_tag;

    my $merged_file_main = "$output_dir/$tumor--$normal.meta.merged.main.bed";
    my $merged_file_supp = "$output_dir/$tumor--$normal.meta.merged.supplemental.bed";
    if (-e "$merged_file_main" && -e "$merged_file_supp")
    {
	my %hash_overlaps_main;
	my %hash_overlaps_supp;
        my $fh = new FileHandle;
	my $fh2 = new FileHandle;
        open file1, "$merged_file_main" || die "Cannot open file $merged_file_main for reading\n";
	open file_with, "$merged_file_supp" || die "Cannot open file $merged_file_supp for reading\n";
        while (my $line=<file1>)
	{
	    my $lineWith = <file_with>;
	    chomp $line;
	    chomp $lineWith;
            my @tmp = split(/\t/, $line);
	    my @tmp_supp = split(/\t/, $lineWith);
	    my $key = "$tmp[0].$tmp[1].$tmp[2]";
    	    for (my $i=0; $i<=$#tmp; $i++)
            {
		$hash_overlaps_main{$key}->[$i] = $tmp[$i];
            }
	    for (my $i=0; $i<=$#tmp_supp; $i++)
	    {
		$hash_overlaps_supp{$key}->[$i] = $tmp_supp[$i];
	    }
	}
        close file1;
	close file_with;	

	foreach my $key (keys %hash_overlaps_main)
	{
	    $hash_overlaps_main{$key}->[7] = "known=";
	    $hash_overlaps_supp{$key}->[8] = "known=";
        }

	my $with="$temp_dir/tmp.with.bed";	

	#Annotate with DGV
	print "Annotating $merged_file_main with DGV...\n";
	
	system("$bedtools intersect -u -r -f $overlap_dgv -a $merged_file_main -b $DGV > $with");
	$current_tag = "DGV";
	print "with DGV: ".`wc -l $with`;	

	$fh->open("$with") || die "Cannot open file $with for reading\n";
	while (<$fh>)
	{
	    next if ($_ =~ /^#/);
	    chomp;
            my @tmp = split(/\t/, $_);
            my $key = "$tmp[0].$tmp[1].$tmp[2]";
            $hash_overlaps_main{$key}->[7] .= "$current_tag,";
	    $hash_overlaps_supp{$key}->[8] .= "$current_tag,";
	}
	$fh->close();

	#Annotate with Coriell
	#print "Annotating $merged_file_main with Coriell...\n";

        #system("$bedtools intersect -u -r -f $overlap_coriell -a $merged_file_main -b $coriell > $with");
        #$current_tag = "Coriell";
        #print "with Coriell: ".`wc -l $with`;

        #$fh->open("$with") || die "Cannot open file $with for reading\n";
        #while (<$fh>)
        #{
	 #   next if ($_ =~ /^#/);
         #   chomp;
         #   my @tmp = split(/\t/, $_);
         #   my $key = "$tmp[0].$tmp[1].$tmp[2]";
         #   $hash_overlaps_main{$key}->[7] .= "$current_tag,";
	 #   $hash_overlaps_supp{$key}->[8] .= "$current_tag,";
	 #   #$hash_overlaps{$key}->[6] .= "$current_tag,";
        #}
        #$fh->close();						

        #Annotate with 1000G
        print "Annotating $merged_file_main with 1000 Genomes...\n";

	system("$bedtools intersect -u -r -f $overlap_1000G -a $merged_file_main -b $thouG > $with");  
        $current_tag = "1000G";
        print "with 1000G: ".`wc -l $with`;

        $fh->open("$with") || die "Cannot open file $with for reading\n";
        while (<$fh>)
        {
	    next if ($_ =~ /^#/);
            chomp;
            my @tmp = split(/\t/, $_);
            my $key = "$tmp[0].$tmp[1].$tmp[2]";
            $hash_overlaps_main{$key}->[7] .= "$current_tag,";
	    $hash_overlaps_supp{$key}->[8] .= "$current_tag,";
	}
	$fh->close();

	if ($config{'flags'}{'do_truth'} eq "1")
        {
            #Annotate with truth set
	    print "Annotating $merged_file_main with truth set...\n";

            $bed = "truth";
	    my $truth_set;
	    if ($build eq "GRCh37") {
		$truth_set = "$config{'databases'}{'GRCh37'}{$bed}";
	    }
	    elsif ($build eq "GRCh38") {
		$truth_set = "$config{'databases'}{'GRCh38'}{$bed}";
	    }
	    else {
		die "ERROR: truth file not found\n";
	    }
	    
	    system("$bedtools intersect -u -r -f $overlap_truth -a $merged_file_main -b $truth_set > $with");
            $current_tag = "truth";
            print "with truth: ".`wc -l $with`;

	    $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
	        next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
                my $key = "$tmp[0].$tmp[1].$tmp[2]";
              	$hash_overlaps_main{$key}->[7] .= "$current_tag";
		$hash_overlaps_supp{$key}->[8] .= "$current_tag";
            }
            $fh->close();
	}

	#Individual categories start now .... demarcate by semi-colon before that
	foreach my $key (sort keys %hash_overlaps_main)
        {
	    $hash_overlaps_main{$key}->[7] =~ s/,+$//;
	    $hash_overlaps_supp{$key}->[8] =~ s/,+$//;
	}

	#Annotate with COSMIC
	print "Annotating $merged_file_main with COSMIC...\n";
						
	system("$bedtools intersect -wo -r -f $overlap_cosmic -a $merged_file_main -b $cosmic > $with"); 	
	$current_tag = "COSMIC";
        print "with COSMIC: ".`wc -l $with`;

	$fh->open("$with") || die "Cannot open file $with for reading\n";
	my %temp_hash;
        while (<$fh>)
        {
    	    next if ($_ =~ /^#/);
            chomp;
            my @tmp = split(/\t/, $_);
            my $key = "$tmp[0].$tmp[1].$tmp[2]";
	    if (not defined $temp_hash{$key})
	    {
		# NEW: keeping COSMIC annotation consistent with SV COSMIC annotation
		$hash_overlaps_main{$key}->[7] .= ";$current_tag";
		$hash_overlaps_supp{$key}->[8] .= ";$current_tag";
		$temp_hash{$key} = 1;
	    }
        }
        $fh->close();
	undef %temp_hash;
							
	foreach my $key (sort keys %hash_overlaps_main)
	{
	    $hash_overlaps_main{$key}->[7] =~ s/,+$//;
	    $hash_overlaps_supp{$key}->[8] =~ s/,+$//;
        }

	#Annotate with Cancer Census, just like ensembl
        print "Annotating $merged_file_main with Cancer Census...\n";

	system("$bedtools intersect -wo -a $merged_file_main -b $cancer_census > $with");
        $current_tag = "Cancer_census";
        print "with Cancer Census: ".`wc -l $with`;

        $fh->open("$with") || die "Cannot open file $with for reading\n";
        while (<$fh>)
        {
	    next if ($_ =~ /^#/);
	    chomp;
	    my @tmp = split(/\t/, $_);
	    my $key = "$tmp[0].$tmp[1].$tmp[2]";
	    if (not defined $temp_hash{$key})
	    {
		$hash_overlaps_main{$key}->[7] .= ";$current_tag=$tmp[-3],";
		$hash_overlaps_supp{$key}->[8] .= ";$current_tag=$tmp[-3],";
		$temp_hash{$key} = 1;
	    }
	    else
	    {
		if ($hash_overlaps_main{$key}->[7] !~ /\Q$tmp[-3]\E/) 
		{
		    $hash_overlaps_main{$key}->[7] .= "$tmp[-3],"; 
		}
		if ($hash_overlaps_supp{$key}->[8] !~ /\Q$tmp[-3]\E/) 
		{
		    $hash_overlaps_supp{$key}->[8] .= "$tmp[-3],";
		}
	    }
        }
        $fh->close();
	undef %temp_hash;

	my $merged_anno_file_main = "$output_dir/$tumor--$normal.meta.merged.anno.main.bed";
        $fh->open(">$merged_anno_file_main") || die "Cannot open file $merged_anno_file_main for writing\n";
	my $merged_anno_file_supp = "$output_dir/$tumor--$normal.meta.merged.anno.supplemental.bed";
	$fh2->open(">$merged_anno_file_supp") || die "Cannot open file $merged_anno_file_supp for writing\n";
        foreach my $key (sort keys %hash_overlaps_main)
        {
	    $hash_overlaps_main{$key}->[7] =~ s/,+$//;
	    $hash_overlaps_main{$key}->[7] =~ s/;$//;
	    $hash_overlaps_supp{$key}->[8] =~ s/,+$//;
	    $hash_overlaps_supp{$key}->[8] =~ s/;$//;
	    print $fh "$hash_overlaps_main{$key}->[0]\t$hash_overlaps_main{$key}->[1]\t$hash_overlaps_main{$key}->[2]\t$hash_overlaps_main{$key}->[3]\t$hash_overlaps_main{$key}->[4]\t$hash_overlaps_main{$key}->[5]\t$hash_overlaps_main{$key}->[6]\t$hash_overlaps_main{$key}->[7]\n";
	    print $fh2 "$hash_overlaps_supp{$key}->[0]\t$hash_overlaps_supp{$key}->[1]\t$hash_overlaps_supp{$key}->[2]\t$hash_overlaps_supp{$key}->[3]\t$hash_overlaps_supp{$key}->[4]\t$hash_overlaps_supp{$key}->[5]\t$hash_overlaps_supp{$key}->[6]\t$hash_overlaps_supp{$key}->[7]\t$hash_overlaps_supp{$key}->[8]\n";
        }
	$fh->close();
	$fh2->close();
    }
    else
    {
    	die "Bed file $output_dir/$tumor--$normal.meta.merged.main.bed or meta.merged.supplemental.bed\n";
    }
}

=head1 NAME

cnv_annotation.pl - Annotate CNV bed file, could be from any CNV caller

=head1 SYNOPSIS

B<cnv_annotation.pl> <-c|--config_file> <-i|--input_bed> <-o|--output_dir> <-t|tumor> <-n|--normal> <-w|--wes> <-b|--build>
