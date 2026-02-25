#!/usr/bin/perl
#Version 2.0

use strict;
use warnings;
use FileHandle;
use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path;
use Pod::Usage;
use Config::General;
#use Switch;
use feature "switch"; # new for given/when statements
no warnings 'experimental::smartmatch';
use Data::Dumper;
use Bio::Range;


if (@ARGV == 0) {pod2usage(-verbose => 0);}
my $opt = {
'config_file|c' => undef,
'annotation_pipeline_dir|a' => undef,
'project_dir|p' => undef,
'output_dir|o' => undef,
'read_len|r' => undef,
'tn_file|n' => undef,
'build|b' => undef,
'wes|w' => undef,
'truth_bedpe|t' => undef,
'stop_flag|s' => undef
};

my $result = GetOptions($opt,
'config_file|c=s',
'annotation_pipeline_dir|a:s',
'project_dir|p:s',
'output_dir|o:s',
'read_len|r:i',
'tn_file|n:s',
'build|b:s',
'wes|w',
'truth_bedpe|t:s',
'stop_flag|s') || pod2usage(-verbose => 0);

my $config_file = $opt->{'config_file'};
unless (-e "$config_file")
{
	die "Config file $config_file does not exist\n";
}
my $conf = Config::General->new($config_file);
my %config = $conf->getall;

#Check if user has provided argument values on commandline
my ($annotation_pipeline_dir, $project_dir, $output_dir, $read_len, $tn_file, $build, $truth_flag) = check_input($opt, \%config);

print "$build\n\n"; # check

# new output_dir can be any unique SVAnnotation name 
# files will be copied over to Somatic_analysis/$tumor--$normal
mkpath("$output_dir");

#If truth flag is 1 then set truth bedpe variable;
my $truth_bedpe;
if ($truth_flag eq "1")
{
	$truth_bedpe = $opt->{'truth_bedpe'};
}
else
{
	$truth_bedpe = "";
}

#Create temp dir
my $temp_dir = "$output_dir/$config{'general'}{'temp_dir'}";
mkpath("$temp_dir");

#Create nbicseq directory
my $cnv_dir = "$output_dir/$config{'general'}{'cnv_dir'}";
mkpath("$cnv_dir");

#Get tumor-normal pairs info from metadata/tumor_normal_pairs.txt
my @sample_pairings;

if (-e "$tn_file")
{#file exists, get tumor-normal pairs
    my $sample_pairings_ref = GetSampleInfo("$tn_file");
    @sample_pairings = @{$sample_pairings_ref};
}
else
{
    die "Specify tumor-normal\n";
}

if (defined($opt->{'wes'}))
{
    ###Step0 for WES###
    setup_dir_and_copy_bed_WES(\%config, \@sample_pairings, $project_dir, $output_dir, $cnv_dir, $temp_dir, $build);
}
else
{
    ###Step0### - Universal for all samples including union
    #Create per sample per tool bedpe file and place in annotation dir and then create merged - self-merging not done anymore
    setup_dir_and_copy_bed(\%config, \@sample_pairings, $project_dir, $output_dir, $cnv_dir, $temp_dir);
}

my $tools = "meta";
#TODO - sort all output files
foreach my $pair (@sample_pairings)
{
    my @curr_pair = split(/--/,$pair);
    my $tumor = $curr_pair[0];
    my $normal = $curr_pair[1];
    
    if (defined($opt->{'wes'})) #Exome only
    {
        my $sample_id = $pair;
	my $output_dir_cnv_sample = "$cnv_dir/$sample_id";
	my $wes = 1;

	my $temp_dir_sample_id = "$temp_dir/$sample_id";
	mkpath("$temp_dir_sample_id");

	###Step1###
	# run CNV annotation
	run_cnv_annotation(\%config, $output_dir_cnv_sample, $tumor, $normal, $wes, $build, $read_len);
	
	###Step2###
	#Focal, largescale events from nbicseq and then cBio format per-gene log2
	focal_largescale_gene_log2(\%config, $output_dir_cnv_sample, $tumor, $normal, $temp_dir_sample_id, $build);
    }
    else
    {
	my $sample_id = $pair;
	my $output_dir_cnv_sample = "$cnv_dir/$sample_id";
	my $temp_dir_sample_id = "$temp_dir/$sample_id";
        mkpath("$temp_dir_sample_id");

	###Step2###
	# run CNV annotation
	my $wes = 0;
	run_cnv_annotation(\%config, $output_dir_cnv_sample, $tumor, $normal, $wes, $build, $read_len);

	my $output_dir_sample = "$output_dir/$sample_id";
	###Step3###
	## annotate each merged file with variants (same orientation) found by other tools
	create_merged_files_union(\%config, $tools, $project_dir, $output_dir_sample, $sample_id, $temp_dir_sample_id, $build);

	###Step4###
	#annotate each merged, overlapped file with known variants in DGV, 1000G, Coriell, GAP, InHouse database, truth set (if applicable)
	annotate_merged_with_databases(\%config, $tools, $project_dir, $output_dir_sample, $sample_id, $temp_dir_sample_id, $truth_bedpe, $build);	

	###Step5###
	#overlap with genes, find candidate genefusions
	annotate_merged_with_genes_and_genefusions(\%config, $tools, $project_dir, $output_dir_sample, $sample_id, $temp_dir_sample_id, $build);

	###Step6###
	##annotate with sequence features
	annotate_merged_with_sequence_features(\%config, $tools, $project_dir, $output_dir_sample, $sample_id, $read_len, $temp_dir_sample_id, $build);

	###Step7###
	# Annotate with cnv change point, nbicseq at the moment
	annotate_merged_with_cnv_changepoint(\%config, $tools, $project_dir, $output_dir_sample, $output_dir_cnv_sample, $sample_id, $temp_dir_sample_id, $build);			

	if (not defined($opt->{'stop_flag'}))
	{
	    ###Step8###
	    # Run splazerS for additional split-read checking
	    run_splazerS_and_filter(\%config, $tools, $project_dir, $output_dir_sample, $tumor, $sample_id, $read_len, $temp_dir_sample_id, $build); 
	}
	###Step9###
	#Focal, largescale events from nbicseq and then cBio format per-gene log2
	focal_largescale_gene_log2(\%config, $output_dir_cnv_sample, $tumor, $normal, $temp_dir_sample_id, $build); 
    }
}	

###Step10###
#Move files to final location. Post-processing will start from there.
my $wes = 0;
if (defined($opt->{'wes'}))
{
	$wes = 1;
}

if (not defined($opt->{'stop_flag'}))
{
	copy_files_to_final_location(\%config, $project_dir, $output_dir, $tn_file, $wes);

	# at the end, move sv annotation directory to tmp folder for deletion
	my $anno_dir_name = basename($output_dir);
        if (!-d "$project_dir/compbio/tmp/$anno_dir_name") {
	    mkpath("$project_dir/compbio/tmp/$anno_dir_name");
	}
	my $cmd="mv $output_dir/* $project_dir/compbio/tmp/$anno_dir_name";
	system($cmd);
	$cmd="rmdir $output_dir";
	system($cmd);
 
}

#################################################
#Subroutines start
#################################################

sub setup_dir_and_copy_bed_WES
{
    my %config = %{(shift)};
    my @sample_pairings = @{+shift};
    my $project_dir = shift;
    my $output_dir = shift;
    my $cnv_dir = shift;
    my $temp_dir = shift;
    my $build = shift;
    
    my $sample_id;
    my $cmd;
    my $normal;
    my @tools = split(/,/,$config{'to_run'}{'tools_to_run_wes'});
    my $bedtools = $config{'general'}{'bedtools'};

    my %per_sample;
    my %f_per_sample;

    #Per sample
    foreach my $i (@sample_pairings)
    {
	mkpath("$cnv_dir/$i");
	mkpath("$cnv_dir/$i/bed");
	mkpath("$cnv_dir/$i/qc");
	
    }

    foreach  my $pair (@sample_pairings)
    {#for each sample
	my @curr_pair = split(/--/,$pair);
	my $tumor = $curr_pair[0];
	my $normal = $curr_pair[1];
	$sample_id = $pair;
	    
	# new directory structure
	#my $input_dir ="$project_dir/Somatic_analysis/$sample_id/";
	 
	my $input_dir;
	if ("$config{'general'}{'somatic_analysis_dir'}" ne "") {
	    my $input_dir_custom = "$project_dir/$config{'general'}{'somatic_analysis_dir'}/Somatic_analysis/$sample_id/";
	    if ( -e $input_dir_custom) {
		$input_dir = $input_dir_custom;
		print "Choosing custom Somatic analysis directory... $input_dir \n";
	    }
	    else {
		die "Can't find custom Somatic analysis directory \n";
	    }
	}
	else {
	    if ( -e "$project_dir/Somatic_analysis/$sample_id/" ) {
		$input_dir = "$project_dir/Somatic_analysis/$sample_id/";
		print "Choosing ER Somatic analysis directory... \n";
	    }
	    elsif ( -e "$project_dir/compbio/Somatic_analysis/$sample_id/" ) {
		$input_dir = "$project_dir/compbio/Somatic_analysis/$sample_id/";
		print "Choosing kancero (compbio) Somatic analysis directory... \n";
	    }
	    else {
		die "Can't find Somatic analysis directory \n";
	    }
	}
	
   
        foreach (@tools)
	{#for each tool
                #Creating individual tool bedpe files and then merged files 
		    #when('excavator') {
		    #Converting to bed file instead of bedpe for all further annotation with CNVs
                	#my $cmd;
			#my $input_file = "$project_dir/Sample_$tumor/analysis/cnv/excavator2-v1.1.2/$tumor--$normal/Results/$tumor/$config{'to_run'}{'file_names'}{$tool}$tumor.txt";
			#my $final_segmentation = "$project_dir/Sample_$tumor/analysis/cnv/excavator2-v1.1.2/$tumor--$normal/Results/$tumor/$tumor--$normal.cnv.$tool.v1.1.2.txt";
			#my $final_segmentation_plot = "$project_dir/Sample_$tumor/analysis/cnv/excavator2-v1.1.2/$tumor--$normal/Results/$tumor/$tumor--$normal.cnv.$tool.v1.1.2.png";
			#my $bed_file = "$cnv_dir/$sample_id/bed/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.bed";
			#if (-e $input_file)
			#{
			#    my $conv_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'input_to_bed'}{'excavator'}";
			#    $cmd = "perl $conv_script -sv $input_file -output_bed $final_segmentation";
			#    system($cmd);

			#    $cmd = "cp $final_segmentation $bed_file";
			#    system($cmd);

			    #Plot final segmentation
			#    my $segmentation_plot_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'cnv_segmentation'}";
			#    $cmd = "sh $segmentation_plot_script $final_segmentation $sample_id $final_segmentation_plot";
			#    system($cmd);
			#}
			#else {die "File $input_file does not exist\n";}
		    #}
	    when('facets') {
	    #Converting to bed file instead of bedpe for all further annotation with CNVs
		my $cmd;
		my $tool = "facets";
		my $input_file = "$input_dir/$config{'to_run'}{'dir_names'}{$tool}/$sample_id.$config{'to_run'}{'file_names'}{$tool}";
		my $bed_file = "$cnv_dir/$sample_id/bed/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.bed";
		if (-e $input_file)
		{
		    my $conv_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'input_to_bed'}{'facets'}";
		    $cmd = "perl $conv_script -sv $input_file -output_bed $bed_file --build $build";
		    system($cmd);
		}
		else {die "File $input_file does not exist\n";}
	    }
	    default {
                print "Tool $_ does not exist\n";
	    }
        }
    }
}

sub run_cnv_annotation
{
	my %config = %{(shift)};
	my $output_dir_cnv_sample = shift;
	my $tumor = shift;
	my $normal = shift;
	my $wes = shift;
	my $build = shift;
	my $read_len = shift;

	my $script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'cnv_annotation'}";
	my $cnv_config = "$config{'general'}{'config_file_cnv'}";
	unless (-e "$cnv_config")
	{
	    die "Config file $cnv_config does not exist\n";
	}

	my $conf = Config::General->new($cnv_config);
	my %cnv_config = $conf->getall;
	my $tool;
	if ($wes == 0)
	{
	    $tool = $cnv_config{'to_run'}{'tools_to_run'};
	}
	elsif ($wes == 1)
	{
	    $tool = $cnv_config{'to_run'}{'tools_to_run_wes'};
	}

	my $inp_bed = "$output_dir_cnv_sample/bed/$tumor--$normal.$tool.bed";

	my $cmd = "perl $script -c $cnv_config -i $inp_bed -o $output_dir_cnv_sample -t $tumor -n $normal -w $wes -b $build -r $read_len";
	print "$cmd\n";
	system("$cmd\n");
}

sub focal_largescale_gene_log2
{
    my %config = %{(shift)};
    my $output_dir_cnv_sample = shift;
    my $tumor = shift;
    my $normal = shift;
    my $temp_dir = shift;
    my $build = shift;

    my $bedtools = "$config{'general'}{'bedtools'}";
    my $data_dir;
    my $ensembl;
    my $human_cytoband;
    
    # new -- determining files based on build
    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$ensembl = "$data_dir/$config{'databases'}{'GRCh37'}{'Ensembl_short'}";
	$human_cytoband = "$data_dir/$config{'databases'}{'GRCh37'}{'human_cytoband'}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$ensembl = "$data_dir/$config{'databases'}{'GRCh38'}{'Ensembl_short'}";
	$human_cytoband = "$data_dir/$config{'databases'}{'GRCh38'}{'human_cytoband'}";
    }
    else {
	die "ERROR: SV annotate focal largescale gene log2 -- Build not recognized\n";
    }
    
    my $inp_bed = "$output_dir_cnv_sample/$tumor--$normal.meta.merged.anno.genes.main.bed";

    #Make gene log2 files
    my $script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'gene_centric_cnv'}";
    my $cmd = "sh $script $inp_bed $tumor $normal $bedtools $ensembl $human_cytoband $output_dir_cnv_sample $temp_dir $build";
    print "$cmd\n";
    system($cmd);
}

sub copy_files_to_final_location
{
	my %config = %{(shift)};
	my $project_dir = shift;
	my $sv_anno_dir = shift;
	my $tn_file = shift;
	my $wes = shift;

	#my $final_project_dir = "$project_dir/$config{'general'}{'final_project_dir'}";
	my $somatic_analysis_dir;
	if ( "$config{'general'}{'somatic_analysis_dir'}" ne "" ) {
	    my $somatic_analysis_dir_custom = "$project_dir/$config{'general'}{'somatic_analysis_dir'}/Somatic_analysis/";
	    if ( -e $somatic_analysis_dir_custom ) {
		$somatic_analysis_dir = $somatic_analysis_dir_custom;
		print "Choosing custom Somatic analysis directory... $somatic_analysis_dir \n";
	    }
	    else {
		die "Can't find custom Somatic analysis directory \n";
	    }
	}
	else {
	    if ( -e "$project_dir/Somatic_analysis/" ) {
		$somatic_analysis_dir = "$project_dir/Somatic_analysis/";
		print "Choosing ER Somatic analysis directory... \n";
	    }
	    elsif ( -e "$project_dir/compbio/Somatic_analysis/" ) {
		$somatic_analysis_dir = "$project_dir/compbio/Somatic_analysis/";
		print "Choosing kancero (compbio) Somatic analysis directory... \n";
	    }
	    else {
		die "Can't find Somatic analysis directory \n";
	    }
	}
	
	my $copy_files_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'copy_files_to_final_loc'}";

	my $cnv_tool;
	my $cnv_dir;
	if ( $wes == 1 ) {
	    $cnv_tool = "$config{'to_run'}{'tools_to_run_wes'}";
	    $cnv_dir = "$config{'to_run'}{'dir_names'}{'cnv_log2_dir_exome'}";
	}
	else {
	    $cnv_tool = "$config{'to_run'}{'tools_to_run_wgs_cnv'}";
	    $cnv_dir = "$config{'to_run'}{'dir_names'}{'cnv_log2_dir_wgs'}";
	}

	my $cnv_main = "$config{'headers'}{'cnv_main'}";
	my $cnv_supp = "$config{'headers'}{'cnv_supp'}";
	my $sv_main = "$config{'headers'}{'sv_main'}";
	my $sv_supp = "$config{'headers'}{'sv_supp'}";
	
	my $cmd = "sh $copy_files_script $somatic_analysis_dir $sv_anno_dir $tn_file $wes $cnv_dir $cnv_main $cnv_supp $sv_main $sv_supp";
	print "$cmd\n";
	system("$cmd");
}

sub tools_to_filtered
{
	my %config = %{(shift)};
	my $project_dir = shift;
	my $tn_file = shift;
	
	my $scripts_dir = "$config{'general'}{'annotation_pipeline_dir'}";
	my $tools_to_filtered_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'tools_to_filtered'}";	

	my $cmd = "sh $tools_to_filtered_script $tn_file $project_dir $scripts_dir";
	print "$cmd\n";
	system("$cmd");
}

sub create_merged_files_union
{
    my %config = %{(shift)};
    my $tools = shift;
    my $project_dir = shift;
    my $output_dir = shift;
    my $sample = shift;
    my $temp_dir = shift;
    my $build = shift;

    my $bedtools = "$config{'general'}{'bedtools'}";
    my $bedpe_slop = "$config{'parameters'}{'bedpe_merging_slop'}";

    my $union_temp_main = "$temp_dir/union.main.temp";
    my $union_temp_supp = "$temp_dir/union.supplemental.temp";
    # updating for main and supp bedpe files
    my $merge_SV_main = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'merge_SVs'}{'main'}{'meta'}";
    my $merge_SV_supp = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'merge_SVs'}{'supp'}{'meta'}";

    
    my $union_bedpe_main = "$output_dir/$sample.$tools.merged.main.bedpe";
    my $union_bedpe_supp = "$output_dir/$sample.$tools.merged.supplemental.bedpe";
    
    my $union_final_bedpe_main = "$output_dir/$sample.$tools.merged.anno.main.bedpe";
    my $union_final_bedpe_supp = "$output_dir/$sample.$tools.merged.anno.supplemental.bedpe";

    print "$bedtools pairtopair -type both -slop $bedpe_slop -a $union_bedpe_main -b $union_bedpe_main > $union_temp_main\n";
    system("$bedtools pairtopair -type both -slop $bedpe_slop -a $union_bedpe_main -b $union_bedpe_main > $union_temp_main");

    print "$bedtools pairtopair -type both -slop $bedpe_slop -a $union_bedpe_supp -b $union_bedpe_supp > $union_temp_supp\n";
    system("$bedtools pairtopair -type both -slop $bedpe_slop -a $union_bedpe_supp -b $union_bedpe_supp > $union_temp_supp"); 


    # we only want to to keep 1 SV type so don't merge col 7 in svannot.cfg
    # we do want score column now to keep standard bedpe format
    # adding build for sorting
    if ($build eq "GRCh37") {
	print "$merge_SV_main $union_temp_main | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sort -n -k 1,1 -k 2,2n -k 3,3n > $union_final_bedpe_main\n";          
	system("$merge_SV_main $union_temp_main | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sort -n -k 1,1 -k 2,2n -k 3,3n > $union_final_bedpe_main");
	print "$merge_SV_supp $union_temp_supp | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sort -n -k 1,1 -k 2,2n -k 3,3n > $union_final_bedpe_supp\n";
	system("$merge_SV_supp $union_temp_supp | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sort -n -k 1,1 -k 2,2n -k 3,3n > $union_final_bedpe_supp"); 
    }
    elsif ($build eq "GRCh38") {
	print "$merge_SV_main $union_temp_main | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sed 's/^chr//' | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $union_final_bedpe_main\n";
	system("$merge_SV_main $union_temp_main | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sed 's/^chr//' | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $union_final_bedpe_main");
	print "$merge_SV_supp $union_temp_supp | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sed 's/^chr//' | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $union_final_bedpe_supp\n";
	system("$merge_SV_supp $union_temp_supp | awk '{print \$1\"\t\"\$2\"\t\"\$3\"\t\"\$4\"\t\"\$5\"\t\"\$6\"\t\"\$7\"\t\"\$8\"\t\"\$9\"\t\"\$10\"\t\"\$11\"\t\"\$12\"\t\"\$13}' | sed 's/^chr//' | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $union_final_bedpe_supp");
    }
    else {
	die "ERROR: Build not recognized in merge files\n";
    }

    # FINALLY: Before moving on to analysis, double check that SV positions are exactly the same between main and supplemental after running through the merge step
    print "Double-checking keys are the same between main and supplemental merged bedpe files... \n";

    open fh1, "$union_final_bedpe_main" || die "Cannot open file $union_final_bedpe_main for writing\n";
    open fh2, "$union_final_bedpe_supp" || die "Cannot open file $union_final_bedpe_supp for writing\n";
    my $file1linecount = 0;
    my $file2linecount = 0;
    while (my $line = <fh1>) {
	my $lineWith = <fh2>;
        chomp $line;
        chomp $lineWith;
	my @tmp_main = split(/\t/, $line);
	my @tmp_supp = split(/\t/, $lineWith);
	my $tmp_main_key = "$tmp_main[0],$tmp_main[1],$tmp_main[2],$tmp_main[3],$tmp_main[4],$tmp_main[5]";
	my $tmp_supp_key = "$tmp_supp[0],$tmp_supp[1],$tmp_supp[2],$tmp_supp[3],$tmp_supp[4],$tmp_supp[5]";
	if ($tmp_main_key ne $tmp_supp_key) {
	    die "Keys do not mach at line $file1linecount";
	}
	$file1linecount += 1;
	$file2linecount += 1;
    }
    if ($file1linecount == $file2linecount) {
	print "Length of files match \n";
    }
    else {
	die "Length of main and supplementary merged files do not match. Check this. \n";
    }
    close fh1;
    close fh2;
}

sub run_splazerS_and_filter
{
    my %config = %{(shift)};
    my $tools = shift;
    my $project_dir = shift;
    my $output_dir = shift;
    my $current_sample = shift;
    my $sample_id = shift;
    my $read_len = shift;
    my $temp_dir = shift;
    my $build = shift;
    
    #Call bash wrapper script that finally creates union.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.bedpe file
    my $main_wrapper = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'splazerS_main_wrapper'}";	
    my $batches_perl_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'splazerS_batches_perl'}";
    my $batches_perl_script_wrapper = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'splazerS_batches_perl_wrapper'}";
	
    #$TUMORBAM $TUMORNAME $NORMALBAM $NORMALNAME $SVBEDPE $TEMPOUTDIR $OUTFILEPREF $READLEN $NUMBERBATCH
    my @curr_sample = split(/--/,$sample_id);
    my $normal = $curr_sample[1];
    my $tumor_bam_ER = "$project_dir/Sample_$current_sample/analysis/$current_sample.$config{'sample'}{'tumor_bam'}.bam";
    my $normal_bam_ER = "$project_dir/Sample_$normal/analysis/$normal.$config{'sample'}{'normal_bam'}.bam";
    my $tumor_bam_kancero = "$project_dir/Sample_$current_sample/compbio/analysis/$current_sample.$config{'sample'}{'tumor_bam'}.bam";
    my $normal_bam_kancero = "$project_dir/Sample_$normal/compbio/analysis/$normal.$config{'sample'}{'normal_bam'}.bam";
    my $tumor_bam;
    my $normal_bam;

    if ("$config{'general'}{'bam_dir'}" ne "") {
	print "SPLAZERS: Looking for bams under $config{'general'}{'bam_dir'} \n";
	my $tumor_bam_custom = "$project_dir/Sample_$current_sample/$config{'general'}{'bam_dir'}/$current_sample.$config{'sample'}{'tumor_bam'}.bam";
	my $normal_bam_custom = "$project_dir/Sample_$normal/$config{'general'}{'bam_dir'}/$normal.$config{'sample'}{'normal_bam'}.bam";
	if (-e $tumor_bam_custom && -e $normal_bam_custom) {
	    $tumor_bam = $tumor_bam_custom;
	    $normal_bam = $normal_bam_custom;
	    print "SPLAZERS: Choosing custom bams... $tumor_bam \n";
	}
	else {
	    die "Can't find custom bams for splazerS \n";
	}	
    }
    else {
	#if (-e $tumor_bam_ER && -e $normal_bam_ER) {
	#    $tumor_bam = $tumor_bam_ER;
	#    $normal_bam = $normal_bam_ER;
	#    print "SPLAZERS: Choosing ER BAMS \n";
	#}
	#elsif (-e $tumor_bam_kancero && -e $normal_bam_kancero) {
	#    $tumor_bam = $tumor_bam_kancero;
	#    $normal_bam = $normal_bam_kancero;
	#    print "SPLAZERS: Choosing KANCERO BAMS \n";
	#}
	#else {
	#    die "Can't find bams for splazerS \n";
	#}
	if (-e $tumor_bam_ER) {
	    $tumor_bam = $tumor_bam_ER;
	    print "SPLAZERS: Choosing ER BAM for Tumor \n";
	}
	elsif (-e $tumor_bam_kancero) {
	    $tumor_bam = $tumor_bam_kancero;
	    print "SPLAZERS: Choosing KANCERO BAM for Tumor \n";
	}
	else {
	    die "Can't find tumor bam for splazerS \n";
	}
	if (-e $normal_bam_ER) {
	    $normal_bam = $normal_bam_ER;
	    print "SPLAZERS: Choosing ER BAM for Normal \n";
	}
	elsif (-e $normal_bam_kancero) {
	    $normal_bam = $normal_bam_kancero;
	    print "SPLAZERS: Choosing KANCERO BAM for Normal \n";
	}
	else {
	    die "Can't find normal bam for splazerS \n";
	}
 
    }

    my @tools;
    if ($tools eq "")
    {
        @tools = split(/,/,$config{'to_run'}{'tools_to_run'});
    }
    else
    {
        @tools = ($tools);
    }
	
    foreach my $tool (@tools)
    {
        my $input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.main.bedpe";
        my $splazerS_temp_dir = "$output_dir/splazers_sge3_batch";
        my $outfile_prefix = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.splazers3";
        my $number_batches = 30;
        my $cmd = "sh $main_wrapper $batches_perl_script $batches_perl_script_wrapper $tumor_bam $current_sample $normal_bam $normal $input_bedpe $splazerS_temp_dir $outfile_prefix $read_len $number_batches $build $config_file";
        print "$cmd\n";
        system($cmd);

        $cmd = "tail -1 $splazerS_temp_dir/log.txt";
        my $a = qx{$cmd};
        chomp($a);
        while(($a cmp "Normal_Done") != 0)
        {	
	    sleep 5;
	    $a = qx{$cmd};
	    chomp($a);
	}
	    
	# take splazerS columns from main bedpe and add them to supp bedpe using keys 
        my %splazers_main_hash;
        $input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.splazers3.tumor.normal.bedpe";
        my $fh = new FileHandle;
        $fh->open("$input_bedpe") || die "Cannot open file $input_bedpe for reading\n";

	while (<$fh>) {
	    chomp;
	    my @tmp = split(/\t/, $_);
	    my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
	    $splazers_main_hash{$key}->[0] = $tmp[$#tmp-1];
	    $splazers_main_hash{$key}->[1] = $tmp[$#tmp];
	}
	$fh->close();
	$input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.supplemental.bedpe";
	my $output_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.splazers3.tumor.normal.supplemental.bedpe";
	$fh->open("$input_bedpe") || die "Cannot open file $input_bedpe for reading\n";
	open(my $fh2,">","$output_bedpe") || die "Cannot open file $output_bedpe for writing\n";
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
	    
	# filter final splazerS file
	#1) Filter germline
	$input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.splazers3.tumor.normal.bedpe";
        $output_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.splazers3.tumor.normal.somatic.main.bedpe";
	$cmd = "grep -v DGV $input_bedpe | grep -v 1000G | grep -v inHouse > $output_bedpe";
	print "$cmd\n";
	system($cmd);
	$input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.splazers3.tumor.normal.supplemental.bedpe";
	$output_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.supplemental.bedpe";
	$cmd = "grep -v DGV $input_bedpe | grep -v 1000G | grep -v inHouse > $output_bedpe";
	print "$cmd\n";
	system($cmd);
	
	
	#2) Now get high-conf calls + crest_only calls
	$input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.splazers3.tumor.normal.somatic.main.bedpe";
	$output_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.splazers3.tumor.normal.somatic.high.conf.main.bedpe";
	$cmd = "awk \'\$18==\"0\,0\,0\"\' $input_bedpe | awk \'\$12~\/\,\/ || (\$15-\$2<1000 && \$15-\$2>-1000) || (\$16-\$5<1000 && \$16-\$5>-1000) || (\$17 !~ \"\^0\,\" && \$17 !~ \"\^1\,\" && \$17 !~ \"\^2\,\")\' > $output_bedpe";
	print "$cmd\n";
	system($cmd);

	$input_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.supplemental.bedpe";
	$output_bedpe = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.high.conf.supplemental.bedpe";
	
	$cmd = "awk \'\$21==\"0\,0\,0\"\' $input_bedpe | awk \'\$12~\/\,\/ || (\$18-\$2<1000 && \$18-\$2>-1000) || (\$19-\$5<1000 && \$19-\$5>-1000) || (\$20 !~ \"\^0\,\" && \$20 !~ \"\^1\,\" && \$20 !~ \"\^2\,\")\' > $output_bedpe";  
	print "$cmd\n";
	system($cmd);
    }
}

sub annotate_merged_with_cnv_changepoint 
{
    my %config = %{(shift)};
    my $tools = shift;
    my $project_dir = shift;
    my $output_dir = shift;
    my $output_dir_cnv = shift;
    my $sample_id = shift;
    my $temp_dir = shift;
    my $build = shift;
    
    my $bedtools = "$config{'general'}{'bedtools'}";	
    my $annotate_closest_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'annotate_closest_cnvs'}";
	
    my @tools;
    if ($tools eq "")
    {
        @tools = split(/,/,$config{'to_run'}{'tools_to_run'});
    }
    else
    {
        @tools = ($tools);
    }

    foreach my $tool (@tools)
    {
	# main file will not have any sequence features, so just use gene bedpe as input
	my $merged_anno_file_genes_main="$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.main.bedpe";
	my $merged_anno_file_genes_supp="$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.supplemental.bedpe";
	my $cnv_bed = "$output_dir_cnv/$sample_id.meta.merged.anno.genes.gFeatures.supplemental.bed";
	if ( -e "$merged_anno_file_genes_main" && -e "$merged_anno_file_genes_supp")
        {
	    my $temp_file_main = "$temp_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.temp.main.bedpe";
	    my $cmd = "perl $annotate_closest_script -i $merged_anno_file_genes_main -o $temp_file_main -t $temp_dir/closestGenesCNV.bed -c $cnv_bed";
	    print "$cmd\n";
	    system($cmd);

	    # adding sort based on genome build because of chr prefix
	    if ($build eq "GRCh37") {
		$cmd = "sort -n -k 1,1 -k 2,2n -k 3,3n $temp_file_main > $merged_anno_file_genes_main";
		system($cmd);
	    }
	    elsif ($build eq "GRCh38") {
		$cmd = "sed 's/^chr//' $temp_file_main | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $merged_anno_file_genes_main";
		system($cmd);
	    }
	    else {
		die "ERROR: Genome build not working in CNV changepoint SV annotation\n";
	    }

	    my $temp_file_supp = "$temp_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.temp.supplemental.bedpe";
	    $cmd = "perl $annotate_closest_script -i $merged_anno_file_genes_supp -o $temp_file_supp -t $temp_dir/closestGenesCNV.bed -c $cnv_bed";
	    print "$cmd\n";
	    system($cmd);

	    # adding sort based on genome build because of chr prefix
	    if ($build eq "GRCh37") {
		$cmd = "sort -n -k 1,1 -k 2,2n -k 3,3n $temp_file_supp > $merged_anno_file_genes_supp";
		system($cmd);
	    }
	    elsif ($build eq "GRCh38") {
		$cmd = "sed 's/^chr//' $temp_file_supp | sort -n -k 1,1 -k 2,2n -k 3,3n | sed 's/^/chr/' > $merged_anno_file_genes_supp";
		system($cmd);
	    }
	    else {
		die "ERROR: Genome build not working in CNV changepoint SV annotation\n";
	    }
	}
	else
        {
            die "Bedpe file $output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.main.bedpe or *.merged.anno.genes.gFeatures.supplemental.bedpe does not exist\n";
        }
    }
}

sub annotate_merged_with_sequence_features
{
    my %config = %{(shift)};
    my $tools = shift;
    my $project_dir = shift;
    my $output_dir = shift;
    my $sample_id = shift;
    my $read_len = shift;
    my $temp_dir = shift;		
    my $build = shift;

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
	die "ERROR: CNV annotate seq features -- Data directory path not found\n";
    }
    
    
    my @tools;
    if ($tools eq "")
    {
        @tools = split(/,/,$config{'to_run'}{'tools_to_run'});
    }
    else
    {
        @tools = ($tools);
    }

    my $flank = $config{'parameters'}{'annotate_flank'};
    my $annotate_flanking = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'annotate_flanking'}";

    foreach my $tool (@tools)
    {
	# SEQ features will only be for supplemental bedpe
        my $merged_anno_file_genes_supp="$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.supplemental.bedpe";
	if (-e "$merged_anno_file_genes_supp")
	{
	    my $final_merged_anno_file_genes_supp = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.gFeatures.supplemental.bedpe";
	    
	    #temp_files
	    my $temp_anno_file_supp="$temp_dir/union.$tool.temp.next.supplemental.bedpe";
	    my $temp_interval_file_supp="$temp_dir/union.$tool.temp.supplemental.bedpe";

	    #annotate with mappability
	    print "cp $merged_anno_file_genes_supp $temp_anno_file_supp\n";
	    system("cp $merged_anno_file_genes_supp $temp_anno_file_supp");
	    print "perl $annotate_flanking -i $temp_anno_file_supp -o $final_merged_anno_file_genes_supp -t $temp_interval_file_supp -a $mappability -n \"ambig\" -f $flank\n";
	    system("perl $annotate_flanking -i $temp_anno_file_supp -o $final_merged_anno_file_genes_supp -t $temp_interval_file_supp -a $mappability -n \"ambig\" -f $flank");
	    
	    #annotate with simple repeats
	    print "cp $final_merged_anno_file_genes_supp $temp_anno_file_supp\n";
	    system("cp $final_merged_anno_file_genes_supp $temp_anno_file_supp");
	    print "perl $annotate_flanking -i $temp_anno_file_supp -o $final_merged_anno_file_genes_supp -t $temp_interval_file_supp -a $simple_repeats -n \"simRep\" -f $flank\n";
	    system("perl $annotate_flanking -i $temp_anno_file_supp -o $final_merged_anno_file_genes_supp -t $temp_interval_file_supp -a $simple_repeats -n \"simRep\" -f $flank");
	    
	    #annotate with seg dups
	    print "cp $final_merged_anno_file_genes_supp $temp_anno_file_supp\n";
	    system("cp $final_merged_anno_file_genes_supp $temp_anno_file_supp");
	    print "perl $annotate_flanking -i $temp_anno_file_supp -o $final_merged_anno_file_genes_supp -t $temp_interval_file_supp -a $seg_dups -n \"segDup\" -f $flank\n";
	    system("perl $annotate_flanking -i $temp_anno_file_supp -o $final_merged_anno_file_genes_supp -t $temp_interval_file_supp -a $seg_dups -n \"segDup\" -f $flank");
	    
	}
        else
        {
            die "Bedpe file $output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.supplemental.bedpe does not exist\n";
        }
    }
}

sub annotate_merged_with_genes_and_genefusions
{
    my %config = %{(shift)};
    my $tools = shift;
    my $project_dir = shift;
    my $output_dir = shift;
    my $sample_id = shift;
    my $temp_dir = shift;
    my $build = shift;
    
    my $bedtools = $config{'general'}{'bedtools'};
    my $data_dir;
    my $ensembl;
    my $known_fusion_list;
    
    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$ensembl = "$data_dir/$config{'databases'}{'GRCh37'}{'Ensembl'}";
	$known_fusion_list = "$data_dir/$config{'databases'}{'GRCh37'}{'known_fusion_list'}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$ensembl = "$data_dir/$config{'databases'}{'GRCh38'}{'Ensembl'}";
	$known_fusion_list = "$data_dir/$config{'databases'}{'GRCh38'}{'known_fusion_list'}";;
    }
    else {
	die "ERROR: Data directory path not found\n";
    }
    
    my @tools;
    if ($tools eq "")
    {
        @tools = split(/,/,$config{'to_run'}{'tools_to_run'});
    }
    else
    {
        @tools = ($tools);
    }


    foreach my $tool (@tools)
    {
	my $merged_anno_file_main = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.main.bedpe";
	my $merged_anno_file_supp = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.supplemental.bedpe";
	if ( -e "$merged_anno_file_main" && -e "$merged_anno_file_supp")
	{					
	    #genes
	    my $merged_anno_file_genes_main="$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.main.bedpe";
	    my $merged_anno_file_genes_supp="$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.genes.supplemental.bedpe";

	    my $temp_all_but_ctx_main = "$temp_dir/temp_all_but_ctx.main.temp";
            my $temp_ctx_main = "$temp_dir/temp_ctx.main.temp";
	    my $temp_all_but_ctx_supp = "$temp_dir/temp_all_but_ctx.supplemental.temp";
	    my $temp_ctx_supp = "$temp_dir/temp_ctx.supplemental.temp";

	    my $cmd = "awk \'\$1 == \$4\' $merged_anno_file_main > $temp_all_but_ctx_main";
            system($cmd);
	    $cmd = "awk \'\$1 != \$4\' $merged_anno_file_main > $temp_ctx_main"; 
            system($cmd);

            $cmd = "awk \'\$1 == \$4\' $merged_anno_file_supp > $temp_all_but_ctx_supp";
            system($cmd);
            $cmd = "awk \'\$1 != \$4\' $merged_anno_file_supp > $temp_ctx_supp";
            system($cmd);	
				
	    my $genes_overlap_temp_main = "$temp_dir/genes.main.bedpe";
	    my $genes_overlap_temp_supp = "$temp_dir/genes.supplemental.bedpe";

	    print "Annotating $temp_all_but_ctx_main and $temp_ctx_main and $temp_all_but_ctx_supp and  $temp_ctx_supp with Ensembl genes ...\n";

	    my %gene_overlaps_all_but_ctx_main;
	    my %gene_overlaps_ctx_main;
	    my %gene_overlaps_all_but_ctx_supp;
	    my %gene_overlaps_ctx_supp;
	    my %ensembl;

	    ##########Ospan for all variant types but CTX
            system("$bedtools pairtobed -type ospan -a $temp_all_but_ctx_main -b $ensembl > $genes_overlap_temp_main");
	    system("$bedtools pairtobed -type ospan -a $temp_all_but_ctx_supp -b $ensembl > $genes_overlap_temp_supp");
	    #10      12753206        12753207        10      37648428        37648429        DUP   NA   -       +       [Lumpy_PE=,Lumpy_SR=],[Manta_PE=,Manta_SR=]    <TN>  manta,lumpy        10      13259268        13259375        +       RNU6-2  13259375        13259375        1       13259268	13259375        -       -       -
	    #        10      12753206        12753207        10      37648428        37648429        DUP    NA   -       +       [Lumpy_PE=,Lumpy_SR=],[Manta_PE=,Manta_SR=]    <TN>   manta,lumpy        10      14478574        14478660        +       MIR1265 14478660        14478660        1       14478574	14478660        -       -       -
	    #        10      12753206        12753207        10      37648428        37648429        DUP    NA    -       +       [Lumpy_PE=,Lumpy_SR=],[Manta_PE=,Manta_SR=]    <TN>    manta,lumpy        10      15139178        15146256        +       RPP38   15145313        15146165        3       15139178,15144216,15145303      15139765,15144335,15146256      -       15139766,15144336,      15144215,15145302,					

	    #TODO - intergenic
	    
	    open file1, "$genes_overlap_temp_main" or die "Unable to open $genes_overlap_temp_main for reading \n";
	    open file_with, "$genes_overlap_temp_supp" or die "Unable to open $genes_overlap_temp_supp for reading\n";
	    while (my $line =<file1>)
	    {
                my $lineWith = <file_with>;
		chomp $line;
		chomp $lineWith;
                my @tmp = split(/\t/, $line);
		my @tmp_supp = split(/\t/, $lineWith);
		my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
                my $contained = "";
                my $disruptive_l = "";
                my $disruptive_r = "";
                my $intronic = "";

		#annotate the kind of overlaps
		if ($tmp[0] eq $tmp[14]) #same chromosomes 
		{
		    #1) gene is contained by variant
		    if ($tmp[15] >= $tmp[1] and $tmp[16] <= $tmp[5]) #ospan takes start1, end2  
                    {
			$contained = "$tmp[18],"; #gene name 
		    }
		    #2) variant disrupts the same gene on one or both sides
		    if ($tmp[1] >= $tmp[15] and $tmp[1] <= $tmp[16]) #ospan takes start1, end2  
                    {
			$disruptive_l = "$tmp[18],"; #gene name  
                    }
		    if ($tmp[5] >= $tmp[15] and $tmp[5] <= $tmp[16]) #ospan takes start1, end2  
                    {
			$disruptive_r = "$tmp[18],"; #gene name 
                    }

		    #3) variant is contained in intronic region of gene
		    if ($tmp[25] ne "-" and $tmp[26] ne "-") 
		    {
			my @intron_starts = split(/\,/, $tmp[25]);
			my @intron_ends = split(/\,/, $tmp[26]);
			for (my $i=0; $i<=$#intron_starts; $i++)
                        {
		            if ($tmp[1] >= $intron_starts[$i] and $tmp[5] <= $intron_ends[$i])
                            {
				$intronic = "$tmp[18],"; #gene name
			    }
			}
		    }
		}
		else
                {
		    die "Overlapping gene on different chromosomes $tmp[0], $tmp[14]. This could happen. Re-evaluate...\n";
                }

		if (defined($gene_overlaps_all_but_ctx_main{$key}))
                {
                    my $tmp = join ("\t", @tmp);
                    $gene_overlaps_all_but_ctx_main{$key}->[0] = $tmp;
                    $gene_overlaps_all_but_ctx_main{$key}->[1] .= $contained;
                    $gene_overlaps_all_but_ctx_main{$key}->[2] .= $intronic;
                    $gene_overlaps_all_but_ctx_main{$key}->[3] .= $disruptive_l;
                    $gene_overlaps_all_but_ctx_main{$key}->[4] .= $disruptive_r;
                }
                else
                {
        	    my $tmp = join ("\t", @tmp);
                    $gene_overlaps_all_but_ctx_main{$key}->[0] = $tmp;
                    $gene_overlaps_all_but_ctx_main{$key}->[1] = ";Contained=$contained";
                    $gene_overlaps_all_but_ctx_main{$key}->[2] = ";Intronic=$intronic";
                    $gene_overlaps_all_but_ctx_main{$key}->[3] = ";DisruptL=$disruptive_l";
                    $gene_overlaps_all_but_ctx_main{$key}->[4] = ";DisruptR=$disruptive_r";
                }

		if (defined($gene_overlaps_all_but_ctx_supp{$key}))
		{
		    my $tmp_supp = join ("\t", @tmp_supp);
		    $gene_overlaps_all_but_ctx_supp{$key}->[0] = $tmp_supp;
		    $gene_overlaps_all_but_ctx_supp{$key}->[1] .= $contained;
		    $gene_overlaps_all_but_ctx_supp{$key}->[2] .= $intronic;
		    $gene_overlaps_all_but_ctx_supp{$key}->[3] .= $disruptive_l;
		    $gene_overlaps_all_but_ctx_supp{$key}->[4] .= $disruptive_r;
		}
		else
		{
		    my $tmp_supp = join ("\t", @tmp_supp);
		    $gene_overlaps_all_but_ctx_supp{$key}->[0] = $tmp_supp;
		    $gene_overlaps_all_but_ctx_supp{$key}->[1] = ";Contained=$contained";
		    $gene_overlaps_all_but_ctx_supp{$key}->[2] = ";Intronic=$intronic";
		    $gene_overlaps_all_but_ctx_supp{$key}->[3] = ";DisruptL=$disruptive_l";
		    $gene_overlaps_all_but_ctx_supp{$key}->[4] = ";DisruptR=$disruptive_r";
		}
		
	    }
	    close file1;
	    close file_with;
	
	    # remove trailing comma
	    foreach my $key (keys %gene_overlaps_all_but_ctx_main)
            {
                for (my $i = 1; $i <= 4; $i++)
                {
                    $gene_overlaps_all_but_ctx_main{$key}->[$i] =~ s/,$//;
                }
            }
	    foreach my $key (keys %gene_overlaps_all_but_ctx_supp)
	    {
	        for (my $i = 1; $i <= 4; $i++)
	        {
		    $gene_overlaps_all_but_ctx_supp{$key}->[$i] =~ s/,$//;
	        }
	    }
	

	    ##########Either for CTX, only disruptive in this section 
	    system("$bedtools pairtobed -type either -a $temp_ctx_main -b $ensembl > $genes_overlap_temp_main");
	    system("$bedtools pairtobed -type either -a $temp_ctx_supp -b $ensembl > $genes_overlap_temp_supp");
	    #12      44249898        44249899        17      62547260        62547261        TRA     NA   -       -       [Lumpy_PE=,Lumpy_SR=],[Manta_PE=,Manta_SR=]      <TN>     lumpy,manta       17      43552728        62818220        -       MIR4315-1       43552801        62818220        2       43552728,62818147       43552801,62818220       -       43552802,       62818146,
	    #12      44249898        44249899        17      62547260        62547261        TRA     NA   -       -      [Lumpy_PE=,Lumpy_SR=],[Manta_PE=,Manta_SR=]      <TN>     lumpy,manta       17      43552728        62818220        -       MIR4315-2       43552801        62818220        2       43552728,62818147       43552801,62818220       -       43552802,       62818146,

	    open file1, "$genes_overlap_temp_main" or die "Unable to open $genes_overlap_temp_main for reading \n";
	    open file_with, "$genes_overlap_temp_supp" or die "Unable to open $genes_overlap_temp_supp for reading\n";
	    
	    while (my $line =<file1>)
            {
		my $lineWith = <file_with>;
		chomp $line;
		chomp $lineWith;
		my @tmp = split(/\t/, $line);
		my @tmp_supp = split(/\t/, $lineWith);
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
                my $disruptive_l = "";
                my $disruptive_r = "";

		#annotate the kind of overlaps, breakpoints on different chromosomes
		#1) variant disrupts different genes on both sides, automatically becomes a fusion candidate if it satisfies appropriate criteria.
                if ($tmp[1] >= $tmp[15] and $tmp[2] <= $tmp[16]) #either takes start1,end1 and start2,end2  
                {
                    $disruptive_l = "$tmp[18],"; #gene name  
                }
                if ($tmp[4] >= $tmp[15] and $tmp[5] <= $tmp[16]) #either takes start1,end1 and start2,end2
                {
                    $disruptive_r = "$tmp[18],"; #gene name
                }	

		if (defined($gene_overlaps_ctx_main{$key}))
                {
                    my $tmp = join ("\t", @tmp);
                    $gene_overlaps_ctx_main{$key}->[0] = $tmp;
                    $gene_overlaps_ctx_main{$key}->[1] .= $disruptive_l;
                    $gene_overlaps_ctx_main{$key}->[2] .= $disruptive_r;
                }
                else
                {
                    my $tmp = join ("\t", @tmp);
                    $gene_overlaps_ctx_main{$key}->[0] = $tmp;
                    $gene_overlaps_ctx_main{$key}->[1] = ";DisruptL=$disruptive_l";
                    $gene_overlaps_ctx_main{$key}->[2] = ";DisruptR=$disruptive_r";
                }
		if (defined($gene_overlaps_ctx_supp{$key}))
		{
		    my $tmp_supp = join ("\t", @tmp_supp);
		    $gene_overlaps_ctx_supp{$key}->[0] = $tmp_supp;
		    $gene_overlaps_ctx_supp{$key}->[1] .= $disruptive_l;
		    $gene_overlaps_ctx_supp{$key}->[2] .= $disruptive_r;
		}
		else
		{
		    my $tmp_supp = join ("\t", @tmp_supp);
		    $gene_overlaps_ctx_supp{$key}->[0] = $tmp_supp;
		    $gene_overlaps_ctx_supp{$key}->[1] = ";DisruptL=$disruptive_l";
		    $gene_overlaps_ctx_supp{$key}->[2] = ";DisruptR=$disruptive_r";
		}
	    }
	    close file1;
	    close file_with;
	    
	    #remove trailing comma
	    foreach my $key (keys %gene_overlaps_ctx_main)
            {
            	for (my $i = 1; $i <= 2; $i++)
                {
		    $gene_overlaps_ctx_main{$key}->[$i] =~ s/,$//;
                }
            }
	    foreach my $key (keys %gene_overlaps_ctx_supp)
	    {
		for (my $i = 1; $i <= 2; $i++)
		{
		    $gene_overlaps_ctx_supp{$key}->[$i] =~ s/,$//;
		}
	    }

	    #Ok, now going to ... interrogate for gene-fusions (two, distinct genes, any part of gene), intergenic, closest and print to appropriate output files
	    my $fh = new FileHandle;
	    $fh->open("$ensembl") || die "Cannot open file $ensembl for reading\n";
            while (<$fh>)
            {
		next if ($_ =~ /^\#/);
                chomp;
                my @tmp = split(/\t/, $_);
                $ensembl{$tmp[4]}->[0] = $tmp[3]; #strand
                $ensembl{$tmp[4]}->[1] = $tmp[1]; #start
                $ensembl{$tmp[4]}->[2] = $tmp[2]; #end
            }
            $fh->close();

	    my %known_fusion_list;
	    $fh->open("$known_fusion_list") || die "Cannot open file $known_fusion_list for reading\n";
	    while(<$fh>)
	    {
		next if ($_ =~ /^\#/);
		chomp;
		my @tmp = split(/\t/, $_);
		my $key = "$tmp[0].$tmp[1]";
		$known_fusion_list{$key}->[0] = $tmp[0]; #N-terminal gene
		$known_fusion_list{$key}->[1] = $tmp[1]; #C-terminal gene
		$known_fusion_list{$key}->[2] = $tmp[2]; #Info
	        $known_fusion_list{$key}->[3] = $tmp[3]; #Type
		$known_fusion_list{$key}->[4] = $tmp[4]; #Id
	    }
	    $fh->close();

	    my $temp_genes_next_main = "$temp_dir/genes.next.main.bed";
	    my $temp_genes_next_supp = "$temp_dir/genes.next.supplemental.bed";

            my $fh1 = new FileHandle;
            $fh1->open(">$temp_genes_next_main") || die "Cannot open file $temp_genes_next_main for writing\n";
	    my $fh2 = new FileHandle;
	    $fh2->open(">$temp_genes_next_supp") || die "Cannot open file $temp_genes_next_supp for writing\n";
	    
	    foreach my $key (keys %gene_overlaps_all_but_ctx_main)
	    {
		my @disrupt_l = split(/[=,]/, $gene_overlaps_all_but_ctx_main{$key}->[3]);
                my @disrupt_r = split(/[=,]/, $gene_overlaps_all_but_ctx_main{$key}->[4]);
		my $genefusion = "";
		my $known_fusion_final = "";
                my $gf_flag = 0;
		my $kf_flag = 0;	
		my @tmp = split (/\t/, $gene_overlaps_all_but_ctx_main{$key}->[0]);
		my @tmp_supp = split (/\t/, $gene_overlaps_all_but_ctx_supp{$key}->[0]); # keys should be the same (deterministic breakpoints)

	        if ((scalar @disrupt_l) > 1  and (scalar @disrupt_r) > 1)
		{
		    for (my $i = 1; $i <= $#disrupt_l; $i++)
		    {
			for (my $j = 1; $j <= $#disrupt_r; $j++)
			{
			    if ($disrupt_l[$i] ne $disrupt_r[$j]) #if they arent the same genes
                            {
				#check if genes overlap, if they do then dont report as fusions, TODO Reevaluate			
	                        if ($tmp[8] eq $tmp[9] and $ensembl{$disrupt_l[$i]}->[0] ne $ensembl{$disrupt_r[$j]}->[0]) #if strand of breakpoint1 == strand of gene associated with that breakpoint then that gene is first in fusion (N-terminus -> C-terminus)  
				{
				    my $genef1 = "";
				    my $genef2 = "";
				    if ($tmp[8] eq $ensembl{$disrupt_l[$i]}->[0])
				    {
					$genef1 = $disrupt_l[$i];
					$genef2 = $disrupt_r[$j];
				    }
				    else
				    {
					$genef1 = $disrupt_r[$j];
					$genef2 = $disrupt_l[$i];
				    }

				    if ($genefusion ne "")
                                    {
					$genefusion .= "|$genef1+$genef2";
                                    }
                                    else
                                    {
    	                                $genefusion = ";Fusion=$genef1+$genef2";
                                    }
                                    $gf_flag = 1;

				    if (defined($known_fusion_list{"$genef1.$genef2"}))
				    {
					if ($known_fusion_final ne "")
	                                {
					    my $res = $known_fusion_list{"$genef1.$genef2"}->[4];
    	                                    $known_fusion_final .= "|$res";
        	                        }
            	                        else
                	                {
					    my $res = $known_fusion_list{"$genef1.$genef2"}->[4];
                    	                    $known_fusion_final = ";KnownFusion=$res";
                        	        }
					$kf_flag = 1;
				    }
				}
				elsif ($tmp[8] ne $tmp[9] and $ensembl{$disrupt_l[$i]}->[0] eq $ensembl{$disrupt_r[$j]}->[0]) 
				{
                                    my $genef1 = "";
                                    my $genef2 = "";
				    if ($tmp[8] eq $ensembl{$disrupt_l[$i]}->[0]) #if strand of breakpoint1 == strand of gene associated with that breakpoint then that gene is first in fusion (N-terminus -> C-terminus)
                                    {
                                        $genef1 = $disrupt_l[$i];
                                        $genef2 = $disrupt_r[$j];
                                    }
                                    else
                                    {
                                        $genef1 = $disrupt_r[$j];
                                        $genef2 = $disrupt_l[$i];
                                    }
									
				    if ($genefusion ne "")
                                    {
                                        $genefusion .= "|$genef1+$genef2";
                                    }
                                    else
                                    {
                                        $genefusion = ";Fusion=$genef1+$genef2";
                                    }
                                    $gf_flag = 1;

				    if (defined($known_fusion_list{"$genef1.$genef2"}))
                                    {
                                        if ($known_fusion_final ne "")
                                        {
					    my $res = $known_fusion_list{"$genef1.$genef2"}->[4];
                                            $known_fusion_final .= "|$res";
                                        }
                                        else
                                        {
					    my $res = $known_fusion_list{"$genef1.$genef2"}->[4];
                                            $known_fusion_final = ";KnownFusion=$res";
                                        }
                                        $kf_flag = 1;
                                    }
				}
                            }
			}
		    }
		    if ($gf_flag == 1) #creating temp file to finally create independent fusions file
                    {
			# remove contained/intronic from main bedpe
                    	my $new_tmp13_main = "$tmp[13]$gene_overlaps_all_but_ctx_main{$key}->[3]$gene_overlaps_all_but_ctx_main{$key}->[4]$genefusion";
			my $new_tmp13_supp = "$tmp_supp[13]$gene_overlaps_all_but_ctx_supp{$key}->[1]$gene_overlaps_all_but_ctx_supp{$key}->[2]$gene_overlaps_all_but_ctx_supp{$key}->[3]$gene_overlaps_all_but_ctx_supp{$key}->[4]$genefusion";
			if ($kf_flag == 1)
			{
			    $new_tmp13_main .= $known_fusion_final;
			    $new_tmp13_supp .= $known_fusion_final;
			}
                        print $fh1 "$tmp[0]\t$tmp[1]\t$tmp[2]\t$tmp[3]\t$tmp[4]\t$tmp[5]\t$tmp[6]\t$tmp[7]\t$tmp[8]\t$tmp[9]\t$tmp[10]\t$tmp[11]\t$tmp[12]\t$new_tmp13_main\n";
			print $fh2 "$tmp_supp[0]\t$tmp_supp[1]\t$tmp_supp[2]\t$tmp_supp[3]\t$tmp_supp[4]\t$tmp_supp[5]\t$tmp_supp[6]\t$tmp_supp[7]\t$tmp_supp[8]\t$tmp_supp[9]\t$tmp_supp[10]\t$tmp_supp[11]\t$tmp_supp[12]\t$new_tmp13_supp\n";
                    }
		    else
		    {
			my $new_tmp13_main = "$tmp[13]$gene_overlaps_all_but_ctx_main{$key}->[3]$gene_overlaps_all_but_ctx_main{$key}->[4]";
			my $new_tmp13_supp = "$tmp_supp[13]$gene_overlaps_all_but_ctx_supp{$key}->[1]$gene_overlaps_all_but_ctx_supp{$key}->[2]$gene_overlaps_all_but_ctx_supp{$key}->[3]$gene_overlaps_all_but_ctx_supp{$key}->[4]";
			print $fh1 "$tmp[0]\t$tmp[1]\t$tmp[2]\t$tmp[3]\t$tmp[4]\t$tmp[5]\t$tmp[6]\t$tmp[7]\t$tmp[8]\t$tmp[9]\t$tmp[10]\t$tmp[11]\t$tmp[12]\t$new_tmp13_main\n";
			print $fh2 "$tmp_supp[0]\t$tmp_supp[1]\t$tmp_supp[2]\t$tmp_supp[3]\t$tmp_supp[4]\t$tmp_supp[5]\t$tmp_supp[6]\t$tmp_supp[7]\t$tmp_supp[8]\t$tmp_supp[9]\t$tmp_supp[10]\t$tmp_supp[11]\t$tmp_supp[12]\t$new_tmp13_supp\n";			
		    }
		}
		else 
		{
		    my $new_tmp13_main = "$tmp[13]$gene_overlaps_all_but_ctx_main{$key}->[3]$gene_overlaps_all_but_ctx_main{$key}->[4]"; 
		    my $new_tmp13_supp = "$tmp_supp[13]$gene_overlaps_all_but_ctx_supp{$key}->[1]$gene_overlaps_all_but_ctx_supp{$key}->[2]$gene_overlaps_all_but_ctx_supp{$key}->[3]$gene_overlaps_all_but_ctx_supp{$key}->[4]";
                    print $fh1 "$tmp[0]\t$tmp[1]\t$tmp[2]\t$tmp[3]\t$tmp[4]\t$tmp[5]\t$tmp[6]\t$tmp[7]\t$tmp[8]\t$tmp[9]\t$tmp[10]\t$tmp[11]\t$tmp[12]\t$new_tmp13_main\n";
		    print $fh2 "$tmp_supp[0]\t$tmp_supp[1]\t$tmp_supp[2]\t$tmp_supp[3]\t$tmp_supp[4]\t$tmp_supp[5]\t$tmp_supp[6]\t$tmp_supp[7]\t$tmp_supp[8]\t$tmp_supp[9]\t$tmp_supp[10]\t$tmp_supp[11]\t$tmp_supp[12]\t$new_tmp13_supp\n";
		}
	    }

	    foreach my $key (keys %gene_overlaps_ctx_main)
            {
                my @disrupt_l = split(/[=,]/, $gene_overlaps_ctx_main{$key}->[1]);
                my @disrupt_r = split(/[=,]/, $gene_overlaps_ctx_main{$key}->[2]);
                my $genefusion = "";
		my $known_fusion_final = "";
                my $gf_flag = 0;
                my $kf_flag = 0;
	
		my @tmp = split (/\t/, $gene_overlaps_ctx_main{$key}->[0]);
		my @tmp_supp = split (/\t/, $gene_overlaps_ctx_supp{$key}->[0]);
		if ((scalar @disrupt_l) > 1  and (scalar @disrupt_r) > 1)
                {
                    for (my $i = 1; $i <= $#disrupt_l; $i++)
                    {
                        for (my $j = 1; $j <= $#disrupt_r; $j++)
                        {
                            if ($disrupt_l[$i] ne $disrupt_r[$j]) #if they arent the same genes
                            {
                                #check if genes overlap, if they do then dont report as fusions, TODO Reevaluate
				if ($tmp[8] eq $tmp[9] and $ensembl{$disrupt_l[$i]}->[0] ne $ensembl{$disrupt_r[$j]}->[0]) #if strand of breakpoint1 == strand of gene associated with that breakpoint then that gene is first in fusion (N-terminus -> C-terminus)
                                {
				    my $genef1 = "";
                                    my $genef2 = "";
				    if ($tmp[8] eq $ensembl{$disrupt_l[$i]}->[0])
                                    {
                                        $genef1 = $disrupt_l[$i];
                                        $genef2 = $disrupt_r[$j];
                                    }
                                    else
                                    {
                                        $genef1 = $disrupt_r[$j];
                                        $genef2 = $disrupt_l[$i];
                                    }
	
                                    if ($genefusion ne "")
                                    {
                                        $genefusion .= "|$genef1-$genef2";
                                    }
                                    else
                                    {
                                        $genefusion = ";Fusion=$genef1-$genef2";
                                    }
                                    $gf_flag = 1;

				    if (defined($known_fusion_list{"$genef1.$genef2"}))
                                    {
                                        if ($known_fusion_final ne "")
                                        {
					    my $res = $known_fusion_list{"$genef1.$genef2"}->[4];
                                            $known_fusion_final .= "|$res";
                                        }
                                        else
                                        {
					    my $res = $known_fusion_list{"$genef1.$genef2"}->[4];
                                            $known_fusion_final = ";KnownFusion=$res";
                                        }
                                        $kf_flag = 1;
                                    }
                                }
				elsif ($tmp[8] ne $tmp[9] and $ensembl{$disrupt_l[$i]}->[0] eq $ensembl{$disrupt_r[$j]}->[0])
                                {
				    my $genef1 = "";
                                    my $genef2 = "";
				    if ($tmp[8] eq $ensembl{$disrupt_l[$i]}->[0]) #if strand of breakpoint1 == strand of gene associated with that breakpoint then that gene is first in fusion (N-terminus -> C-terminus)
                                    {
                                        $genef1 = $disrupt_l[$i];
                                        $genef2 = $disrupt_r[$j];
                                    }
                                    else
                                    {
                                        $genef1 = $disrupt_r[$j];
                                        $genef2 = $disrupt_l[$i];
                                    }

                                    if ($genefusion ne "")
                                    {
                                        $genefusion .= "|$genef1-$genef2";
                                    }
                                    else
                                    {
                                        $genefusion = ";Fusion=$genef1-$genef2";
                                    }
                                    $gf_flag = 1;

				    if (defined($known_fusion_list{"$genef1.$genef2"}))
                                    {
                                        if ($known_fusion_final ne "")
                                        {
                                            $known_fusion_final .= "|".$known_fusion_list{"$genef1.$genef2"}->[4];
                                        }
                                        else
                                        {
                                            $known_fusion_final = ";KnownFusion=".$known_fusion_list{"$genef1.$genef2"}->[4];
                                        }
                                        $kf_flag = 1;
                                    }
                                }
                            }
			}
		    }
		    if ($gf_flag == 1) #creating temp file to finally create independent fusions file
                    {
                        my $new_tmp13_main = "$tmp[13]$gene_overlaps_ctx_main{$key}->[1]$gene_overlaps_ctx_main{$key}->[2]$genefusion";
			my $new_tmp13_supp = "$tmp_supp[13]$gene_overlaps_ctx_supp{$key}->[1]$gene_overlaps_ctx_supp{$key}->[2]$genefusion";
			if ($kf_flag == 1)
                        {
                            $new_tmp13_main .= $known_fusion_final;
			    $new_tmp13_supp .= $known_fusion_final;
                        }
			print $fh1 "$tmp[0]\t$tmp[1]\t$tmp[2]\t$tmp[3]\t$tmp[4]\t$tmp[5]\t$tmp[6]\t$tmp[7]\t$tmp[8]\t$tmp[9]\t$tmp[10]\t$tmp[11]\t$tmp[12]\t$new_tmp13_main\n";
			print $fh2 "$tmp_supp[0]\t$tmp_supp[1]\t$tmp_supp[2]\t$tmp_supp[3]\t$tmp_supp[4]\t$tmp_supp[5]\t$tmp_supp[6]\t$tmp_supp[7]\t$tmp_supp[8]\t$tmp_supp[9]\t$tmp_supp[10]\t$tmp_supp[11]\t$tmp_supp[12]\t$new_tmp13_supp\n";
                    }
		    else
		    {
			my $new_tmp13_main = "$tmp[13]$gene_overlaps_ctx_main{$key}->[1]$gene_overlaps_ctx_main{$key}->[2]";  
			my $new_tmp13_supp = "$tmp_supp[13]$gene_overlaps_ctx_supp{$key}->[1]$gene_overlaps_ctx_supp{$key}->[2]";
    	                print $fh1 "$tmp[0]\t$tmp[1]\t$tmp[2]\t$tmp[3]\t$tmp[4]\t$tmp[5]\t$tmp[6]\t$tmp[7]\t$tmp[8]\t$tmp[9]\t$tmp[10]\t$tmp[11]\t$tmp[12]\t$new_tmp13_main\n";
			print $fh2 "$tmp_supp[0]\t$tmp_supp[1]\t$tmp_supp[2]\t$tmp_supp[3]\t$tmp_supp[4]\t$tmp_supp[5]\t$tmp_supp[6]\t$tmp_supp[7]\t$tmp_supp[8]\t$tmp_supp[9]\t$tmp_supp[10]\t$tmp_supp[11]\t$tmp_supp[12]\t$new_tmp13_supp\n";
		    }
		}
		else
		{
		    my $new_tmp13_main = "$tmp[13]$gene_overlaps_ctx_main{$key}->[1]$gene_overlaps_ctx_main{$key}->[2]";
		    my $new_tmp13_supp = "$tmp_supp[13]$gene_overlaps_ctx_supp{$key}->[1]$gene_overlaps_ctx_supp{$key}->[2]";
                    print $fh1 "$tmp[0]\t$tmp[1]\t$tmp[2]\t$tmp[3]\t$tmp[4]\t$tmp[5]\t$tmp[6]\t$tmp[7]\t$tmp[8]\t$tmp[9]\t$tmp[10]\t$tmp[11]\t$tmp[12]\t$new_tmp13_main\n";
		    print $fh2 "$tmp_supp[0]\t$tmp_supp[1]\t$tmp_supp[2]\t$tmp_supp[3]\t$tmp_supp[4]\t$tmp_supp[5]\t$tmp_supp[6]\t$tmp_supp[7]\t$tmp_supp[8]\t$tmp_supp[9]\t$tmp_supp[10]\t$tmp_supp[11]\t$tmp_supp[12]\t$new_tmp13_supp\n";;	
		}
	    }	

	    $fh1->close();
	    $fh2->close();

	    my $temp_non_overlap_all_but_ctx_main = "$temp_dir/genes.non_overlap.all_but_ctx.main.temp";	
	    my $temp_non_overlap_ctx_main = "$temp_dir/genes.non_overlap.ctx.main.temp";
	    my $temp_non_overlap_all_but_ctx_supp = "$temp_dir/genes.non_overlap.all_but_ctx.supplemental.temp";
	    my $temp_non_overlap_ctx_supp = "$temp_dir/genes.non_overlap.ctx.supplemental.temp";
	    system("$bedtools pairtobed -type notospan -a $temp_all_but_ctx_main -b $ensembl > $temp_non_overlap_all_but_ctx_main");	
	    system("$bedtools pairtobed -type neither -a $temp_ctx_main -b $ensembl > $temp_non_overlap_ctx_main");
	    system("$bedtools pairtobed -type notospan -a $temp_all_but_ctx_supp -b $ensembl > $temp_non_overlap_all_but_ctx_supp");
	    system("$bedtools pairtobed -type neither -a $temp_ctx_supp -b $ensembl > $temp_non_overlap_ctx_supp");
	    
	    # Reworking this part TODO - intergenic, print non-overlap variants back into file, total should be 3614
	    my $temp_merged_anno_genes_file_main = "$temp_dir/temp.merged_anno_genes.main.temp";
	    my $temp_merged_anno_genes_file_supp = "$temp_dir/temp.merged_anno_genes.supplemental.temp";
	    system("cat $temp_genes_next_main $temp_non_overlap_all_but_ctx_main $temp_non_overlap_ctx_main > $temp_merged_anno_genes_file_main");
	    system("cat $temp_genes_next_supp $temp_non_overlap_all_but_ctx_supp $temp_non_overlap_ctx_supp > $temp_merged_anno_genes_file_supp");
	    
	    #Annotate both breakpoints of all variants with closest genes if gene is <=20kb away
	    my $annotate_closest_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'annotate_closest_genes'}";
	    $cmd = "perl $annotate_closest_script -i $temp_merged_anno_genes_file_main -o $merged_anno_file_genes_main -t $temp_dir/closest.bedpe -r $ensembl";
	    print ("$cmd\n");
	    system("$cmd");
	    $cmd = "perl $annotate_closest_script -i $temp_merged_anno_genes_file_supp -o $merged_anno_file_genes_supp -t $temp_dir/closest.bedpe -r $ensembl";
	    print ("$cmd\n");
	    system("$cmd");
	}
        else
        {
            die "Bedpe file $output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.main.bedpe or *.merged.anno.supplemental.bedpe does not exist\n";
        }
    }
}

sub annotate_merged_with_databases
{
    my %config = %{(shift)};
    my $tools = shift;
    my $project_dir = shift;
    my $output_dir = shift;
    my $sample_id = shift;
    my $temp_dir = shift;
    my $truth_bedpe = shift;
    my $build = shift;

    my $data_dir;
    my $dgv;
    my $thouG;
    my $cosmic;
    my $cancer_census;
    my $inhouse;
    my $gap;
    
    if ($build eq "GRCh37") {
	$data_dir = "$config{'general'}{'data_dir_GRCh37'}";
	$cancer_census = "$data_dir/$config{'databases'}{'GRCh37'}{'cancer_census'}";
	$dgv = "$data_dir/$config{'databases'}{'GRCh37'}{'DGV'}";
	$thouG = "$data_dir/$config{'databases'}{'GRCh37'}{'1000G'}";
	$cosmic = "$data_dir/$config{'databases'}{'GRCh37'}{'cosmic'}";
	$inhouse = "$data_dir/$config{'databases'}{'GRCh37'}{'inhouse'}";
	$gap = "$data_dir/$config{'databases'}{'GRCh37'}{'GAP'}";
    }
    elsif ($build eq "GRCh38") {
	$data_dir = "$config{'general'}{'data_dir_GRCh38'}";
	$cancer_census = "$data_dir/$config{'databases'}{'GRCh38'}{'cancer_census'}";
	$dgv = "$data_dir/$config{'databases'}{'GRCh38'}{'DGV'}";
	$thouG = "$data_dir/$config{'databases'}{'GRCh38'}{'1000G'}";
	$cosmic= "$data_dir/$config{'databases'}{'GRCh38'}{'cosmic'}";
	$inhouse = "$data_dir/$config{'databases'}{'GRCh38'}{'inhouse'}";
	$gap = "$data_dir/$config{'databases'}{'GRCh38'}{'GAP'}";
    }
    else {
	die "ERROR: Build not recognized in SV database annotation \n";
    }
    
    my $bedtools = $config{'general'}{'bedtools'};
    my $bedpe_slop = "$config{'parameters'}{'bedpe_databases_slop'}";

    my @tools;
    if ($tools eq "")
    { 
	@tools = split(/,/,$config{'to_run'}{'tools_to_run'});
    }
    else
    {
	@tools = ($tools);
    }

    my $num_cols = 13;
    my $current_tag;

    foreach my $tool (@tools)
    {
	my $merged_anno_file_main = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.main.bedpe";
	my $merged_anno_file_supp = "$output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.supplemental.bedpe";
	#checking for main and supp files
	if ( -e "$merged_anno_file_main" && -e "$merged_anno_file_supp")
	{
	    my %hash_overlaps_main;
            my $fh = new FileHandle;
            $fh->open("$merged_anno_file_main") || die "Cannot open file $merged_anno_file_main for reading\n";
            while (<$fh>)
            {
    	        next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
                for (my $i=0; $i<=$#tmp; $i++)
                {
		    $hash_overlaps_main{$key}->[$i] = $tmp[$i];
                }
            }
            $fh->close();		

	    my %hash_overlaps_supp;
	    $fh->open("$merged_anno_file_supp") || die "Cannot open file $merged_anno_file_supp for reading\n";
	    while (<$fh>)
	    {
		next if ($_ =~ /^#/);
		chomp;
		my @tmp = split(/\t/, $_);
		my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		for (my $i=0; $i<=$#tmp; $i++)
		{
		    $hash_overlaps_supp{$key}->[$i] = $tmp[$i];
		}
	    }
	    $fh->close();

	    foreach my $key (keys %hash_overlaps_main)
            {
		# create 14th column for info
            	$hash_overlaps_main{$key}->[13] = "known=";
            }
	    foreach my $key (keys %hash_overlaps_supp)
            {
		# creat 14th column for info
		$hash_overlaps_supp{$key}->[13] = "known=";
	    }
	    my $with="$temp_dir/tmp.with.bedpe";	

	    #Annotate with databases in bedpe format first. Strand aware overlap.
					
	    #1) Annotate with DGV
	    print "Annotating $merged_anno_file_main with DGV...\n";

	    # keys should be the same btwn main and supp bedpe files because same scoring of breakpoints --> double check this 
	    system("$bedtools pairtopair -type both -slop $bedpe_slop -a $merged_anno_file_main -b $dgv > $with");
	    $current_tag = "DGV";

	    $fh->open("$with") || die "Cannot open file $with for reading\n";
	    my %temp_hash;
	    while (<$fh>)
	    {
		next if ($_ =~ /^#/);
		chomp;
               	my @tmp = split(/\t/, $_);
		my $reciprocal_overlap;
		if ($tmp[0] eq $tmp[3])
		{# Only intra-chromosomal
		    $reciprocal_overlap = check_reciprocal_overlap($tmp[1], $tmp[5], $tmp[1+$num_cols], $tmp[5+$num_cols]);
		}
		else {$reciprocal_overlap = 1;}
               	my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		if (not defined $temp_hash{$key})
                {
		    if ($reciprocal_overlap == 1)
		    {
			$hash_overlaps_main{$key}->[13] .= "$current_tag,";
			$hash_overlaps_supp{$key}->[13] .= "$current_tag,";
			$temp_hash{$key} = 1;
		    }
                }
	    }
	    $fh->close();
	    print "with DGV: ", scalar keys %temp_hash, "\n";
	    undef %temp_hash;
	    

	    #2) Annotate with Coriell
	    #print "Annotating $merged_anno_file_main with Coriell...\n";

            #system("$bedtools pairtopair -type both -slop $bedpe_slop -a $merged_anno_file_main -b $coriell > $with"); 
            #$current_tag = "Coriell";

            #$fh->open("$with") || die "Cannot open file $with for reading\n";
            #while (<$fh>)
            #{
           # 	next if ($_ =~ /^#/);
            #    chomp;
            #    my @tmp = split(/\t/, $_);
	    #    my $reciprocal_overlap;
	    #    if ($tmp[0] eq $tmp[3])
	    #    {
#	             $reciprocal_overlap = check_reciprocal_overlap($tmp[1], $tmp[5], $tmp[1+$num_cols], $tmp[5+$num_cols]);
#		}
#		else {$reciprocal_overlap = 1;}
#                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
#		if (not defined $temp_hash{$key})
#                {
#		    if ($reciprocal_overlap == 1)
#                    {
#                        $hash_overlaps_main{$key}->[13] .= "$current_tag,";
#			 $hash_overlaps_supp{$key}->[13] .= "$current_tag,";
#                        $temp_hash{$key} = 1; 
#                    }
#		}
 #           }
 #           $fh->close();
#	    print "with Coriell: ", scalar keys %temp_hash, "\n";
#	    undef %temp_hash;						
	    
	    
            #3) Annotate with 1000G
	    print "Annotating $merged_anno_file_main with 1000 Genomes...\n";

            system("$bedtools pairtopair -type both -slop $bedpe_slop -a $merged_anno_file_main -b $thouG > $with"); 
            $current_tag = "1000G";

            $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
              	next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
		my $reciprocal_overlap;
		if ($tmp[0] eq $tmp[3])
		{
		    $reciprocal_overlap = check_reciprocal_overlap($tmp[1], $tmp[5], $tmp[1+$num_cols], $tmp[5+$num_cols]);
		}
		else {$reciprocal_overlap = 1;}
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		if (not defined $temp_hash{$key})
                {
		    if ($reciprocal_overlap == 1)
                    {
                        $hash_overlaps_main{$key}->[13] .= "$current_tag,";
			$hash_overlaps_supp{$key}->[13] .= "$current_tag,";
			$temp_hash{$key} = 1;
		    }
		}
            }
            $fh->close();
	    print "with 1000G: ", scalar keys %temp_hash, "\n";
	    undef %temp_hash;
	    

	    #4) Annotate with blacklist
	    my $inhouse_cutoff = "$config{'parameters'}{'inhouse_cutoff'}";
	    
	    if( $config{'flags'}{'do_inhouse'} eq "1")
            {
            	print "Annotating $merged_anno_file_main with inhouse DB...\n";

		my $bedpe_inhouse_slop = "$config{'parameters'}{'bedpe_inhouse_slop'}";
                system("$bedtools pairtopair -type both -slop $bedpe_inhouse_slop -a $merged_anno_file_main -b $inhouse > $with"); 
                $current_tag = "inHouse";

                $fh->open("$with") || die "Cannot open file $with for reading\n";
                while (<$fh>)
                {
                    next if ($_ =~ /^#/);
                    chomp;
                    my @tmp = split(/\t/, $_);
		    my $reciprocal_overlap;
		    if ($tmp[0] eq $tmp[3])
		    {
			$reciprocal_overlap = check_reciprocal_overlap($tmp[1], $tmp[5], $tmp[1+$num_cols], $tmp[5+$num_cols]);
		    }
		    else {$reciprocal_overlap = 1;}
                    my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		    if (not defined $temp_hash{$key})
                    { 
			if ($reciprocal_overlap == 1)
	                {
			    #last column of tmp will have # of sample overlap from blacklist
			    my $inhouse_sample_overlap = $tmp[$#tmp];
			    if ($inhouse_sample_overlap >= $inhouse_cutoff) {
				$hash_overlaps_main{$key}->[13] .= "$current_tag=$inhouse_sample_overlap,";
				$hash_overlaps_supp{$key}->[13] .= "$current_tag=$inhouse_sample_overlap,";
				$temp_hash{$key} = 1;
			    }
        	        }
                    }
                }
                $fh->close();
		print "with inHouse: ", scalar keys %temp_hash, "\n";
		undef %temp_hash;
            }

	    #5) Annotate with truth set, if available
	    if ($truth_bedpe ne "")
            {
		print "Annotating $merged_anno_file_main with truth set...\n";

                system("$bedtools pairtopair -type both -slop $bedpe_slop -a $merged_anno_file_main -b $truth_bedpe > $with"); 
                $current_tag = "truth";

                $fh->open("$with") || die "Cannot open file $with for reading\n";
                while (<$fh>)
                {
                    next if ($_ =~ /^#/);
                    chomp;
                    my @tmp = split(/\t/, $_);
		    my $reciprocal_overlap;
		    if ($tmp[0] eq $tmp[3])
		    {
			$reciprocal_overlap = check_reciprocal_overlap($tmp[1], $tmp[5], $tmp[1+$num_cols], $tmp[5+$num_cols]);
		    }
		    else {$reciprocal_overlap = 1;}
                    my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		    if (not defined $temp_hash{$key})
                    {
			if ($reciprocal_overlap == 1)
	                {
    	                    $hash_overlaps_main{$key}->[13] .= "$current_tag,";
			    $hash_overlaps_supp{$key}->[13] .= "$current_tag,";
			    $temp_hash{$key} = 1;
        	        }
                    }
                }
                $fh->close();
		print "with truth: ", scalar keys %temp_hash, "\n";
	        undef %temp_hash;
            }

	    ####Individual categories start now .... remove trailing comma
	    foreach my $key (sort keys %hash_overlaps_main)
            {
            	$hash_overlaps_main{$key}->[13] =~ s/,+$//;
	    }
	    foreach my $key (sort keys %hash_overlaps_supp)
	    {
		$hash_overlaps_supp{$key}->[13] =~ s/,+$//;
	    }
					
	    #Still on databases in bedpe format
	    #6) Annotate with COSMIC	
	    print "Annotating $merged_anno_file_main with COSMIC...\n";
						
	    system("$bedtools pairtopair -type both -slop $bedpe_slop -is -a $merged_anno_file_main -b $cosmic > $with"); 
	    $current_tag = "COSMIC";

	    $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
               	next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
		my $reciprocal_overlap;
		if ($tmp[0] eq $tmp[3])
	        {
		    $reciprocal_overlap = check_reciprocal_overlap($tmp[1], $tmp[5], $tmp[1+$num_cols], $tmp[5+$num_cols]);
		}
		else {$reciprocal_overlap = 1;}
            	my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		if (not defined $temp_hash{$key})
		{
		    if ($reciprocal_overlap == 1)
		    {
			$hash_overlaps_main{$key}->[13] .= ";$current_tag";
			$hash_overlaps_supp{$key}->[13] .= ";$current_tag";
			$temp_hash{$key} = 1;
		    }
		}
            }
            $fh->close();
	    print "with COSMIC: ", scalar keys %temp_hash, "\n";
	    undef %temp_hash;
							
	    foreach my $key (sort keys %hash_overlaps_main)
	    {
		$hash_overlaps_main{$key}->[13] =~ s/,+$//;
            }
	    foreach my $key (sort keys %hash_overlaps_supp)
	    {
		$hash_overlaps_supp{$key}->[13] =~ s/,+$//;
	    }

	    #Start annotating with databases in bed format

	    #1) Annotate with GAP
	    #everything but CTX - ospan, no slop
	    #CTX - just breakpoints, "either", no slop

	    my $temp_all_but_ctx = "$temp_dir/temp_all_but_ctx.temp";
	    my $temp_ctx = "$temp_dir/temp_ctx.temp";
		
	    my $cmd = "awk \'\$1 == \$4\' $merged_anno_file_main > $temp_all_but_ctx";
	    system($cmd);

	    $cmd = "awk \'\$1 != \$4\' $merged_anno_file_main > $temp_ctx";
	    system($cmd);	

	    print "Annotating $temp_all_but_ctx and $temp_ctx with gap regions...\n";

	    #Ospan
            system("$bedtools pairtobed -type ospan -a $temp_all_but_ctx -b $gap > $with");
            $current_tag = "gap";

            $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
            	next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		if (not defined $temp_hash{$key})
                {
		    $hash_overlaps_main{$key}->[13] .= ";$current_tag";
		    $hash_overlaps_supp{$key}->[13] .= ";$current_tag";
		    $temp_hash{$key} = 1;
		}
            }
            $fh->close();
	    print "with GAP, all but CTX: ", scalar keys %temp_hash, "\n";					
	    undef %temp_hash;

	    #either
	    system("$bedtools pairtobed -type either -a $temp_ctx -b $gap > $with");

            $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
            	next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
                if (not defined $temp_hash{$key})
                {
		    $hash_overlaps_main{$key}->[13] .= ";$current_tag";
		    $hash_overlaps_supp{$key}->[13] .= ";$current_tag";
                    $temp_hash{$key} = 1;
                }
            }
            $fh->close();
            print "with GAP, CTX: ", scalar keys %temp_hash, "\n";
            undef %temp_hash;

	    #2) Annotate with Cancer Census, just like refseq 
	    #everything but CTX - ospan, no slop
            #CTX - just breakpoints, "either", no slop

	    #Temp files already created
            print "Annotating $temp_all_but_ctx and $temp_ctx with Cancer Census...\n";

	    #Ospan
	    system("$bedtools pairtobed -type ospan -a $temp_all_but_ctx -b $cancer_census > $with");
            $current_tag = "Cancer_census";

            $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
               	next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
		if (not defined $temp_hash{$key})
                {
		    $hash_overlaps_main{$key}->[13] .= ";$current_tag=$tmp[$#tmp-1],";
		    $hash_overlaps_supp{$key}->[13] .= ";$current_tag=$tmp[$#tmp-1],";
		    
		    $temp_hash{$key} = 1;
		}
		else
		{
		    if ($hash_overlaps_main{$key}->[13] !~ /\Q$tmp[$#tmp-1]\E/)
		    {
			$hash_overlaps_main{$key}->[13] .= "$tmp[$#tmp-1],";
		    }
		    if ($hash_overlaps_supp{$key}->[13] !~ /\Q$tmp[$#tmp-1]\E/)
		    {
			$hash_overlaps_supp{$key}->[13] .= "$tmp[$#tmp-1],";
		    }
		}
            }
            $fh->close();
	    print "with Cancer Census, all but CTX: ", scalar keys %temp_hash, "\n";
	    undef %temp_hash;
					
	    #either
            system("$bedtools pairtobed -type either -a $temp_ctx -b $cancer_census > $with");
	
	    $fh->open("$with") || die "Cannot open file $with for reading\n";
            while (<$fh>)
            {
                next if ($_ =~ /^#/);
                chomp;
                my @tmp = split(/\t/, $_);
                my $key = "$tmp[0].$tmp[1].$tmp[2].$tmp[3].$tmp[4].$tmp[5]";
                if (not defined $temp_hash{$key})
                {
                    $hash_overlaps_main{$key}->[13] .= ";$current_tag=$tmp[$#tmp-1],";
		    $hash_overlaps_supp{$key}->[13] .= ";$current_tag=$tmp[$#tmp-1],";
                    $temp_hash{$key} = 1;
		}
		else
                {
		    if ($hash_overlaps_main{$key}->[13] !~ /\Q$tmp[$#tmp-1]\E/)
                    {
                    	$hash_overlaps_main{$key}->[13] .= "$tmp[$#tmp-1],";
                    }
		    if ($hash_overlaps_supp{$key}->[13] !~ /\Q$tmp[$#tmp-1]\E/)
		    {
			$hash_overlaps_supp{$key}->[13] .= "$tmp[$#tmp-1],";
		    }
                }
            }
            $fh->close();
            print "with Cancer Census, CTX: ", scalar keys %temp_hash, "\n";
            undef %temp_hash;
					
	    foreach my $key (sort keys %hash_overlaps_main)
            {
		$hash_overlaps_main{$key}->[13] =~ s/,+$//;
            }
	    foreach my $key (sort keys %hash_overlaps_supp)
	    {
		$hash_overlaps_supp{$key}->[13] =~ s/,+$//;
	    }

	    #Done annotating, write to final file 
	    $fh->open(">$merged_anno_file_main") || die "Cannot open file $merged_anno_file_main for writing\n";
            foreach my $key (sort keys %hash_overlaps_main)
            {
                $hash_overlaps_main{$key}->[13] =~ s/,+$//;
		$hash_overlaps_main{$key}->[13] =~ s/;$//;
                print $fh "$hash_overlaps_main{$key}->[0]\t$hash_overlaps_main{$key}->[1]\t$hash_overlaps_main{$key}->[2]\t$hash_overlaps_main{$key}->[3]\t$hash_overlaps_main{$key}->[4]\t$hash_overlaps_main{$key}->[5]\t$hash_overlaps_main{$key}->[6]\t$hash_overlaps_main{$key}->[7]\t$hash_overlaps_main{$key}->[8]\t$hash_overlaps_main{$key}->[9]\t$hash_overlaps_main{$key}->[10]\t$hash_overlaps_main{$key}->[11]\t$hash_overlaps_main{$key}->[12]\t$hash_overlaps_main{$key}->[13]\n";
            }
            $fh->close();
	    $fh->open(">$merged_anno_file_supp") || die "Cannot open file $merged_anno_file_supp for writing\n";
	    foreach my $key (sort keys %hash_overlaps_supp)
	    {
		$hash_overlaps_supp{$key}->[13] =~ s/,+$//;
		$hash_overlaps_supp{$key}->[13] =~ s/;$//;
		print $fh "$hash_overlaps_supp{$key}->[0]\t$hash_overlaps_supp{$key}->[1]\t$hash_overlaps_supp{$key}->[2]\t$hash_overlaps_supp{$key}->[3]\t$hash_overlaps_supp{$key}->[4]\t$hash_overlaps_supp{$key}->[5]\t$hash_overlaps_supp{$key}->[6]\t$hash_overlaps_supp{$key}->[7]\t$hash_overlaps_supp{$key}->[8]\t$hash_overlaps_supp{$key}->[9]\t$hash_overlaps_supp{$key}->[10]\t$hash_overlaps_supp{$key}->[11]\t$hash_overlaps_supp{$key}->[12]\t$hash_overlaps_supp{$key}->[13]\n";
	    }
	}
        else
        {
	    die "Bedpe file $output_dir/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.merged.anno.main.bedpe or *.merged.anno.supplemental.bedpe does not exist\n";
        }
    }
}

sub check_reciprocal_overlap
{
    my $start1 = shift;
    my $end1 = shift;
    my $start2 = shift;
    my $end2 = shift;

    # make sure overlap preserves orientation and has at least 50% reciprocal overlap
    # assume intrachromosomal event
    my $len1 = $end1 - $start1;
    my $len2 = $end2 - $start2;
    my $maxBegin = $start1;
    ($start2 < $maxBegin) or $maxBegin = $start2;
    my $minEnd = $end1;
    ($end2 > $minEnd) or $minEnd = $end2;
    my $intersectlen = $minEnd - $maxBegin;
    # at least 50% reciprocal
    if (($intersectlen * 2.0)/($len1+$len2) >= 0.5)
    {
	return 1;
    }
    else
    {
	return 0;
    }
}

sub setup_dir_and_copy_bed
{
    my %config = %{(shift)};
    my @sample_pairings = @{+shift};
    my $project_dir = shift;
    my $output_dir = shift;
    my $cnv_dir = shift;
    my $temp_dir = shift;

    my $sample_id;
    my $cmd;
    my $normal;
    my $bedtools = $config{'general'}{'bedtools'};

    my %per_sample;
    my %per_sample_supp;
    my %f_per_sample;
    my %f_per_sample_supp;
	
    #Per sample
    foreach my $i (@sample_pairings)
    {
        mkpath("$output_dir/$i");
        mkpath("$output_dir/$i/bedpe");
        mkpath("$output_dir/$i/qc");

        mkpath("$cnv_dir/$i");
        mkpath("$cnv_dir/$i/bed");
        mkpath("$cnv_dir/$i/qc");
	    
	# creating 2 merged files: main and supplementary
	$per_sample{$i} = "$output_dir/$i/$i.meta.merged.main.bedpe";
	$per_sample_supp{$i} = "$output_dir/$i/$i.meta.merged.supplemental.bedpe";
	$f_per_sample{$i} = new FileHandle;
	$f_per_sample_supp{$i} = new FileHandle;
	$f_per_sample{$i}->open(">$per_sample{$i}") || die "Cannot open file $per_sample{$i} for writing\n";
	$f_per_sample_supp{$i}->open(">$per_sample_supp{$i}") || die "Cannot open file $per_sample_supp{$i} for writing\n";
    }

	
    foreach my $pair (@sample_pairings)
    {#for each sample
	$sample_id = $pair;
	#my $input_dir ="$project_dir/Somatic_analysis/$sample_id/";
	my $input_dir;
	if ("$config{'general'}{'somatic_analysis_dir'}" ne "") {
	    my $input_dir_custom = "$project_dir/$config{'general'}{'somatic_analysis_dir'}/Somatic_analysis/$sample_id/";
	    if ( -e $input_dir_custom) {
		$input_dir = $input_dir_custom;
		print "Choosing custom Somatic analysis directory... $input_dir \n";
	    }
	    else {
		die "Can't find custom Somatic analysis directory \n";
	    }
	}
	else {
	    if ( -e "$project_dir/Somatic_analysis/$sample_id/" ) {
		$input_dir = "$project_dir/Somatic_analysis/$sample_id/";
		print "Choosing ER Somatic analysis directory... \n";
	    }
	    elsif ( -e "$project_dir/compbio/Somatic_analysis/$sample_id/" ) {
		$input_dir = "$project_dir/compbio/Somatic_analysis/$sample_id/";
		print "Choosing kancero (compbio) Somatic analysis directory... \n";
	    }
	    else {
		die "Can't find Somatic analysis directory \n";
	    }
	}
    
	my @tools = split(/,/,$config{'to_run'}{'tools_to_run'});
		
	foreach (@tools) {
	#for each tool
	#Creating individual tool bedpe files and then merged files
	    when('bicseq2') {
		my $cmd;
		my $tool = "bicseq2";
		# testing new directory structure
		my $input_file = "$input_dir/$config{'to_run'}{'dir_names'}{$tool}/$sample_id.$config{'to_run'}{'file_names'}{$tool}"; 
		my $bed_file = "$cnv_dir/$sample_id/bed/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.bed";
		if (-e $input_file)
		{
		    my $conv_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'input_to_bed'}{'bicseq2'}";
		    $cmd = "perl $conv_script -sv $input_file -output_bed $bed_file";
		    system($cmd);
		}
		else {die "File $input_file does not exist\n";}
	    }
	    when('manta') {
		my $cmd;
		my $tool = "manta";
		my $fh = new FileHandle;
		my $fh2 = new FileHandle;
		# testing new directory structure
		my $input_file = "$input_dir/$config{'to_run'}{'dir_names'}{$tool}/$sample_id.$config{'to_run'}{'file_names'}{$tool}"; 
		my $bedpe_file = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.bedpe";
		if (-e $input_file){
		    my $conv_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'input_to_bedpe'}{'manta'}";
		    $cmd = "perl $conv_script -vcf $input_file -output_bedpe $bedpe_file";
		    system($cmd);
		    my $bedpe_main = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.main.bedpe"; 
		    $fh->open("$bedpe_main") || die "Cannot open $bedpe_main for reading\n";
		    while (<$fh>){
			next if ($_ =~ /^\#/);
			chomp;
			print {$f_per_sample{$sample_id}} "$_\t$tool\t$sample_id\n"; 
		    }
		    $fh->close();
		    my $bedpe_supp = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.supplemental.bedpe";
		    $fh2->open("$bedpe_supp") || die "Cannot open $bedpe_supp for reading\n";
		    while (<$fh2>) {
			next if ($_ =~ /^\#/);
			chomp;
			print {$f_per_sample_supp{$sample_id}} "$_\t$tool\t$sample_id\n"; 
		    }
		    $fh2->close();
		}
		else {die "File $input_file does not exist\n";}
	    }
	    when('lumpy') {
		my $cmd;
		my $tool = "lumpy";
		my $fh = new FileHandle;
		my $fh2 = new FileHandle;
		# testing new directory structure
		my $input_file = "$input_dir/$config{'to_run'}{'dir_names'}{$tool}/$sample_id.$config{'to_run'}{'file_names'}{$tool}"; 
		my $bedpe_file = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.bedpe";
		if (-e $input_file){
		    my $conv_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'input_to_bedpe'}{'lumpy'}";
		    $cmd = "perl $conv_script -vcf $input_file -output_bedpe $bedpe_file";
		    system($cmd);
		    my $bedpe_main = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.main.bedpe"; 
		    $fh->open("$bedpe_main") || die "Cannot open $bedpe_main for reading\n";
		    while (<$fh>){
			next if ($_ =~ /^\#/);
			chomp;
			print {$f_per_sample{$sample_id}} "$_\t$tool\t$sample_id\n";  
		    }
		    $fh->close();
		    my $bedpe_supp = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.supplemental.bedpe"; 
		    $fh2->open("$bedpe_supp") || die "Cannot open $bedpe_supp for reading\n";
		    while (<$fh2>) {
			next if ($_ =~ /^\#/);
			chomp;
			print {$f_per_sample_supp{$sample_id}} "$_\t$tool\t$sample_id\n"; 
		    }
		    $fh2->close();
		}
		else {die "File $input_file does not exist\n";}	
	    }
	    when('svaba') {
		my $cmd;
		my $tool = "svaba";
		my $fh = new FileHandle;
		my $fh2 = new FileHandle;
		# testing new directory structure
		my $input_file = "$input_dir/$config{'to_run'}{'dir_names'}{$tool}/$sample_id.$config{'to_run'}{'file_names'}{$tool}";
	        my $bedpe_file = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.bedpe";
		if (-e $input_file){
		    my $conv_script = "$config{'general'}{'scripts_dir'}/$config{'to_run'}{'scripts'}{'input_to_bedpe'}{'svaba'}";
		    $cmd = "perl $conv_script -vcf $input_file -output_bedpe $bedpe_file";
		    system($cmd);
		    my $bedpe_main = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.main.bedpe";
		    $fh->open("$bedpe_main") || die "Cannot open $bedpe_main for reading\n";
		    while (<$fh>){
			next if ($_ =~ /^\#/);
			chomp;
		        print {$f_per_sample{$sample_id}} "$_\t$tool\t$sample_id\n";
		    }
		    $fh->close();
		    my $bedpe_supp = "$output_dir/$sample_id/bedpe/$sample_id.$config{'to_run'}{'tool_tags'}{$tool}.supplemental.bedpe"; 
		    $fh2->open("$bedpe_supp") || die "Cannot open $bedpe_supp for reading\n";
		    while (<$fh2>) {
			next if ($_ =~ /^\#/);
			chomp;
			print {$f_per_sample_supp{$sample_id}} "$_\t$tool\t$sample_id\n"; 
		    }
		    $fh2->close();
		}
		else {die "File $input_file does not exist\n";}
	    }
	    default {
	        print "Tool $_ does not exist\n";
	    }
        }
    }
    foreach my $j (@sample_pairings)
    {
        $f_per_sample{$j}->close();
        $f_per_sample_supp{$j}->close();
    } 
}

sub GetSampleInfo
{
    my ($f_in) = shift;
    my $fh = new FileHandle;
    $fh->open($f_in) || die "Cannot open file $f_in for reading\n\n";

    my @sample_pairs;
	
    while (<$fh>)
    {
	chomp;
	if ($_ =~ /^\#/) { next; }
	my @col = split /\s+/, $_;
        my $tumor = $col[0];
	my $normal = $col[1];
	my $sample_pair = "$tumor--$normal";
	push(@sample_pairs, $sample_pair);
    }
    $fh->close();
    return (\@sample_pairs);
}

sub check_input
{
	my $opt = shift;
	my $config = shift;
	my @ret_array;

	my $annot_pipeline_dir = "";
	if (defined ($opt->{'annotation_pipeline_dir'})) { $annot_pipeline_dir = $opt->{'annotation_pipeline_dir'}; }
	elsif ($config->{'general'}{'annotation_pipeline_dir'} ne "") { $annot_pipeline_dir = $config->{'general'}{'annotation_pipeline_dir'};	}
	else { die "No annotation pipeline directory specified\n"; }	

	my $project_dir = "";
	if (defined ($opt->{'project_dir'})) { $project_dir = $opt->{'project_dir'}; }
    elsif ($config->{'general'}{'project_dir'} ne "") { $project_dir = $config->{'general'}{'project_dir'}; }
    else { die "No project directory specified\n"; }

	my $output_dir = "";
	if (defined ($opt->{'output_dir'})) { $output_dir = $opt->{'output_dir'}; }
    elsif ($config->{'general'}{'output_dir'} ne "") { $output_dir = $config->{'general'}{'output_dir'}; }
    else { die "No output directory specified\n"; }

	my $read_len = "";
	if (defined ($opt->{'read_len'})) { $read_len = $opt->{'read_len'}; }
    elsif ($config->{'sample'}{'readlength'} ne "") { $read_len = $config->{'sample'}{'readlength'}; }
	else { die "No readlength specified\n"; }

	my $tn_file = "";
	if (defined ($opt->{'tn_file'})) { $tn_file = $opt->{'tn_file'}; }
    elsif ($config->{'general'}{'metadata_tn_pairs'} ne "") { $tn_file = "$project_dir/$config->{'general'}{'metadata_tn_pairs'}"; }
    else { die "No tumor normal pairing info specified\n"; }

	### NEW -- genome build
	my $build = "";
	if (defined ($opt->{'build'})) { $build = $opt->{'build'}; }
	elsif ($config->{'general'}{'build'} ne "") { $build = "$project_dir/$config->{'general'}{'build'}"; }
	else { die "No build specified\n"; }
	
	my $truth_flag = "";
	if ($config->{'flags'}{'do_truth'} eq "1" and defined ($opt->{'truth_bedpe'})) {$truth_flag = "1";}
	elsif ($config->{'flags'}{'do_truth'} eq "0" and defined ($opt->{'truth_bedpe'})) {$truth_flag = "1";}
	elsif ($config->{'flags'}{'do_truth'} eq "1" and not defined ($opt->{'truth_bedpe'})) { die "Specify truth file, or change do_truth flag to 0\n"; }
	else {$truth_flag = "0";}

	@ret_array = ($annot_pipeline_dir, $project_dir, $output_dir, $read_len, $tn_file, $build, $truth_flag);
}

=head1 NAME

annotation_pipeline_somatic.pl - Create, annotate and filter post structural variant calling bed files

=head1 SYNOPSIS

B<annotation_pipeline_somatic.pl> B<-c|--config_file> B<-a|--annotation_pipeline_dir> B<-p|--project_dir> B<-o|--output_dir> B<-r|--read_len> B<-n|--tn_file> B<-b|--build> B<-w|--wes (WES CNV, optional)> B<-t|--truth_bedpe (optional)> B<-s|--stop_flag (optional)>
