 sampleMANUAL
 ============

Table of Contents  
=================
  * [Running cancer pre-processing pipeline (ER + manually)](#pre-processing) 
  	* Running the CA panel pre-processing pipeline (manually)
  	* Running the PDX preprocessing pipeline
  * [Running QC report generation](#qc_report)
  * [Running concordance and contamination checking](#concordance_contamination)
  * [Additional steps for projects with contemporary normal](#additional_steps)
  * [Running the somatic SV calling pipeline](#sv_calling)
  * [Running the somatic SV annotation pipeline incl. SV sample reports](#sv_annotation)
  * [Running the somatic variant calling pipeline (SV and CNV included for v6)](#pipeline_run)
  * [Running sample and project report generation](#reports)
  * [Delivering SNV/indel and SV/CNV results](#delivery)
  * [Filtering Germline variants](#filter_germline)
  * [Project tracking](#project_tracking)
  * [Slide Deck generation](#slide_deck)
  * [Additional steps for cancer alliance / GBM projects](#additional_CA)
  * [Running ASCAT](#ascat)
  * [Running autocorrelation](#autocorrelation)
  * [Running ABSOLUTE](#absolute)
  * [Appendix](#appendix)
  	* [File formats: tumor_normal_pairs file](#format_tumor_normal_pairs)
	* [GitHub best practices](#github)
	* [Use Kancero to plot cluster usage](#kancero_usage)
	* [Run Kancero on partly delivered directories](#kancero_other_projects)
	* [Use Kancero to list available resources](#kancero_list)
	* [Preprocess outside FASTQs](#kancero_header)
	* [Kancero and the new directory structure](#directory_structure)


<a name="pre-processing"/>


1.Cancer pre-processing pipeline
==================================


Almost all projects go through pre-processing pipeline in ER before we even hear about the projects. So for someone in bioinformatics to have to run this/request ER to run this pipeline is going to be very rare. However, if you do have to run the cancer pre-processing pipeline, you need sample FASTQ files.


It’s easiest to copy or link original FASTQ files to the `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/compbio/fastq` directories. Software engineering do not prefer links, so if you want to run pre-processing through ER, do not use links.


<a name="pipeline_pre-process_help"/>


```
# kancero preprocessing menu for v6 pipeline
usage: kancero6 pipeline pre-process [-h] [-p] [-s] [-g3] [--TN_file TN_FILE]
                                     [--genome {Human_GRCh37,Human_GRCh37_decoy,Human_GRCh38_full_analysis_set_plus_decoy_hla,Mouse_GRCm38_mm10,Rat_Rnor_6_0}]
                                     --library {WGS,Exome}
                                     [--interval-list INTERVAL_LIST]
                                     [--padding PADDING] [--out_dir OUT_DIR]
                                     [--read_length READ_LENGTH]
                                     [--substr SUBSTR] [--header HEADER]
                                     [--trim TRIM] [--pdx PDX]
                                     [--q_project Q_PROJECT]

optional arguments:
  -h, --help            show this help message and exit
  -p, --port            Create a log to using when porting
  -s, --spark           Run GATK4 with Spark where possible
  -g3, --gatk3          Run GATK3.5 with where possible
  --TN_file TN_FILE
  --genome {Human_GRCh37,Human_GRCh37_decoy,Human_GRCh38_full_analysis_set_plus_decoy_hla,Mouse_GRCm38_mm10,Rat_Rnor_6_0}
  --library {WGS,Exome}
  --interval-list INTERVAL_LIST
                        File basename
  --padding PADDING     Interval padding [default=200]
  --out_dir OUT_DIR     Project name for output on cluster
  --read_length READ_LENGTH
  --substr SUBSTR       Substring indicating read one vs 2.Must use 1 or 2
                        once to indicate read pair. Must also exist in the
                        last section of the filename after spliting the
                        filename at underscores.[default=.R1]
  --header HEADER       Use the header rather than filename for lane and
                        flowcell information [default=False]
  --trim TRIM           Trim adapters from FASTQ files standard from Exome []
  --pdx PDX             Remove mouse reads from FASTQ. Use for patient derived
                        xenographs (PDX) projects. [default=False]
  --q_project Q_PROJECT
                        Project name for cluster
```

#### Cases
  * Case1: Starting with original FASTQ files for samples sequenced in-house
Ask Production Help to copy the appropriate FASTQ files to the project directory. You can ask Project managers for location of original fastq files.
  * Case2: Starting with modified FASTQ files (e.g. after adapter trimming or mouse filtering)
Copy or move (or link) the final FASTQ files to the appropriate `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/compbio/fastq` directories
  * Case3: Starting from external FASTQ files
Make sure you have separate files for R1 and R2 fastqs, with suffix R1.fastq.gz and R2.fastq.gz
Copy/move(/link) FASTQ files to appropriate `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/compbio/fastq` directories. Note that kancero can accept alternate fastq suffixes as long as they are the same except for the digit `1` or `2`. Use the `--substr` flag e.g. `--substr .read.1`.
  * Case4: Starting from bam files
Request Production Help to run bam to fastq
Copy/move(/link) FASTQ files created to appropriate `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/fastq` directories


#### Examples
  * [Kancero for v6 (WGS and Exome)](#kancero_wgs_exome)
  * [East River (WGS and Exome)](#er_wgs_exome)
  * [CA panel pre-processing pipeline (manually will not work in new directories)](#CA_panel)
  * [Kancero for v6 PDX preprocessing pipeline](#kancero_pdx_for_v6)
  * [PDX preprocessing pipeline for v5B (manually will not work in new directories)](#kancero_pdx_for_v5B)



<a name="kancero_wgs_exome"/>

##### Kancero for v6 (WGS and Exome)


The manual pipeline runs bwa-mem, Novosort, GATK4 BQSR and fixmate, flagstat, etc. qc scripts. Use the git branch staging.


The script expects FASTQ files in `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/compbio/fastq` or `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/fastq`  directory. It also expects the FASTQ filenames to follow the following naming convention:


`<SAMPLE_NAME>_<INDEX>_<FLOWCELL>_<LANE>_*.R?.fastq.gz`
	
	
 Example: 


`CTG-0435-D_AGCACCTC-_BC7JV4ANXX_L005_001.R1.fastq.gz` or `CTG-0435-D_AGCACCTC-_BC7JV4ANXX_L005_001.filtered.R1.fastq.gz`


If you do not have this structure you can use the `--header` to attempt to gather the needed information from the read header lines (e.g. when reprocessing TCGA data). Use the `--substr` flag to indicate a different read suffix. See the [pipeline pre-process help menu](#pipeline_pre-process_help) for more information.


```
# Exome
kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--out /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome_testing \
--trim True \
--padding 200 \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--out /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome_testing
 ```


<a name="er_wgs_exome"/>


##### ER (WGS, Exome)


Send an e-mail to Production Help with the following information:


  * Project directory - Specify project directory with full path
Samples to run pre-processing pipeline on - If you want to run joint indel realignment pipeline, make sure you have the correct tumor-normal pairing information. You can save this information to a file (e.g. `<PROJECT_DIR>/compbi/metadata/tumor_normal_pairs.txt`) and include path of the file in the e-mail. If there are a tumor-only (or normal-only) samples in the project, make sure to mention that in the e-mail. 
  * FASTQ file location - If you followed the instructions above and copied or moved FASTQ files to the `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/fastq` directory, mention that in the e-mail.
  * If you are re-running pre-processing on a sample for any reason, mention the original project directory and/or pre-processing ticket number
  * Interval file (exome/panel project only):
  * If it’s an exome project, mention the name of the interval file to be used. If you want to use a new interval list, you will first have to create a .interval_list file (see files in pipelines/somatic/data/interval_lists/ for example), and send that file to Production Help


<a name="CA_panel"/>


##### CA panel pre-processing pipeline (manually will not work in new directories)
(git: pipelines/somatic/preprocess/panels)


```
# HELP MENU
usage: preprocess_CA_panel_project.py [-h] [--repository REPOSITORY] [--interval_list INTERVAL_LIST] [--run_bqsr] [--clip_overlap]
                                      [--post_markdup_only] [--genome GENOME]
                                      PROJECT_DIR

Run pre-processing pipeline on somatic WGS or Exome project

positional arguments:
  PROJECT_DIR                    Project directory

optional arguments:
  -h, --help                     show this help message and exit
  --repository REPOSITORY        path to pipelines/somatic directory (default: /gpfs/commons/home/jshelton/pipelines/somatic/preprocess)
  --interval_list INTERVAL_LIST  Interval list file (for exome projects) (default: None)
  --run_bqsr                     Enable BQSR. (default: False)
  --clip_overlap                 Enable overlap clipping for exome projects. (default: False)
  --post_markdup_only            Skips alignment,addRG,merge and markdup steps and directly starts indel-realignment on existing *.dedup.bam files
                                 (default: False)
  --genome GENOME                Genome reference (should match what is in json file) (default: None)
```


The pipeline runs bwa-mem, indel realignment (jointly if same participant IDs used for multiple samples (see below)), downsampling to 1000x coverage and picard, flagstat, etc. qc scripts. 
The pipeline does not run: mark duplicates, bqsr and clipping

Steps:
1. The script expects FASTQ files in `<PROJECT_DIR>/Sample_<SAMPLE_NAME>/fastq` directory. It also expects the FASTQ file names have to follow the following naming convention
`<SAMPLE_NAME>_<INDEX>_<FLOWCELL>_<LANE>_*.R?.fastq.gz`
Example: 
`CTG-0435-D_AGCACCTC-_BC7JV4ANXX_L005_001.R1.fastq.gz` or `CTG-0435-D_AGCACCTC-_BC7JV4ANXX_L005_001.filtered.R1.fastq.gz`
If you don’t know the INDEX or FLOWCELL Ids, use any string. 
2. Create a tab-delimited file called sample_info.txt in the <PROJECT_DIR>/metadata folder. This file should have at least two columns: 1. Sample name and 2. Participant ID. All samples with the same participant ID will be jointly indel realigned. 

3. Run 


```
# Example run
pipelines/somatic/preprocess/panels/preprocess_CA_panel_project.py \
--interval_list ilmn_truseq_GRCh38_full_analysis_set_plus_decoy_hla \
--genome GRCh38_full_analysis_set_plus_decoy_hla \
/nfs/sweng/validation/data/analysis/NYGC/myproject_Panel \
--clip_overlap
```


<a name="kancero_pdx_for_v6"/>


##### Kancero PDX preprocessing pipeline for v6

The pipeline first filters by aligning with bwa-aln to a joint Human/mouse reference.  Subsequently, it extracts all read pairs from the bam that either don’t map or for which at least one of the mates maps against human. Then it aligns filtered reads with bwa-mem,  Novosort, GATK4 BQSR and fixmate, flagstat, etc. qc scripts. The pipeline does not run: mark duplicates, bqsr and clipping. Filtered reads have `mmu_filtered` added to the fastq filename.


```
# Exome
kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--out /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome_testing \
--trim True \
--padding 200 \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla \
--pdx True

# WGS
kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--out /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome_testing \
--pdx True
 ```
 
 <a name="kancero_pdx_for_v5B"/>
 
 
##### PDX preprocessing pipeline for v5B (manually will not work in new directories)


(git: pipelines/pdx)


General description:
Starting with the raw fastqs in `Sample_SAMPLE/fastq`, the pipeline maps against the joint reference of mouse and human. Subsequently, it extracts all read pairs from the bam that either don’t map or for which at least one of the mates maps against human. The raw fastqs are moved to the directory `Sample_SAMPLE/fastq.original` and the new, filtered fastqs are written to `Sample_SAMPLE/fastq`.
Number (and fraction) of mouse reads are written to Sample_SAMPLE/qc/mmu_hsa/.
After running the preprocessing pipeline, production help can run the standard somatic pipeline on the project.

Mouse fraction stats for all samples can be found in `Project_PROJECT/QC/`: a text file with mouse fractions per sample and a barplot.

Requirements:
Raw fastq files must be in `/data/analysis/CUSTOMER_ID/Project_PROJECT_ID/Sample_*/fastq`
You need write permissions for the project directory and all subdirectories (incl. the fastq)
Sample list in `metadata/samples.txt`

Note:
If analysis and qc directories exist for the samples, currently the pipeline moves them to `analysis_TIMESTAMP` and `qc_TIMESTAMP` and generates new directories

Running the pipeline:
(see also Lina’s `checklist.txt` in pdx pipeline directory)

1.  Run filtering


```
run_pdx_pipeline_preprocessing.sh 
-P $PROJECT_DIR 
[-R REPOSITORY_DIR] 
[-S SAMPLE_FILE] 
[-A ALIGNER] 
[-M MEMORY]
```

	
Note: The only required parameter is the full path to the project directory. Typically, you also 
	need to pass the repository. Standard aligner is bwa-aln (bwa-mem is implemented but hasn’t 
	been thoroughly tested). Standard memory setting is at 120G, which is plenty for exomes. 
	We’ve had memory problems with WGS samples and some exomes, which led to the addition of 
	the memory parameter.

2.  Report mouse fractions (`$PROJECT_DIR/QC/mouse_fractions.txt`) in JIRA.

3. Request Production Help to run the somatic pre-processing pipeline. See http://jira.nygenome.org:8080/browse/PR-5872 for example. 

4.  Once the pipeline has been run, generate QC report (see section on Running QC report generation for details). Share the generated QC report and file called $PROJECT_DIR/QC/mouse_frac_adjusted_coverage.txt in JIRA. The last column in this file is adjusted coverage. Report these values and check with Project Manager if coverage has been met. 

5. Run regular somatic SNV/indel pipeline on the project

*** Note: if this is a Paz project, and if v4 pipeline has been run through ER on the project, there is one additional step to run. 
	Run /data/analysis/PazK/genes_of_interest/annotate_and_filter_gatk_vcf.sh
	See /data/analysis/PazK/genes_of_interest/EXAMPLE_COMMANDS for some examples.
	And when delivering files, make sure to add analysis/{sample}.variantCalls.snpEff.annotated.genes_of_interest.vcf
and 
analysis/{sample}.variantCalls.snpEff.annotated.genes_of_interest.txt
to the delivery template.
See example: http://jira.nygenome.org:8080/browse/DELV-2744


<a name="qc_report"/>


2.Running QC report generation (does not run with the new directory structure)
===============================================================================


[git: pipelines/qc_dna]

Requires a samples list file in `PROJECT_DIR/metadata/samples.txt`. If it doesn’t find the samples.txt file, it will look for T/N pairing information file in: `PROJECT_DIR/metadata/tumor_normal_pairs.txt`

Run (can be WGS, Exome or Panel):


```
# NOTE: run from production branch
pipelines/qc_dna/qc_project.py \
--project <PROJECT_DIR> \
--data_type WGS 
```


Results will be generated in `PROJECT_DIR/QC` and the summary PDF will be called `<PROJECT_DIR>_QC.pdf`

*Note: You can also view QC plots in http://outpost.nygenome.org/ However, the qc_project.py will also check if samples have been run through the correct aligner and GATK version, and also if the samples have been jointly indel realigned. 


 <a name="concordance_contamination"/>
 

3.Concordance and contamination checking
========================================


  * [ConPair in EastRiver](#conpair_er)
  * [Running ConPair through kancero](#conpair_kancero)
  * [Running ConPair for Cancer Alliance samples](#conpair_ca)
  * [Running kancero for DNA/RNA concordance or sample-sample concordance between 2 different DNA samples](#conpair_sample)
  

<a name="conpair_er"/>
 
 
#### ConPair in EastRiver
ConPair is now in EastRiver. For a tumor-normal pair, the concordance file currently is `<PROJECT_DIR>/Sample_<tumor>/qc/<tumor>--<normal>.concordance.homoz.conpair-20160318.01.txt` and contamination file is `<PROJECT_DIR>/Sample_<tumor>/qc/<tumor>--<normal>.contamination.conpair-20160318.01.txt`


To generate concordance summary, run:


```
kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
conpair summary \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/metadata/tumor_normal_pairs.txt \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \ 
--analyses CONPAIR
```


The concordance summary PDF will be saved in `PROJECT_DIR/compbio/Summary` directory and will be called `Concordance_<PROJECT_NAME>.pdf`


<a name="conpair_kancero"/>


#### Running ConPair through kancero
Requires a T/N metadata file in: `PROJECT_DIR/metadata/compbio/tumor_normal_pairs.txt` (or use --TN_file flag)


```
usage: kancero conpair project [-h] [--out_dir OUT_DIR] [--genome GENOME]
                               [--TN_file TN_FILE]
                               [--analyses [{CONPAIR} [{CONPAIR} ...]]]
                               [--q_project Q_PROJECT]
```


```
/gpfs/commons/home/jshelton/pipelines/somatic/kancero \
-c \ 
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
conpair project \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \ 
--analyses CONPAIR
```


For a tumor-normal pair, the concordance file currently is `<PROJECT_DIR>/Sample_<tumor>/compbio/qc/<tumor>--<normal>.concordance.homoz.conpair-v1.0.txt` and contamination file is
`<PROJECT_DIR>/Sample_<tumor>/compbio/qc/<tumor>--<normal>.contamination.conpair-v1.0.txt`


To generate concordance summary, run:

```
usage: kancero conpair summary [-h] [--q_project Q_PROJECT]
                               [--out_dir OUT_DIR] [--genome GENOME]
                               [--TN_file TN_FILE]
                               [--analyses [{CONPAIR} [{CONPAIR} ...]]]
```


```
/gpfs/commons/home/jshelton/pipelines/somatic/kancero \
-c \ 
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
conpair summary \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/metadata/tumor_normal_pairs.txt \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \ 
--analyses CONPAIR
```

The concordance summary PDF will be saved in `PROJECT_DIR/compbio/Summary` directory and will be called `Concordance_<PROJECT_NAME>.pdf`


<a name="conpair_ca"/>


#### Running ConPair for Cancer Alliance samples
To check WGS-Exome-RNA concordance and to check contamination for RNA-seq data.


```
usage: kancero conpair CA [-h] [--sample_name SAMPLE_NAME] [--out_dir OUT_DIR]
                          [--genome GENOME] [--rna_genome RNA_GENOME]
                          [--q_project Q_PROJECT]
                          [--analyses [{CONPAIR} [{CONPAIR} ...]]]
```

Before running this, make sure that pre-processing pipeline for WGS, Exome and RNA has been run and data exists. 


```
~/pipelines/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
conpair CA \
--sample_name CA-0059T--CA-0059N \
--analyses CONPAIR \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS
```


This runs:
WGS-Exome concordance (results in: `PROJECT_WXS/Sample_TUMOR/compbio/qc/*concordance.homoz.conpair-v1.0.txt`)
RNA-WGS concordance (results in: `PROJECT_RNA/Sample_TUMOR/compbio/qc/*concordance.homoz.conpair-v1.0.txt`)
RNA contamination (results in: `PROJECT_RNA/Sample_TUMOR/compbio/qc/*contamination.conpair-v1.0.txt`)


<a name="conpair_sample"/>


#### Running kancero for DNA/RNA concordance or sample-sample concordance between 2 different DNA samples


```
usage: kancero conpair sample [-h] --sample SAMPLE --sample2 SAMPLE2
                              --sample_library {WGS,Exome,RNA}
                              --sample2_library {WGS,Exome,RNA}
                              [--out_dir OUT_DIR] [--genome GENOME]
                              [--rna_genome RNA_GENOME]
                              [--q_project Q_PROJECT] [--concordance_only]
                              [--analyses [{CONPAIR} [{CONPAIR} ...]]]
```


Use `--other_projects` to specify the additional project directory.


```
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
conpair sample \
--genome Human_GRCh37 \
--sample CA-0073T-D-W \
--sample_library WGS \
--sample2 CA-0073T-R \
--sample2_library RNA \
--analyses CONPAIR \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS
```


Which by default runs:
sample-sample2 concordance
sample-sample2 contamination

You must specify exactly two samples: 

`--sample` will be treated as ’tumor' and `--sample2` will be treated as 'normal'.

```
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
conpair sample \
--genome Human_GRCh37 \
--sample CA-0073T-D-W \
--sample_library WGS \
--sample2 CA-0073N-D-W \
--sample2_library WGS \
--analyses CONPAIR \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS
```


<a name="additional_steps"/>


4.Additional steps for projects with contemporary normal
========================================================
 
If the project has tumor-only samples and a contemporary normal has not been sequenced along with the samples, create a directory for the contemporary normal and link bam file and qc files from the appropriate contemporary normal sample in `/gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/contemporary_normals`

For example if it is a human WGS project, and tumor was sequenced on HiSeqX v3 PCR-free, then do the following:


```
mkdir -p <PROJECT_DIR>/Sample_NA12878/analysis
ln -s /gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/contemporary_normals/wgs/Xten/v3/pcr_free/Sample_NA12878/analysis/NA12878.final.ba* <PROJECT_DIR>/Sample_NA12878/analysis/.
mkdir <PROJECT_DIR>/Sample_NA12878/qc
cp /gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/contemporary_normals/wgs/Xten/v3/pcr_free/Sample_NA12878/qc/*.* <PROJECT_DIR>/Sample_NA12878/qc/.
```


<a name="sv_calling"/>


5.Running the somatic SV calling pipeline
=========================================


  * [Running the automated pipeline](#sv_er)
  * [Running the manual pipeline (will not work with new directory structure)](#sv_manual)
  
  
<a name="sv_er"/>


#### Running the automated pipeline:
EastRiver will automatically run the SV pipeline when running the SNV INDEL pipeline now.


<a name="sv_manual"/>


#### Running the manual pipeline (will not work with new directory structure):

Main steps:
Make sure `$project/compbio/metadata/tumor_normal_pairs.txt` contain correct pairs.
Remove duplicates from `final.bam` files to create `final.dedup.bam`.
Run pipeline script that submits all jobs.

  * Make sure the tumor normal pairs file is properly formatted[See appendix for details](#format_tumor_normal_pairs)
  * [Remove duplicates from final.bam files to create final.dedup.bam](#remove_dups)
  * [Run pipeline script that submits all jobs](#sumbit_sv)


<a name="remove_dups"/>


##### Remove duplicates
This is done by a simple script in github that requires as input the tumor-normal pairing info and project dir. It takes almost a day on an 80x BAM file. The script iterates over the pairs and qsubs jobs for each tumor-normal pair.


```
bash ~/nygenome/benchmark/SV_scripts/sv_calling_and_annotation/calling_v2.0/remove_dups.sh \
$project/compbio/metadata/tumor_normal_pairs.txt \
$project
```

Output files will be called `$sample.final.dedup.bam` and will be in `$project/Sample_$tumor/analysis`. Output files for both tumor and normal are being put into the tumor analysis directory to keep it consistent with the way it is done in ER.


<a name="submit_sv"/>


##### Submit SV pipeline
Run pipeline script that submits all jobs

This is all in github: 


```
Usage:
sv_calling_pipeline.pl [options] Pipeline to running SV Callers.

Use:
perl sv_calling_pipeline.pl
-p      Project Directory
 	-r      Read length
-v1     SV Callers to run (crest, bdtn, nbicseq_aln, dellyv0.6.1)
-s_dir  Scripts Directory (optional, default = ~/nygenome/benchmark/SV_scripts/sv_calling_and_annotation/)
                    -tn     Tumor-Normal file (optional, default = metadata/tumor_normal_pairs.txt
```


```
perl ~/nygenome/benchmark/SV_scripts/sv_calling_and_annotation/calling/sv_calling_pipeline.pl \
-p /data/analysis/test/Project_TestManualSVPipeline \
-r 151 \
-v1 \
-s_dir /path/to/sv_calling_and_annotation
```


By default the pipeline runs the following callers (for now), $tools = "--dellyv0.6.1 --nbicseq_aln --bdtn --crest”. You need to specify `-v1` on the command line. But in the future it should potentially take any combination of callers.


This will submit all jobs to the queue. Log files will be in sample/analysis/sv_calling_temp. If duplicate removed (`*.final.rmdup.bam`) files are not present it will take `*.final.bam` files. 


Usually the pipeline finished within two days on a standard HiSeqX 80/40x sample. Finally, you should see these files in the sample/analysis/ directory for each tumor sample 


```
TUMOR--NORMAL.sv.crest.txt
TUMOR--NORMAL.sv.breakdancer.out
TUMOR--NORMAL.sv.delly_v0.6.1.dup.vcf
TUMOR--NORMAL.sv.delly_v0.6.1.del.vcf
TUMOR--NORMAL.sv.delly_v0.6.1.inv.vcf
TUMOR--NORMAL.sv.delly_v0.6.1.jum.vcf
TUMOR--NORMAL.cnv.nbicseq.bicseg
```


Some of the vcf files might be gzipped.


<a name="sv_annotation"/>


6.Running the somatic SV annotation pipeline incl. SV sample reports
====================================================================

  * [somatic SV annotation bedpe v2.0](#sv_bed_2)
  * [somatic SV annotation bedpe v3.0](#sv_bed_3)


<a name="sv_bed_2"/>


#### Running the somatic SV annotation pipeline (annotation bedpe v2.0)

(this is just a fast emergency version of the doc, for people who have run the pipeline before – will be improved with much fewer steps in v3.0!)

1. Make `SVAnnotation_bedpe` directory in project directory
2. Copy `sv_annotation.cfg` to `SVAnnotation_bedpe` 
3. In `sv_annotation.cfg` file, edit annotation_pipeline_dir, scripts_dir, data_dir

4. `export PERL5LIB=/nethome/mshah/modules/perl_modules/Shatterproof-0.13/lib:/nethome/mshah/modules/perl_modules/Statistics-Distributions-1.02/blib/lib/:/nethome/mshah/modules/perl_modules/BioPerl-1.6.901/blib/lib:/data/NYGC/Software/vcftools/vcftools_0.1.12a/perl/:/nethome/mshah/modules/perl_modules/Config-General-2.56/blib/lib:/nethome/mshah/modules/perl_modules/Statistics-Descriptive-3.0607/lib:/nethome/mshah/modules/perl_modules/List-MoreUtils-0.33/lib:/nethome/mshah/modules/perl_modules/Bio-Gonzales-0.0547/lib:/nethome/mshah/modules/perl_modules/Mouse-2.3.0/lib:/nethome/mshah/modules/perl_modules/Set-IntervalTree-0.10/lib:/nethome/mshah/modules/perl_modules/Set-IntervalTree-0.10/lib64/perl5/:$PERL5LIB`

5. Run 


```
SCRIPTS_DIR = benchmark/SV_scripts/sv_calling_and_annotation

./sv_calling_and_annotation/annotation_bedpe_v1.0.1/scripts/tools_to_filtered.sh \
TN_FILE \
PROJ_DIR \
SCRIPTS_DIR

```


6. In screen session run annotation pipeline:
`./sv_calling_and_annotation/annotation_bedpe_v1.0.1/annotation_pipeline_somatic.pl`

7. run annotation pipeline post processing:
`./sv_calling_and_annotation/annotation_v1.0.1/annotation_pipeline_somatic_post_processing.pl`

8. generate sample report:


For individual sample report generation: [see reports section](#reports)


<a name="sv_bed_3"/>


#### Running the somatic SV annotation pipeline (annotation bedpe v3.0)

SV Annotation is centos7 compatible and can be run on the vm. Please use the following version of perl (`/data/NYGC/software/perl/perls/perl-5.10.0/bin/perl`) to run `/benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v3.0/annotation_pipeline_somatic.pl`

1. Make `SVAnnotation_bedpe` directory in project directory

2. Copy `benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v3.0/sv_annotation.cfpg` to `SVAnnotation_bedpe` 

3. In `sv_annotation.cfg` file, edit annotation_pipeline_dir, scripts_dir, data_dir

4. `export PERL5LIB=/nethome/mshah/modules/perl_modules/Shatterproof-0.13/lib:/nethome/mshah/modules/perl_modules/Statistics-Distributions-1.02/blib/lib/:/nethome/mshah/modules/perl_modules/BioPerl-1.6.901/blib/lib:/data/NYGC/Software/vcftools/vcftools_0.1.12a/perl/:/nethome/mshah/modules/perl_modules/Config-General-2.56/blib/lib:/nethome/mshah/modules/perl_modules/Statistics-Descriptive-3.0607/lib:/nethome/mshah/modules/perl_modules/List-MoreUtils-0.33/lib:/nethome/mshah/modules/perl_modules/Bio-Gonzales-0.0547/lib:/nethome/mshah/modules/perl_modules/Mouse-2.3.0/lib:/nethome/mshah/modules/perl_modules/Set-IntervalTree-0.10/lib:/nethome/mshah/modules/perl_modules/Set-IntervalTree-0.10/lib64/perl5/:$PERL5LIB`



5. In screen session run annotation pipeline:
`/benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v3.0/annotation_pipeline_somatic.pl`

Starts with filtering caller-specific files and ends with copying files to their final location


6. Integrated SNV/Indel and SV/CNV report:


For individual sample report generation: [see reports section](#reports)



<a name="pipeline_run"/>


7.Running the somatic SNV/indel pipeline (ER automated, manual)(SV and CNV included for v6)
===========================================================================================

  * [ER automated](#run_er)
  * [kancero v6](#pipeline_run_kancero_v6)
  * [kancero v5B](#pipeline_run_kancero_v5B)

Requires a T/N metadata file for example: `PROJECT_DIR/compbio/metadata/tumor_normal_pairs.txt`


<a name="pipeline_run_kancero_v6"/>


#### Kancero v6:
Run from the Gitlab kancero6 program.
To run the entire pipeline (i.e variant calling, merging, annotation and report generations). 
The new pipeline includes an `--out_dir` flag and can redirect output to a different location. 
The new pipeline does not use, `--analyses` or `--repository`.
By default out dir will be set to the project dir.


```
usage: kancero6 pipeline run_beta [-h] [--genome GENOME] [--TN_file TN_FILE]
                                  --library {WGS,Exome,RNA,Targeted}
                                  [--pipeline-name PIPELINE_NAME]
                                  [--interval-list INTERVAL_LIST]
                                  [--padding PADDING] [-p]
                                  [--remove_known_germline_variants REMOVE_KNOWN_GERMLINE_VARIANTS]
                                  [--two-plus TWO_PLUS]
                                  [--q_project Q_PROJECT] [--out_dir OUT_DIR]

optional arguments:
  -h, --help            show this help message and exit
  --genome GENOME
  --TN_file TN_FILE
  --library {WGS,Exome,RNA,Targeted}
  --pipeline-name PIPELINE_NAME
  --interval-list INTERVAL_LIST
                        File basename
  --padding PADDING
  -p, --port            Create a log to using when porting
  --remove_known_germline_variants REMOVE_KNOWN_GERMLINE_VARIANTS
  --two-plus TWO_PLUS   Two or more callers required for a call
  --q_project Q_PROJECT
                        Project name for input on cluster
  --out_dir OUT_DIR     Project name for output on cluster
```


```
#Exome
~/kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome \ 
pipeline run_beta \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome/compbio/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome \
--library Exome \
--padding 50 \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
~/kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
pipeline run_beta \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS
```


<a name="pipeline_run_kancero_v5B"/>


#### Kancero v5B:
To run the entire pipeline (i.e variant calling, merging, annotation and report generations)


```
usage: kancero pipeline run [-h] [--genome GENOME] [--TN_file TN_FILE]
                            --library {WGS,Exome,RNA,Targeted,Methylome}
                            --analyses
                            [{SNV,INDEL,SV,CNV,CONPAIR} [{SNV,INDEL,SV,CNV,CONPAIR} ...]]
                            [--pipeline-name PIPELINE_NAME]
                            [--sv-cnv-pipeline-name SV_CNV_PIPELINE_NAME]
                            [--script_versions SCRIPT_VERSIONS]
                            [--sv_cnv_script_versions SV_CNV_SCRIPT_VERSIONS]
                            [--interval-list INTERVAL_LIST]
                            [--padding PADDING]
                            [--remove_known_germline_variants REMOVE_KNOWN_GERMLINE_VARIANTS]
                            [--two-plus TWO_PLUS] [--q_project Q_PROJECT]
                            [--pipeline PIPELINE]
```


```
~/pipelines/somatic/kancero -c \
--recordless \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
pipeline run \
--library WGS \
--genome Human_GRCh37_decoy \
--analyses SNV INDEL
```


To run only v5B variant calling


```
~/pipelines/somatic/kancero -c \
--recordless \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
pipeline call-vars \
--library WGS \
--genome Human_GRCh37_decoy \
--analyses SNV INDEL
```


To run only v5B post-processing


```
~/pipelines/somatic/kancero -c \
--recordless \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
pipeline post-process \
--library WGS \
--genome Human_GRCh37_decoy \
--analyses SNV INDEL
```

*Note the above two commands produce SNV/indel sample reports and project summary PDF too.


<a name="run_er"/>


#### EastRiver:

Currently v4 and v5B pipeline are in EastRiver. Send a request to production-help@nygenome.org to run “somatic SNV/indel pipeline” with the following information:

  * Project directory
  * Path to tumor-normal pairing information (i.e. PROJECT_DIR/compbio/metadata/tumor_normal_pairs.txt)
  * Interval list (if exome or panel project)
  * Interval padding (0 for targeted panel, 50 [although we used 100 in the past] for exome)
  * Version of pipeline to run (example v5B)
  
*Note ER doesn’t generate sample reports and project summary. Those will have to be generated using kancero (see next section) 


<a name="reports"/>


8. Running sample and project report generation
=========================================================


* [kancero v6](#pipeline_create_report_beta_v6)
* [kancero v5B](#pipeline_create_report_v5B)(does not work with new directory structure)


<a name="pipeline_create_report_beta_v6"/>

Requires a tumor normal pairs file. NOTE: run from staging branch


```
usage: kancero pipeline create-reports-beta [-h] [--genome GENOME]
                                            [--TN_file TN_FILE] --library
                                            {WGS,Exome,RNA,Targeted,Methylome}
                                            --analyses
                                            [{SNV,INDEL,SV,CNV,CONPAIR} [{SNV,INDEL,SV,CNV,CONPAIR} ...]]
                                            [--pipeline-name PIPELINE_NAME]
                                            [--interval-list INTERVAL_LIST]
                                            [--padding PADDING]
                                            [--analyst ANALYST] --project_name
                                            PROJECT_NAME
                                            [--q_project Q_PROJECT]
                                            [--out_dir OUT_DIR]
```


```
# WGS
pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/compare/Project_somatic_GRCh37_with_decoy_WGS \
pipeline create-reports-beta \
--project_name somatic_GRCh37_with_decoy_WGS \
--analyst "Jennifer Shelton" \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--genome Human_GRCh37_decoy \
--analyses SNV INDEL SV CNV \
--library WGS \
--out_dir /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS
```


<a name="pipeline_create_report_v5B"/>


Requires a tumor normal pairs file.


```
usage: kancero pipeline create-reports [-h] [--genome GENOME]
                                       [--TN_file TN_FILE] --library
                                       {WGS,Exome,RNA,Targeted,Methylome}
                                       --analyses
                                       [{SNV,INDEL,SV,CNV,CONPAIR} [{SNV,INDEL,SV,CNV,CONPAIR} ...]]
                                       [--pipeline-name PIPELINE_NAME]
                                       [--sv-cnv-pipeline-name SV_CNV_PIPELINE_NAME]
                                       [--script_versions SCRIPT_VERSIONS]
                                       [--sv_cnv_script_versions SV_CNV_SCRIPT_VERSIONS]
                                       [--ER_processed ER_PROCESSED]
                                       [--hide_sample_names]
                                       [--q_project Q_PROJECT]
                                       [--two-plus TWO_PLUS]
                                       [--pipeline PIPELINE]
```


```
# NOTE: run from production branch
# Exome
pipelines/somatic/kancero -c \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome  \
pipeline create-reports \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_Exome/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--analyses SNV INDEL CNV

# NOTE: run from production branch
# WGS
pipelines/somatic/kancero -c \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS  \
pipeline create-reports \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--library WGS \
--q_project compbio \
--analyses SNV INDEL SV CNV
```

Assumes files are in their final location, creates plots, tables and sample report 

For project level summary:


```
kancero \
--project PROJECT_DIR \
qc post-calling
```

For summary report:


```
# NOTE: run from production branch
/nethome/jshelton/pipelines/somatic/kancero \
-c \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
project summary \
--library WGS \
--analyses CNV SV SNV INDEL
```


<a name="delivery"/>


9.Delivering results through kancero
=====================================


Requires a T/N metadata file for example: `PROJECT_DIR/compbio/metadata/tumor_normal_pairs.txt`


```
usage: kancero delivery run [-h] [--genome GENOME] [--TN_file TN_FILE]
                            --library {WGS,Exome,RNA,Targeted,Methylome}
                            --analyses
                            [{SNV,INDEL,SV,CNV,CONPAIR} [{SNV,INDEL,SV,CNV,CONPAIR} ...]]
                            [--pipeline-name PIPELINE_NAME]
                            [--sv-cnv-pipeline-name SV_CNV_PIPELINE_NAME]
                            [--project_manager PROJECT_MANAGER]
                            [--fastq {True,False}] [--rejected {True,False}]
                            [--excavator-fastacalls {True,False}]
```


```
/nethome/jshelton/pipelines/somatic/kancero -c \
--recordless \
--project /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS \
delivery run \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--genome Human_GRCh37 \
--project_manager "Name Here" \
--library Exome \
--analyses INDEL
```


<a name="filter_germline"/>


10.Filtering Cancer Risk germline variants
==========================================
We run haplotype caller on the normal on the following cancer risk genes:


```diff
 - missing list here
```


```
Usage: remove_known_variants.py [options]

Program to filter out variants based on a known-germline-variants file

Options:
  --version   show program's version number and exit
  -h, --help  show this help message and exit
  -V V        INPUT VCF [mandatory field]
  -G G        GERMLINE VARIANTS FILE[mandatory field]
  -O O        OUTPUT VCF [mandatory field]
  -R R        REJECTED VARIANTS [optional]
```


To filter common germline variants and only keep the rare germline variants, use the following command:

For VCF output:


```
# Normal: Normal
pipelines/somatic/filtering/remove_known_variants.py \
-V PROJECT_DIR/Sample_Normal/analysis/Normal.snv.indel.haplotypecaller.v3.2-2.annotated.vcf \
-G /gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/germline_variants/GRCh37_snvs_and_indels_v3.txt \
-O PROJECT_DIR/Sample_Normal/analysis/Normal.snv.indel.haplotypecaller.v3.2-2.annotated.filtered.vcf

# Normal: CA-0009N-D-W
pipelines/somatic/filtering/remove_known_variants.py \
-V /data/analysis/CLIA/Project_CLIR_11669_B01_SOM_WGS/Sample_CA-0009N-D-W/analysis/CA-0009N-D-W.snv.indel.haplotypecaller.v3.2-2.annotated.vcf \
-G /gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/germline_variants/GRCh37_snvs_and_indels_v3.txt \
-O /data/analysis/CLIA/Project_CLIR_11669_B01_SOM_WGS/Sample_CA-0009N-D-W/analysis/CA-0009N-D-W.snv.indel.haplotypecaller.v3.2-2.annotated.filtered.vcf 
```


Similarly, for TXT output:


```
# Normal: Normal
pipelines/somatic/filtering/remove_known_variants.py \
-V PROJECT_DIR/Sample_Normal/analysis/Normal.snv.indel.haplotypecaller.v3.2-2.annotated.txt \
-G /gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/germline_variants/GRCh37_snvs_and_indels_v3.txt \
-O PROJECT_DIR/Sample_Normal/analysis/Normal.snv.indel.haplotypecaller.v3.2-2.annotated.filtered.txt

# Normal: CA-0009N-D-W
pipelines/somatic/filtering/remove_known_variants.py \
-V /data/analysis/CLIA/Project_CLIR_11669_B01_SOM_WGS/Sample_CA-0009N-D-W/analysis/CA-0009N-D-W.snv.indel.haplotypecaller.v3.2-2.annotated.txt \
-G /gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/germline_variants/GRCh37_snvs_and_indels_v3.txt \
-O /data/analysis/CLIA/Project_CLIR_11669_B01_SOM_WGS/Sample_CA-0009N-D-W/analysis/CA-0009N-D-W.snv.indel.haplotypecaller.v3.2-2.annotated.filtered.txt 
```


<a name="project_tracking"/>


11.Project tracking
===================
Currently SNV/indel projects are currently being tracked in 
https://docs.google.com/spreadsheets/d/1I8I7zGm-sziFMeq8xrhdVLu98ejE7VJK5A8RNM-OnPI


Notes from Kanika: When starting a new project, I create a new directory in Google Docs in Somatic Analysis directory. So for example if the new project is `/data/anlaysis/<PI_ID>/Project_<PROJECT_NAME>`, I create a directory called `Google Drive` > `Somatic Analysis` > `<PI_ID>` > `Project_<PROJECT_NAME>`


I save the QC summary, T/N concordance summary and project level analysis summary in this directory. I also save all project presentations in the same folder.


<a name="slide_deck"/>

12.Slide deck generation
=========================
Use Kancero to start a slide deck and add “Sample information” to slide 2 (e.g. which cell line, experiment goals etc.) update other slides accordingly. Save your slide deck in the `Google Drive` > `Somatic Analysis` > `<PI_ID>` > `Project_<PROJECT_NAME>` directory you created for the project as `<Project>_<Year>_<Month>_<Day>.pptx`


```
usage: kancero pipeline slide_deck [-h] [--genome GENOME] [--TN_file TN_FILE]
                                   --library
                                   {WGS,Exome,RNA,Targeted,Methylome}
                                   --analyses
                                   [{SNV,INDEL,SV,CNV,CONPAIR} [{SNV,INDEL,SV,CNV,CONPAIR} ...]]
                                   [--pipeline-name PIPELINE_NAME]
                                   [--interval-list INTERVAL_LIST]
                                   [--padding PADDING] [--two-plus TWO_PLUS]
                                   [--sort_qc {magnitude,pairing}]
                                   [--sort_results {magnitude,pairing}]
                                   [--analyst ANALYST] --project_name
                                   PROJECT_NAME [--goal_covs GOAL_COVS]
                                   [--amp_log2_cutoff AMP_LOG2_CUTOFF]
                                   [--del_log2_cutoff DEL_LOG2_CUTOFF]
                                   [--titan_ploidy TITAN_PLOIDY] [--cbc CBC]
                                   [--q_project Q_PROJECT] [--out_dir OUT_DIR]
```


```
pipelines/somatic/kancero -c \
--project  /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS  \
pipeline slide_deck \
--TN_file  /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS/compbio/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyses SNV INDEL SV CNV \
--out  /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS
```


<a name="additional_CA"/>


13.Additional steps for cancer alliance / GBM projects
======================================================

## 2+ VAF files:
2+ SNV VAF files are now automatically created by the SNV/indel pipeline. Those can be found in `<PROJECT>/Sample_<tumor>/summary/*.snv.vaf.2plus.pdf`
 

## Create integrated DNA/RNA table with purity/ploidy adjusted log2
**For cancer alliance, please create this table for WGS/RNA data. You can also create similar tables for exome and panel data, but those may not be required.**
Github: `pipelines/somatic/integrated_analysis`
Before starting this, please make sure that the SNV/indel and SV/CNV pipelines have run successfully without any issues. 


### Step1: Create purity/ploidy summary


#### For WGS:
If you have ASCAT chip results and the SV/CNV pipeline has been run on the T/N pair, you can create a purity ploidy summary table using script `pipelines/somatic/integrated_analysis/purity_ploidy_summary.pl`
This will create a file `<PROJECT>/Sample_<TUMOR>/summary/<TUMOR>--<NORMAL>.purity.ploidy.txt`
Manually review purity/ploidy estimates and plots, and pick from the different solutions. Replace “NA”s with the manually selected purity and ploidy values.


#### For Exome [ not required ]:
Please copy and rename the `purity.ploidy.txt` from WGS directory to the corresponding sample directory in the exome project directory.
Example: 


```
cp <WGS_PROJECT>/Sample_<WGS_TUMOR>/summary/<WGS_TUMOR>--<WGS_NORMAL>.purity.ploidy.txt \ <Exome_PROJECT>/Sample_<Exome_TUMOR>/summary/<Exome_TUMOR>--<Exome_NORMAL>.purity.ploidy.txt
```


#### For Panels(Not required)


### Step2: Ensure that RNA results (if available) are present in the required location


#### For WGS, Exome and Panel:
If RNA has been sequenced and analyzed for the tumor sample, make sure that the RNA VAF and expression files are present in `<PROJECT>/Sample_<TUMOR>/analysis/alleleCount` directory.


Make sure that the files `<DNA_TUMOR>--<RNA_TUMOR>.expression.txt` and `<DNA_TUMOR>--<RNA_TUMOR>.vaf.rna.txt` exist.
	If not, ask Heather Geiger to run this step.
If RNA z-scores have been computed for the sample, make sure that they are in the `<RNA_DIR>/Sample_<RNA_TUMOR>/expression_edaseqcombat_latest`. If not, ask Heather Geiger.


### Step3: Gender
For correctly adjusting based on purity/ploidy, you will have to provide gender of the patient. You can get that information from the PM or you can infer that from the data. 
For WGS data, use script `pipelines/somatic/util/parse_wgs_metadata_infer_gender.py`
### Step4: Run pipelines/somatic/integrated_analysis/dna_rna_combine_template_wgs.sh Please see script usage and example for more details.
If RNA does not exist, just put `NA` for `RNA_TUMOR` and `RNA_DIR`
This step will create `*.dna.rna.combined.v5.txt` and `*.dna.rna.combined.adjLog2.v5.txt` files


Using example `template research/gbm_trial/dna_rna_combine_example.sh`
Get exact location of RNA counts file, RNA z-score file (if applicable) and RNA SNV/indel VAF file from Heather
Make necessary changes to `research/gbm_trial/dna_rna_combine_example.sh` and run. This will create a file in the `${DNA_DIR}/Sample_${TUMOR}/analysis` directory.
If the RNA files do not exist, you could either set those as “” or you could leave them as is. The example shell script will warn if the RNA files do not exist and continue.
Note that both the SNV/indel union annotated.txt file and log2 file are required! Log2 file has to be in the latest format. 
Using combine_dna_rna.py
If RNA VAF file exists, first combine SNV/indel union txt file and RNA VAF file using the research/gbm_trial/command merge_dna_rna_vaf.pl SNV_INDEL_ANNOTATED_TXT RNA_VAF_FILE > SNV_INDEL_RNA_OUTPUT_TXT. Use this output file for --snv-indel-txt
Provide location for log2, RNA-z-score, RNA counts file.
Example command-line:


```
./combine_dna_rna.py \ 
--sample-name G15-17T-D--G15-17N-D \ 
--output-dir /data/analysis/DarnellR/Project_DAR_10635_WGS/Sample_G15-17T-D/analysis \ 
--snv-indel-txt /data/analysis/DarnellR/Project_DAR_10635_WGS/Sample_G15-17T-D/analysis/G15-17T-D--G15-17N-D.union.v5.annotated.w_rna.txt \ 
--cnv-log2ratio /data/analysis/DarnellR/Project_DAR_10635_WGS/Sample_G15-17T-D/summary/G15-17T-D--G15-17N-D.cnv.genes.log2 \ 
--rna-counts /data/analysis/DarnellR/Project_DAR_10635_TXS_RNA/Sample_G15-17T-R/expression/G15-17T-R.count.txt \ 
--rna-z-score /data/analysis/DarnellR/Project_DAR_10635_TXS_RNA/Sample_G15-17T-R/expression_edaseqcombat_n14/G15-17T-R.zByTCGA_count.txt
```


<a name="ascat"/>


14.Running ASCAT
================

Github: `pipelines/somatic/chip`
Look up GenomeStudio report file (eg in JIRA ticket, or see what you find in `/data/sequence/ILLUMINA_HISCAN/Concordance/PROJECT_ID*`). Make sure the correct TN pairs are in `PROJECT/metadata/tumor_normal_pairs.ascat.txt`. 
If `PROJECT/metadata/tumor_normal_pairs.ascat.txt` doesn’t exist, the script looks for pairing information in `PROJECT/metadata/tumor_normal_pairs.txt`
Then run:
 
Command line (run in screen, takes up to a few hours):


```
pipelines/somatic/chip/cnv_ascat_reportFull.sh \
GS_REPORT \
PROJECT_DIR [CHIP_REPOSITORY]
```


Output will be in `PROJECT_DIR/Sample_<SAMPLE>/chip/`			

**ASCAT is now in EastRiver and is run automatically when chip data is available.**


<a name="autocorrelation"/>


15.Autocorrelation
==================
 
	
Run automatically in ER preprocessing pipeline (WGS only - we don’t have a way to compute autocorrelation on exomes currently).
If needs to be run manually:


```
/nethome/akemde/scripts_SVpipeline/cnv_qc/Autocorrelation/autocorrelation_final.sh PROJECT_DIR SAMPLE_NAME
```
 

<a name="absolute"/>


16.Running ABSOLUTE
===================
Currently installed on harlem only.


First, create the 2+ caller MAF file:
Github: `pipelines/somatic/maf_format/annotated_vcf_to_maf_2plusCallers.py`


```
Usage: python2.7 annotated_vcf_to_maf_2plusCallers.py \
-V Sample_TUMOR/analysis/TUMOR--NORMAL.snv.union.v5B.annotated.vcf \
-C Sample_TUMOR/summary/TUMOR--NORMAL.snv.union.v5B.counts.maf \
-R REPOSITORY -O Sample_TUMOR/analysis/TUMOR--NORMAL.snv.union.2plus.maf 
```

Next, run Absolute (on harlem), using the 2+ caller MAF and the NBIC-seq output file:


```
/nethome/akemde/absoluteTesting/runAbsolute_nbic_2plus.sh \
TUMOR \
PROJECT/Sample_TUMOR/analysis/structural_variants/TUMOR--NORMAL.sv.bicseq.v0.7a.txt \
PROJECT/Sample_TUMOR/analysis/TUMOR--NORMAL.snv.union.2plus.maf \
PROJECT/Sample_TUMOR/analysis/absolute/
```


Output pdf will be in `PROJECT/Sample_TUMOR/analysis/absolute/TUMOR.ABSOLUTE_plot.pdf`
Reviewing is not straight forward: https://www.broadinstitute.org/cancer/cga/sites/default/files/data/tools/absolute/ABSOLUTE%20training.pptx

Absolute script may exit with an error (this may not indicate an error occured)


Somatic pipeline cross training notes

Preprocessing pipeline( March 1 2016)

add in manual:
- add example of QC report


checks that everything is ok:
- (look at bam header)
- check in harbormaster  
- look at QC plots
- add suggested cutoffs as grey lines in QC reports


Qs:
how do FFPE samples look in BQSR?
BQSR covariate analysis?
can we run dinucleotide/cycle pre-/post-BQSR stats plots?
where do chimeric read pairs come from? are they more soft-clipped
where to put purity, + other across-project level checks, how to extract that info


<a name="appendix"/>


Appendix 
========


<a name="format_tumor_normal_pairs"/>


#### A. File format : tumor normal pairs file
Make sure `$project/compbio/metadata/tumor_normal_pairs.txt` contain correct pairs:

Let’s say we have three tumor--normal pairs, T1--N1, T2--N2, and T3--N3, then the file should look like this (header line optional):


```
#Tumor	normal
T1	N1
T2	N2
T3	N3
```


Lines with ‘#’ are ignored, so if there are additional pairs that aren’t ready yet, they can still be in the file, but need to commented out with ‘#’


<a name="github"/>


#### B. Github best practices
Before publishing (“pushing”) a new version of kancero to the master branch we may ask you to test our updates using our “staging” branch. Please provide any suggestions or feedback on these changes so that we can make improvements before updating the master branch that we all use.


```
# To get a local copy of the staging branch:
git checkout master # start on the master branch
pit pull # pull any updates
git fetch origin # the next two commands allow you to get a list of available branches
git branch -v -a
git checkout -b staging origin/staging # checkout a copy of the staging branch
# Now you can run the newest version of the pipeline scripts 
git checkout master # returns you to the master branch copy of scripts
git pull  # gets you an updated copy of the master branch once we have pushed the new update out 
# To return to your local staging branch:
git checkout staging
git pull
# Now you can run the newest version of the pipeline scripts
git checkout master # returns you to the master branch copy of script
git pull # gets you an updated copy of the master branch once we have pushed the new update out 
# If you are making a change in the kancero code or documentation please follow the steps outlined in the “Kancero dev workflow” doc https://docs.google.com/document/d/1qDdChcboXlF6PIA70qODTbvXMuhbndESUBP7dlWlOL8/edit
```

<a name="kancero_usage"/>


#### Use Kancero to plot cluster usage
Kancero can be used to plot run time, wait time, core hours, exit status and memory usage. The required input is a file named `<project>/compbio/logs/<anything>_job_ids.txt`. This file is automatically created by new kancero steps. You can also create a file of your own to use. Each line of the file should contain a job id and number of component parts represented by that one job id. The number of component parts is typically the number of samples that are processed under that job id because you may want to know how many cores hours are used per sample. The `job_ids.txt` file should be a comma separated CSV file.


```
pipelines/somatic/kancero -c \
--project  /nfs/sweng/validation/data/analysis/NYGC/myproject_WGS  \
pipeline usage
```


The output plots and tables will have the same prefix as the input `job_ids.txt` file.


<a name="kancero_other_projects"/>


#### Use on partly delivered directories

Kancero can now read input from multiple directories. It will first search for the input BAM or file in the directory for `--project` and second it will search in the additional directories indicated by the `--other_projects` flag. Steps will search in EastRiver and then in compbio output locations. If it still can't find the file it will post a warning and begin recursively searching all given project directories for the filename. Note: because the filename of Fastq files is unknown the recusive search can't be used for pre-processing. For pre-processing all raw FASTQ files (e.g. without `trimmed` or `mmu_filtered`) in the EastRiver(`/PROJECT_DIR/Sample_SAMPLE/fastq`) AND the compbio (`/PROJECT_DIR/Sample_SAMPLE/compbio/fastq`) directories AND in matching sample directories in additional project directories (`/ALT_PROJECT_DIR/Sample_SAMPLE/fastq`) will be used. 

Below is an example of a command with multiple directories:

```
pipelines/somatic/kancero -c \
--other_projects /data/analysis/CLIA/Project_CLIV_10800_B05_SOM_WGS \
/data/analysis/CLIA/Project_CLIR_12106_B01_SOM_WGS \
/data/analysis/CLIA/Project_CLIR_12095_B01_SOM_WGS \
/data/analysis/DarnellR/Project_DAR_10635_WGS \
--project /gpfs/internal/analysis/CLIA/Project_CLIV_10800_B05_SOM_WGS  \
pipeline run_beta \
--TN_file /gpfs/commons/home/jshelton/CLIV_10800_B05_SOM_WGS_tumor_normal_pairs.txt \
--genome Human_GRCh37 \
--library WGS \
--analyses SNV INDEL SV CNV \
--out /gpfs/internal/analysis/CLIA/Project_CLIV_10800_B05_SOM_WGS

```

<a name="kancero_list"/>


#### Use Kancero to list available resources
To get a list of genomes:


```
pipelines/somatic/kancero \
pipeline genomes
```


To get a list of interval lists:


```
pipelines/somatic/kancero \
pipeline intervals
```

<a name="kancero_header"/>


#### Preprocess outside FASTQs
When processing outside FASTQ files (e.g. from TCGA) you can get kancero to read run information from several kinds of illumnia headers rather than the filename if needed. Kancero will prompt you if this process fails to find the needed information in the headers. You would then be instructed on how to re-write the headers.

```
pipelines/somatic/kancero \
--project /gpfs/commons/groups/compbio/projects/cell_line/Project_GRCh38_decoy_v6 \
pipeline pre-process \
--library WGS \
--TN_file /gpfs/commons/groups/compbio/projects/cell_line/Project_GRCh38_decoy_v6/compbio/metadata/tumor_normal_pairs.txt \
--header True
```


<a name="directory_structure"/>


#### Kancero and the new directory structure
All new features of the somatic preprocessing and calling pipeline support the new directory structure. In the case of alignments, they read FASTQs from both EastRiver and compbio FASTQ directories. In the case of steps that start from BAMs they read from the first existing `final.bam` in  EastRiver and then compbio FASTQ dirs. All new pipeline steps will also check for you in other directories using the `--other_projects` flag (see [Use on partly delivered directories](#kancero_other_projects)).


Below is a list of new features:
- DONE: [pre-process v2](#kancero_wgs_exome)
- DONE: [somatic calling v6](#pipeline_run_kancero_v6)
- DONE: [pipeline resource usage summary](#kancero_usage)


Some older kancero features for the old preprocessing and v5B pipeline will not be updated for the new directory structure. They can still be run by making your own directory in `/gpfs/commons/groups/compbio/projects/Project_PROJECT/`.

Below is a list of older features:
- DONE: [Slide deck script](#slide_deck)
- DONE: [Conpair](#conpair_kancero)
- IN PROGRESS: Report generation for v5B projects
- DO NOT UPDATE: pre-process v1
- DO NOT UPDATE: somatic calling v5B
- DO NOT UPDATE: Summary generation for v5B projects
- DO NOT UPDATE: QC generation for v5B projects

Additional files or directories can still be created by the user in any compbio subdirectory. Kancero often requires a T/N metadata file in: `PROJECT_DIR/metadata/compbio/tumor_normal_pairs.txt` (or use `--TN_file flag` to point to a file located anywhere). Steps that are not updated wil automatically look for `PROJECT_DIR/metadata/tumor_normal_pairs.txt`.
