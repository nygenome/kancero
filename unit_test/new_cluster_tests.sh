/gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysis/CA-0103T-D-W--CA-0103N-D-W/lumpy_0.2.13/tmp/output

/gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysis/CA-0103T-D-W--CA-0103N-D-W/lumpy_0.2.13/tmp/output/CA-0103T-D-W--CA-0103N-D-W.lumpy.v0.2.13.filtered.typed.chr15.vcf

qmod -cj 6922945 6923000 6922986 6922985 6922989 6922987 6922994
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS/compbio/metadata/tumor_normal_pairs_lancet.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS/compbio/Project_additional_runs \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS/compbio/metadata/tumor_normal_pairs_remain.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS/compbio/Project_additional_runs \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla


/gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B03_SOM_WGS/compbio/Project_additional_runs


#  ======================================
#  Tag v6.02.00 : Kancero6 tag calling test
#  ======================================
/gpfs/commons/groups/compbio/projects/Project_kancero

## Exome calling
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/pre_process/Project_somatic_GRCh38_Exome/ \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling9/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla
## WGS calling
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/pre_process/Project_somatic_GRCh38_WGS/ \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling9/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
## WGS calling old dataset
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling2/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling3/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling4/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.02.00/calling5/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla




perl \
/gpfs/commons/home/jshelton/stable/kancero/callers/lumpy/lumpy_filter.pl \
-in /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysis/CA-0105T-D-W--NA12878/lumpy_0.2.13/tmp/output/CA-0105T-D-W--NA12878.lumpy.v0.2.13.vcf \
-out ~/test/CA-0105T-D-W--NA12878.lumpy.v0.2.13.filtered.vcf \
-tumor CA-0105T-D-W \
-normal NA12878

python2.7 \
/gpfs/commons/home/jshelton/stable/kancero/callers/lumpy/svtyper_split.py \
/gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysis/CA-0105T-D-W--NA12878/lumpy_0.2.13/tmp/output/CA-0105T-D-W--NA12878.lumpy.v0.2.13.filtered.vcf \
~/test/CA-0105T-D-W--NA12878.lumpy.v0.2.13.filtered \
/gpfs/commons/datasets/old-nygc-resources/GRCh38_full_analysis_set_plus_decoy_hla/internal/chrom_lengths.txt
#  ======================================
#  Tag v6.01.00 : Kancero6 tag calling test
#  ======================================
/gpfs/commons/groups/compbio/projects/Project_kancero

# Exome calling
/gpfs/commons/home/jshelton/stable/master/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla
# WGS calling
/gpfs/commons/home/jshelton/stable/master/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/calling/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
# GRCh38 WGS (pre-process)
/gpfs/commons/home/jshelton/stable/master/kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37 \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/pre_process/Project_somatic_GRCh38_WGS \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--trim False
# GRCh38 Exome (pre-process)
/gpfs/commons/home/jshelton/stable/master/kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--trim True \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/pre_process/Project_somatic_GRCh38_Exome



#  ======================================
#  Kancero6 merge test
#  ======================================
# RUNNING
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--recordless \
--project /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_Exome_ER \
pipeline post-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

# RUNNING (for WGS...)
# WGS
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_WGS_ER \
pipeline post-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/projects/Project_kancero/tag.v6.01.00/calling/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
#  ======================================
#  Kancero6 QC report
#  ======================================
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project ${project} \
pipeline create-qc-reports-beta \
--TN_file ${tn_file} \
--project_name "somatic_GRCh38_Exome" \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/reports/Project_somatic_GRCh38_Exome \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--analyst "Jennifer Shelton"




#  ======================================
#  Kancero6 QC pre-calling with collectWGS interval for GRCh38 test
#  ======================================
# RUNNING: GRCh37_decoy
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh37_decoy_WGS \
qc pre-calling \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/qc/Project_somatic_GRCh37_decoy_WGS \
--library WGS \
--genome Human_GRCh37_decoy
# RUNNING: GRCh37
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh37_WGS \
qc pre-calling \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/qc/Project_somatic_GRCh37_WGS \
--library WGS \
--genome Human_GRCh37

# Running... 6486422 6486421
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B01_SOM_WGS \
qc pre-calling \
--TN_file /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B01_SOM_WGS/compbio/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/qc/Project_NYGC_13104_B01_SOM_WGS \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

/opt/uge/bin/lx-amd64/qsub -sync no  -t 1-12 -tc 200 -P compbio -pe smp 4 -l h_rss=40G -N binest -j yes -o /gpfs/commons/groups/compbio/jshelton/kancero6/qc/Project_NYGC_13104_B01_SOM_WGS/compbio/logs/ -e /gpfs/commons/groups/compbio/jshelton/kancero6/qc/Project_NYGC_13104_B01_SOM_WGS/compbio/logs/ -hold_jid  {} /gpfs/commons/home/jshelton/stable/kancero/util/run_array.sh /gpfs/commons/groups/compbio/jshelton/kancero6/qc/Project_NYGC_13104_B01_SOM_WGS/compbio/scripts/qsub_binest.txt

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/kancero6/annotate/Project_somatic_GRCh38_WGS_ER \
pipeline usage

#  ======================================
#  Kancero6 calling porting example
#  ======================================
#Exome
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--recordless \
--project /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
# WGS
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
#  ======================================
#  Kancero6...
#  ======================================
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /data/analysis/Project_WGS_test_kancero \
conpair summary \
--genome Human_GRCh37 \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_project
# project
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /data/analysis/Project_WGS_test_kancero \
conpair project \
--genome Human_GRCh37 \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_project

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_project  \
pipeline usage

# sample
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /data/analysis/Project_WGS_test_kancero \
conpair sample \
--genome Human_GRCh37 \
--sample CA-0105T-D-W \
--sample_library WGS \
--sample2 CA-0105N-D-W \
--sample2_library WGS \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_sample_3


#  ======================================
#  Kancero6 QC plots test
#  ======================================
project='/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER'
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project ${project} \
pipeline create-reports-beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyst "Jennifer Shelton" \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/reports/Project_somatic_GRCh38_WGS \
--project_name "Test_reports"
project='/gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome'
tn_file='/gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt'
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project ${project} \
pipeline create-qc-reports-beta \
--TN_file ${tn_file} \
--project_name "somatic_GRCh38_Exome" \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/reports/Project_somatic_GRCh38_Exome \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--analyst "Jennifer Shelton"
# new directory style for kancero
project='/gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_WGS_ER'
tn_file='/gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt'
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project ${project} \
pipeline create-reports-beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyst "Jennifer Shelton" \
--project_name "somatic_GRCh38_WGS" \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/reports/Project_somatic_GRCh38_WGS_kancero \
--project_name "Test_reports"



#  ======================================
#  Kancero6 preprocess test
#  ======================================
# GRCh38 WGS (FAILED because of cluster issue)
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37 \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/preprocess/Project_somatic_GRCh38_WGS \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--trim False
# GRCh38 Exome (FAILED because of cluster issue)
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--trim True \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/preprocess/Project_somatic_GRCh38_Exome

#  ======================================
#  Kancero6 calling test
#  ======================================
/gpfs/commons/groups/compbio/projects/Project_kancero


#Exome
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--recordless \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
pipeline post-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
--q_project compbio \
--library Exome \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
# WGS
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
pipeline post-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--q_project compbio \
--library WGS \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
pipeline post-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--q_project compbio \
--library WGS \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla


python2.7 /gpfs/commons/home/jshelton/stable//kancero/util/subset_bam.py \
--bam /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B02_SOM_WGS/Sample_COLO-829BL_40/compbio/analysis/COLO-829BL_40.final.bam \
--temp_dir /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B05_SOM_WGS/compbio/Somatic_analysis/COLO-829_80--COLO-829BL_40/optitype_1.3.2/tmp \
--threads 8
#  ======================================
#  Kancero6 merge test
#  ======================================
# DONE
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--recordless \
--project /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_Exome_ER \
pipeline post-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

# DONE (for WGS...)
# WGS
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_WGS_ER \
pipeline post-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

#  ======================================
#  Kancero6 calling test
#  ======================================
# RUNNING (for new lancet...)
# Exome
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/kancero6/calling/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla
#  ======================================
#  Report test
#  ======================================
project='/gpfs/internal/analysis/slomai-1454/Project_SLO_13419_B01_PDX_Exome_AnalysisOnly'

~/stable/pipelines/somatic/kancero \
--colorized \
--project ${project} \
pipeline create-reports \
--TN_file /gpfs/commons/groups/compbio/projects/Project_SLO_13419_B01_PDX_Exome_AnalysisOnly/metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL \
--genome Human_GRCh37


# ======================================
# Pairs files
# ======================================
# WGS:
/gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt
# CA-0103T-D-W	CA-0103N-D-W
# CA-0103T-D-W	NA12878
/data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt
# CA-0103T-D-W	CA-0103N-D-W
# CA-0105T-D-W	CA-0105N-D-W
# CA-0105T-D-W	NA12878
# Exome:
/gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt
# CA-0103T-D-E	CA-0103N-D-E
# CA-0105T-D-E	CA-0105N-D-E
/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt
# CA-0103T-D-E	CA-0103N-D-E
# CA-0105T-D-E	CA-0105N-D-E
# #CA-0105T-D-E	NA12878 # no fastq files found by Lily
# ======================================
# Data location (tests requiring BAMs)
# ======================================
# WGS:
# /data/analysis/NYGC/Project_preprocess_somatic_GRCh38
# OLD: (deleted by sweng)
/nfs/sweng/validation/data/analysis/NYGC/Project_test_somatic_calling_GRCh38_WGS
#NEW:
/gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_WGS
# Exome:
# /data/analysis/test/Project_SomaticV2_GRCh38_WES
# OLD: (deleted by sweng)
/nfs/sweng/validation/data/analysis/NYGC/Project_test_somatic_calling_GRCh38_Exome
# NEW:
/gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome
# ======================================
# Data location (tests requiring FASTQs)
# ======================================
# Exome
/nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome
# PROPOSSED NEW:
/nfs/sweng/validation/data/analysis/NYGC/Project_test_somatic_preprocess_WGS
# WGS
/nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37
# PROPOSSED NEW:
/nfs/sweng/validation/data/analysis/NYGC/Project_test_somatic_preprocess_WGS


# test merge
# RUNNING
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--recordless \
--project /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER \
pipeline post-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla


/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--recordless \
--project /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER \
pipeline post-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla




# RUNNING (for svaba...)
# Exome
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling2/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling2/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla


#  ==============================
#  Make comparison Svaba time pipeline RUNNING

#  ==============================
# GRCh38 WGS (FAILED because of cluster issue)
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
--colorized \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/time/Project_somatic_GRCh38_WGS \
--library WGS \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

# GRCh38 Exome (FAILED because of cluster issue)
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla \
--out /gpfs/commons/groups/compbio/jshelton/time/Project_somatic_GRCh38_Exome
#  ==============================
#  Make comparison Mantis pipeline run
#  ==============================
# GRCh38 WGS (FAILED because of cluster issue)
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
--colorized \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/mantis/Project_somatic_GRCh38_WGS \
--library WGS \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

# GRCh38 Exome (FAILED because of cluster issue)
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla \
--out /gpfs/commons/groups/compbio/jshelton/mantis/Project_somatic_GRCh38_Exome


#  ==============================
#  Test new Strelka2 and Mutect2
#  ==============================
project='/gpfs/commons/groups/compbio/projects/Project_cram_compression'
project='/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER'
project='/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER'
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--project ${project} \
pipeline usage

project='/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER'
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--project ${project} \
pipeline create-reports-beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyst "Jennifer Shelton" \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--project_name "Test_mutect2_and_strelka2"

# rerun svaba that aborted with exit status 134
/opt/uge/bin/lx-amd64/qsub -sync no -P compbio -pe smp 1 -l h_vmem=32G -N svaba -j yes -o /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER/compbio/logs/ -e /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER/compbio/logs/ -hold_jid  {} /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER/compbio/scripts/run_CA-0105T-D-W--CA-0105N-D-W_svaba.sh
#Your job 6027150 ("svaba") has been submitted
#Replaces 5774642 task #2

# RUNNING (for svaba...)
# Exome
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_Exome_ER \
--q_project compbio \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER \
--q_project compbio \
--library WGS \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

#  ==============================
#  Write to East River
#  ==============================
# Exome
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
--q_project compbio \
--library Exome \
--analyses SNV INDEL SV CNV \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--q_project compbio \
--library WGS \
--analyses SNV INDEL SV CNV \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla


#  ==============================
#  Deterministic?
#  ==============================
# Exome DONE (with one core)
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_SomaticV2_GRCh38_WES \
pipeline pre-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome/metadata/tumor_normal_pairs.txt \
--trim True \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_downsamp_2 \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--padding 200 \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

#  ==============================
#  Run with new BAM sort
#  ==============================
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /gpfs/commons/groups/compbio/projects/Project_NYGC_13104_B02_SOM_WGS \
pipeline usage

repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_new_sort \
pipeline usage

repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37_decoy_WGS_new_sort \
pipeline usage


# GRCh38 WGS (FAILED because of cluster issue)
repo_dir='/gpfs/commons/home/jshelton/stable/staging/pipelines/'
${repo_dir}/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37 \
--colorized \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_WGS \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--trim False
# GRCh38 Exome (FAILED because of cluster issue)
repo_dir='/gpfs/commons/home/jshelton/stable/staging/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt \
--library Exome \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--trim True \
--out /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome

# GRCh37_decoy WGS
repo_dir='/gpfs/commons/home/jshelton/stable/staging/pipelines/'
${repo_dir}/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37 \
--colorized \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh37_decoy_WGS \
--library WGS \
--genome Human_GRCh37_decoy \
--trim False
# GRCh37_decoy Exome
repo_dir='/gpfs/commons/home/jshelton/stable/staging/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt \
--library Exome \
--genome Human_GRCh37_decoy \
--trim True \
--out /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh37_decoy_Exome
# GRCh37 WGS
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37 \
--colorized \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_WGS_preprocess.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh37_WGS \
--library WGS \
--genome Human_GRCh37 \
--trim False
# GRCh37 Exome
repo_dir='/gpfs/commons/home/jshelton/stable/staging/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/compare/tumor_normal_pairs_Exome_preprocess.txt \
--library Exome \
--genome Human_GRCh37 \
--trim True \
--out /gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh37_Exome
#  ==============================
#  Combine merge and sort
#  ==============================
# GRCh38 WGS DONE and identical!...
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
--colorized \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS_new_sort \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--two-plus False \
--analyses SNV INDEL SV CNV \
--pipeline-name Snv_Indel_CNV_SV_WGS_v6
# Exome DONE and identical!...
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--pipeline-name Snv_Indel_CNV_SV_Exome_v6 \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_new_sort


#  ==============================
#  Mantis
#  ==============================
# Exome
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
--q_project compbio \
--library Exome \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting_2 \
--q_project compbio \
--library Exome \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

# WGS
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--repository /gpfs/commons/home/jshelton/stable/pipelines/somatic \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--q_project compbio \
--library WGS \
--analyses SNV INDEL SV CNV \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

#  ==============================
#  Port preprocessing to ER
#  ==============================
# Exome
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
--q_project compbio \
--library Exome \
--analyses SNV INDEL SV CNV \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla
# WGS
/gpfs/commons/home/jshelton/stable/pipelines/somatic/kancero \
--colorized \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs_run_beta.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--q_project compbio \
--library WGS \
--analyses SNV INDEL SV CNV \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla

conda activate pipenv3
report_prefix='/gpfs/commons/home/jshelton/porting_requirements/porting_requirements_v6_WGS'
cp /gpfs/commons/home/jshelton/porting_requirements_final.pmd ${report_prefix}.pmd
/gpfs/commons/home/jshelton/miniconda2/envs/pipenv3/bin/pweave --kernel python3 -f md2html ${report_prefix}.pmd

report_prefix='/gpfs/commons/home/jshelton/porting_requirements/porting_requirements_v6_Exome'
cp /gpfs/commons/home/jshelton/porting_requirements_final.pmd ${report_prefix}.pmd
/gpfs/commons/home/jshelton/miniconda2/envs/pipenv3/bin/pweave --kernel python3 -f md2html ${report_prefix}.pmd

report_prefix='/gpfs/commons/home/jshelton/porting_requirements/porting_requirements_excavator2'

#  ==============================
#  Strelka2 compare RUNNING
#  ==============================
/gpfs/commons/home/jshelton/stable/pipelines-run-test/somatic/kancero \
--project /data/analysis/test/Project_SomaticV2_GRCh37_WGS_decoys \
--colorized \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/compare/Project_somatic_GRCh37_with_decoy_WGS \
--library WGS \
--genome Human_GRCh37_decoy \
--two-plus False \
--analyses SNV INDEL SV CNV \
--pipeline-name Snv_Indel_CNV_SV_WGS_v6
#  ==============================
#  Report writing tests
#  ==============================
~/stable/pipelines/somatic/kancero \
--project /gpfs/commons/groups/compbio/jshelton/compare/Project_somatic_GRCh37_with_decoy_WGS \
pipeline create-reports-beta \
--project_name somatic_GRCh37_with_decoy_WGS \
--analyst "Jennifer Shelton" \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--genome Human_GRCh37_decoy \
--analyses SNV INDEL SV CNV \
--library WGS

#  ==============================
#  New callers on GRCh37 RUNNING (haplotypecaller & excavator2 tests)
#  ==============================
# WGS Running...
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /data/analysis/test/Project_SomaticV2_GRCh37_WGS_decoys \
--colorized \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out_dir /gpfs/commons/groups/compbio/jshelton/compare/Project_somatic_GRCh37_with_decoy_WGS \
--library WGS \
--genome Human_GRCh37_decoy \
--two-plus False \
--analyses SNV INDEL SV CNV \
--pipeline-name Snv_Indel_CNV_SV_WGS_v6
# Exome DONE...
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c --project /data/analysis/test/Project_SomaticV2_GRCh37_WES_decoys  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh37_decoy \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37_Exome
# GRCh38 WGS DONE...
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38 \
--colorized \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS \
--library WGS \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--two-plus False \
--analyses SNV INDEL SV CNV \
--pipeline-name Snv_Indel_CNV_SV_WGS_v6
# Exome DONE...
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines/'
${repo_dir}/somatic/kancero \
--recordless \
-c \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--pipeline-name Snv_Indel_CNV_SV_Exome_v6 \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome

#  ==============================
#  Port preprocessing to ER
#  ==============================
# Exome
/gpfs/commons/home/jshelton/stable/master/kancero/kancero6 \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting/metadata/tumor_normal_pairs.txt \
--trim True \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting \
--q_project compbio \
--library Exome \
--header False \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--padding 200 \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla \
--substr .R1 \
--pdx False
# WGS
/gpfs/commons/home/jshelton/stable/master/kancero/kancero6 \
--other_projects /data/analysis/CLIA/Project_CLIV_10800_B05_SOM_WGS \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs.txt \
--trim False \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--q_project compbio \
--library WGS \
--header False \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla \
--substr .R1 \
--pdx False


#  ==============================
#  Report draft
#  ==============================
reformat_manifest='/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_downsamp/compbio/scripts/reformat_manifest.csv'
project_dir='/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_downsamp'
report_prefix="/gpfs/commons/home/jshelton/pipelines/somatic/reports/report_gatk4_WGS_downsample"

mkdir "${project_dir}/compbio/Reports"

final_reformat_manifest="${project_dir}/compbio/QC_test/reformatted_manifest.csv"
cp ${reformat_manifest} ${final_reformat_manifest}
cp /gpfs/commons/home/jshelton/pipelines/somatic/reports/report_gatk4_WGS.pmd \
"${report_prefix}.pmd"

/gpfs/commons/home/jshelton/pipelines/somatic/plotting/reformat_preprocess_qc_beta.py \
--manifest ${final_reformat_manifest} \
--out ${project_dir}/compbio/QC_test \
--library Exome
# make report
/gpfs/commons/home/jshelton/miniconda2/envs/pipenv/bin/pweave --kernel python2 -f md2html ${report_prefix}.pmd
# clean report
in_file="${report_prefix}.html"
out_file="${report_prefix}_clean.html"
grep -vFf - ${in_file} < <(grep -B 1 -A 1 "matplotlib.figure.Figure" ${in_file}) > ${out_file}


#  ==============================
#  Compare results EastRiver
#  ==============================
/data/analysis/polyakk-1791/Project_POL_13182_B01_SOM_WGS/QSUB_OUT_ERR/
# RUN Exome to compare Human_GRCh38_full_analysis_set_plus_decoy_hla (RE-RUNNING) <-
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines-run-test'
repo_dir='/gpfs/commons/home/jshelton/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome/metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_ER
# WGS RE-RUNNING
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS_ER
#  ==============================
#  Downsample
#  ==============================
# Exome DONE (with one core)
/gpfs/commons/home/jshelton/stable/pipelines-run-test/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_SomaticV2_GRCh38_WES \
pipeline pre-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome/metadata/tumor_normal_pairs.txt \
--trim True \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_downsamp \
--library Exome \
--port \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--padding 200 \
--interval-list SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla
# WGS DONE
/gpfs/commons/home/jshelton/stable/pipelines-run-test/somatic/kancero \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37 \
pipeline pre-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh37/metadata/tumor_normal_pairs.txt \
--trim False \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_downsamp \
--q_project compbio \
--library WGS \
--header False \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla


/gpfs/commons/home/jshelton/stable/pipelines-run-test/somatic/kancero
--other_projects /data/analysis/NYGC/Project_preprocess_somatic_GRCh37
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37
pipeline pre-process
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh37/metadata/tumor_normal_pairs.txt
--trim False
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_downsamp
--q_project compbio
--library WGS
--header False
--port
--read_length 152
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla

#  ==============================
#  Write porting requirements
#  ==============================
gunzip -c /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome/Sample_CA-0103T-D-E/fastq/*_001.R2.fastq.gz | head
ls /data/analysis/NYGC/Project_preprocess_somatic_GRCh37/Sample_CA-0103T-D-W/fastq/*_001.R2.fastq.gz

rm /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/Sample_sample/fastq/*

for file in $(ls /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome/Sample_CA-0103T-D-E/fastq/*_001.R1.fastq.gz); do
    dir=$( dirname ${file})
    base=$( basename ${file} | sed 's/CA-0103T-D-E/sample/')
    ln -s ${file} "/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/Sample_sample/fastq/${base}"
done

conda activate pipenv3

rm porting_requirements.pmd

/gpfs/commons/home/jshelton/pipelines/somatic/kancero \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting \
--colorized \
pipeline pre-process \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/metadata/tumor_normal_pairs.txt \
--library WGS \
--trim False \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--port \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting

cat porting_requirements.pmdheader porting_requirements.pmd > porting_requirements_final.pmd

/gpfs/commons/home/jshelton/miniconda2/envs/pipenv3/bin/pweave --kernel python3 -f md2html porting_requirements_final.pmd

/gpfs/commons/home/jshelton/miniconda2/envs/pipenv3/bin/pweave \
--kernel python3 \
-f md2html \
/gpfs/commons/home/jshelton/porting_requirements/porting_requirements_qc.pmd

#  ==============================
#  PDX check DONE (GOOD)
#  ==============================
/gpfs/commons/home/jshelton/stable/kancero/kancero6 \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_PDX_WGS \
pipeline pre-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_PDX_WGS/metadata/tumor_normal_pairs.txt \
--pdx True \
--header False \
--library WGS \
--substr .R1 \
--trim True \
--genome Human_GRCh37_decoy \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh37_PDX_WGS

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh37_PDX_WGS  \
pipeline usage

#  ==============================
#  Rat_Rnor_6.0: preprocess with old process RUNNING (both)
#  ==============================
repo_dir='/gpfs/commons/home/jshelton/pipelines'

# RUNNING:
python2.7 /gpfs/commons/home/jshelton/stable/pipelines/somatic/preprocess/preprocess_project.py \
/data/analysis/polyakk-1791/Project_POL_13182_B01_SOM_WGS

# RUNNING:
python2.7 /gpfs/commons/home/jshelton/pipelines/somatic/preprocess/preprocess_project.py \
/gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_somatic_Rat_Rnor_6_0_WGS_old_pipeline

python2.7 /gpfs/commons/home/jshelton/pipelines/somatic/preprocess/preprocess_project.py \
/gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_human_check_WGS

${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/Munshi-SouthJ/Project_MUN_12375_B01_GRM_WGS  \
pipeline pre-process \
--genome Rat_Rnor_6_0 \
--TN_file /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/tumor_normal_pairs.txt \
--library WGS \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_somatic_Rat_Rnor_6_0_WGS_pre-process

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_somatic_Rat_Rnor_6_0_WGS_pre-process  \
pipeline usage

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /data/analysis/NYGC/Project_NYGC_mem_PON_GRCh37_with_decoy_WGS  \
pipeline usage

#  ==============================
#  side-by-side tests (GOOD)
#  ==============================
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome  \
pipeline pre-process \
--gatk3 \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_decoy_Exome

${repo_dir}/somatic/kancero -c \
--recordless \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome  \
pipeline pre-process \
--gatk3 \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--TN_file /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome/compbio/metadata/tumor_normal_pairs.txt \
--library Exome \
--q_project compbio \
--out /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome

~/pipelines/somatic/kancero -c \
--project /nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh38_decoy_Exome \
pipeline usage

~/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet_2_core \
pipeline usage

~/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_somatic_Rat_Rnor_6_0_WGS_pre-process \
pipeline usage


project='/gpfs/commons/groups/compbio/jshelton/tests/gatk_3/Project_somatic_GRCh38_Exome_pre-process'
project='/gpfs/commons/groups/compbio/jshelton/tests/gatk_4_qc_beta/Project_somatic_GRCh38_Exome_pre-process'
project='/gpfs/commons/groups/compbio/jshelton/tests/gatk_4_spark/Project_somatic_GRCh38_Exome_pre-process'
~/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/TCGA/Project_TCGA_LUAD_WXS/optitype_results/ \
pipeline usage
#  ==============================
#  Rat_Rnor_6.0: preprocess with gatk 4.0
#  ==============================
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/Munshi-SouthJ/Project_MUN_12375_B01_GRM_WGS  \
pipeline pre-process \
--genome Rat_Rnor_6_0 \
--TN_file /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/tumor_normal_pairs.txt \
--library WGS \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_somatic_Rat_Rnor_6_0_WGS_pre-process

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/Rat_Rnor_6.0/Project_somatic_Rat_Rnor_6_0_WGS_pre-process  \
pipeline usage


#gatk_4_qc_beta
/gpfs/commons/groups/compbio/jshelton/tests/gatk_4_qc_beta/Project_somatic_GRCh38_WGS_pre-process/logs/09-03-18_13-32_job_ids_results_report.csv
# gatk_4_spark
/gpfs/commons/groups/compbio/jshelton/tests/gatk_4_spark/Project_somatic_GRCh38_WGS_pre-process/logs/09-03-18_13-31_job_ids_results_report.csv
# gatk_3
/gpfs/commons/groups/compbio/jshelton/tests/gatk_3/Project_somatic_GRCh38_WGS_pre-process/logs/09-03-18_11-17_job_ids_results_report.csv


#  ==============================
#  GRCh38: preprocess with gatk 3.5
#  ==============================
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome  \
pipeline pre-process \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome/metadata/tumor_normal_pairs.txt \
--gatk3 \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--library Exome \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/gatk_3/Project_somatic_GRCh38_Exome_pre-process

project='/gpfs/commons/groups/compbio/jshelton/tests/gatk_3/Project_somatic_GRCh38_Exome_pre-process'
project='/gpfs/commons/groups/compbio/jshelton/tests/gatk_4_qc_beta/Project_somatic_GRCh38_Exome_pre-process'
project='/gpfs/commons/groups/compbio/jshelton/tests/gatk_4_spark/Project_somatic_GRCh38_Exome_pre-process'
/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/gatk_3/Project_somatic_GRCh38_Exome_pre-process  \
pipeline usage


#  ==============================
#  GRCh38: preprocess with gatk 4.0
#  =========================
repo_dir='/gpfs/commons/home/jshelton/pipelines'
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome  \
pipeline pre-process \
--spark \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--library Exome \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/gatk_4_spark/Project_somatic_GRCh38_Exome_pre-process

ls -thl /gpfs/commons/groups/compbio/jshelton/tests/gatk_4_spark/Project_somatic_GRCh38_Exome_pre-process/logs/qdel* | head

${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--library Exome \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/gatk_4_qc_beta/Project_somatic_GRCh38_Exome_pre-process

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS  \
pipeline usage

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/gatk_4_qc_beta/Project_somatic_GRCh38_Exome_pre-process  \
pipeline usage

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/gatk_4_spark/Project_somatic_GRCh38_Exome_pre-process  \
pipeline usage

#  ==============================
#  CA-0105T-D-W and CA-0134T-D-W
#  ==============================
~/pipelines/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--library WGS \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/gatk_4_qc/Project_somatic_GRCh38_WGS_pre-process

# ================================================================================

# small
pipelines/somatic/integrated_analysis/create_production_pptx.r \
--parent ~/pipelines/somatic/integrated_analysis/ \
--project /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS \
--genome_templates /gpfs/commons/home/jshelton/pipelines/somatic/config/dna_genome_references.json \
--genome Human_GRCh37 \
--name TUV_12594_B01_SOM_WGS \
--analyst "Molly Johnson" \
--output_prefix /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small/Project_TUV_12594_B01_SOM_WGS.new.small \
--tumor_normal_pairs /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS/metadata/tumor_normal_pairs.txt \
--sort_qc 'magnitude' \
--sort_results 'pairing'

# small with participant
~/pipelines/somatic/integrated_analysis/create_production_pptx.r \
--parent ~/pipelines/somatic/integrated_analysis/ \
--project /data/analysis/reidb-821/Project_REI_12051_B01_SOM_WGS \
--genome_templates /gpfs/commons/home/jshelton/pipelines/somatic/config/dna_genome_references.json \
--genome Human_GRCh37 \
--name REI_12051_B01_SOM_WGS \
--analyst "Kanika Arora, Minita Shah, Anne-Katrin Emde" \
--output_prefix /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small_with_participant/REI_12051_B01_SOM_WGS_2016-12-07.new.small.par \
--tumor_normal_pairs ~/tumor_normal_pairs_w_participant.txt  \
--sort_qc 'magnitude' \
--sort_results 'magnitude'

# medium
~/pipelines/somatic/integrated_analysis/create_production_pptx.r \
--parent ~/pipelines/somatic/integrated_analysis/ \
--project /data/analysis/reidb-821/Project_REI_12051_B01_SOM_WGS \
--genome_templates /gpfs/commons/home/jshelton/pipelines/somatic/config/dna_genome_references.json \
--genome Human_GRCh37 \
--name REI_12051_B01_SOM_WGS \
--analyst "Kanika Arora, Minita Shah, Anne-Katrin Emde" \
--output_prefix /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/medium/REI_12051_B01_SOM_WGS.new.med \
--tumor_normal_pairs ~/test/medium_tumor_normal_pairs.txt \
--sort_qc 'magnitude' \
--sort_results 'pairing'
# large
~/pipelines/somatic/integrated_analysis/create_production_pptx.r \
--parent ~/pipelines/somatic/integrated_analysis/ \
--project /data/analysis/reidb-821/Project_REI_12051_B01_SOM_WGS \
--genome_templates /gpfs/commons/home/jshelton/pipelines/somatic/config/dna_genome_references.json \
--genome Human_GRCh37 \
--name REI_12051_B01_SOM_WGS \
--analyst "Kanika Arora, Minita Shah, Anne-Katrin Emde" \
--output_prefix /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/large/REI_12051_B01_SOM_WGS_2016-12-07.new.large \
--tumor_normal_pairs /data/analysis/reidb-821/Project_REI_12051_B01_SOM_WGS/metadata/tumor_normal_pairs.txt \
--sort_qc 'pairing' \
--sort_results 'magnitude'

#  ==============================
#  test contamination
#  ==============================
# new command structure:
# CA
~/pipelines/somatic/kancero \
--project /data/analysis/CLIA/Project_CLIR_12029_B01_SOM_WGS/ \
conpair CA \
--sample_name CA-0059T--CA-0059N \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_CA

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_CA/compbio/CA/Exome_WGS  \
pipeline usage
/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_CA/compbio/CA/RNA_WGS  \
pipeline usage

# summary (RUN AFTER PROJECT)(RUNNING)
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /data/analysis/Project_WGS_test_kancero \
conpair summary \
--genome Human_GRCh37 \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_project
# project
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /data/analysis/Project_WGS_test_kancero \
conpair project \
--genome Human_GRCh37 \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_project

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_project  \
pipeline usage

# sample
~/pipelines/somatic/kancero -c \
--other_projects /data/analysis/Project_WGS_test_kancero \
--project /data/analysis/Project_WGS_test_kancero \
conpair sample \
--genome Human_GRCh37 \
--sample CA-0073T-D-W \
--sample_library WGS \
--sample2 CA-0073N-D-W \
--sample2_library WGS \
--analyses CONPAIR \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_sample_2

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_WGS_test_kancero_sample  \
pipeline usage
# qc contamination
/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /data/analysis/zhengl-1638/Project_ZHE_12780_B01_SOM_Exome  \
qc contamination \
--library Exome \
--genome Human_GRCh37 \
--TN_file  /data/analysis/zhengl-1638/Project_ZHE_12780_B01_SOM_Exome/metadata/tumor_normal_pairs_contaminated.txt \
--out_dir /gpfs/commons/groups/compbio/jshelton/tests/Project_ZHE_12780_B01_SOM_Exome_contamination

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_ZHE_12780_B01_SOM_Exome_contamination  \
pipeline usage
#  ==============================
#  GRCh38:
#  ==============================
#  ==============================
#  GRCh38:test v6 pipeline CA-0105T-D-W and CA-0134T-D-W
#  ==============================
~/pipelines/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--library WGS \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS_pre-process

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS_pre-process  \
pipeline usage

# run WGS soon!!!
# RUN WGS to compare Human_GRCh38_full_analysis_set_plus_decoy_hla (RUNNING)
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines-run-test'
repo_dir='/gpfs/commons/home/jshelton/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh38  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_WGS  \
pipeline usage

#  ==============================
#  GRCh38:test v6 pipeline CA-0105T-D-E and CA-0134T-D-E
#  =========================
~/pipelines/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_Exome  \
pipeline pre-process \
--genome Human_GRCh38_full_analysis_set_plus_decoy_hla \
--library Exome \
--q_project compbio \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_pre-process

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_pre-process  \
pipeline usage

# old Excavator (DONE) <-
# fails for path errors
bash /gpfs/commons/home/jshelton/benchmark/SV_scripts/sv_calling_and_annotation/calling/excavator/run_excavator.sh \
/gpfs/commons/datasets/old-nygc-resources/GRCh38_1000genomes/GRCh38_full_analysis_set_plus_decoy_hla.fa \
125 \
/gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_v5b \
CA-0103T-D-E \
CA-0103N-D-E \
/gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome/compbio/Somatic_analysis/CA-0103T-D-E--CA-0103N-D-E/tmp/excavator2_1.1.2/output/SureSelect_V6plusCOSMIC.target.GRCh38_full_analysis_set_plus_decoy_hla.interval_list.bed \
 20000
# RUN Exome to compare Human_GRCh38_full_analysis_set_plus_decoy_hla (DONE) <-
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines-run-test'
repo_dir='/gpfs/commons/home/jshelton/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome


${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome  \
pipeline usage

# test lancet (DONE)
repo_dir='/gpfs/commons/home/jshelton/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet  \
pipeline usage

# test GRCh37 (DONE)

repo_dir='/gpfs/commons/home/jshelton/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/NYGC/Project_preprocess_somatic_GRCh37  \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37  \
pipeline usage

# test GRCh37 clinical (DONE)

repo_dir='/gpfs/commons/home/jshelton/pipelines'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/CLIA/Project_CLIV_11667_B01_SOM_Exome_ER_v2MEM \
pipeline run_beta \
--TN_file /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37_clia/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37_clia

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh37_clia  \
pipeline usage


# test lancet (RUNNING)
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines-run-test'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/test/Project_SomaticV2_GRCh38_WES  \
pipeline run_beta \
--TN_file /data/analysis/NYGC/Project_preprocess_somatic_GRCh38_Exome//metadata/tumor_normal_pairs.txt \
--library Exome \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet_2_core

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet_2_core  \
pipeline usage

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet_3_4_core  \
pipeline usage

/gpfs/commons/home/jshelton/pipelines/somatic/kancero -c \
--project /gpfs/commons/groups/compbio/jshelton/tests/Project_somatic_GRCh38_Exome_lancet  \
pipeline usage

# small kancero
repo_dir='/gpfs/commons/home/jshelton/stable/pipelines-run-test'
${repo_dir}/somatic/kancero -c \
--recordless \
--project /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS  \
pipeline slide_deck \
--TN_file /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS/metadata/tumor_normal_pairs.txt \
--library WGS \
--analyses SNV INDEL SV CNV \
--out /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small_kancero

pipelines/somatic/plotting/create_production_pptx.r \
--parent ~/pipelines/somatic/integrated_analysis/ \
--project /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS \
--genome_templates /gpfs/commons/home/jshelton/pipelines/somatic/config/dna_genome_references.json \
--genome Human_GRCh37 \
--name TUV_12594_B01_SOM_WGS \
--analyst "Molly Johnson" \
--slide_manifest /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small_kancero/compbio/Summary/slide_manifest.csv \
--summary_slide_manifest /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small_kancero/compbio/Summary/summary_slide_manifest.csv \
--output_prefix /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small/Project_TUV_12594_B01_SOM_WGS.new.small \
--tumor_normal_pairs /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS/metadata/tumor_normal_pairs.txt \
--sort_qc 'magnitude' \
--sort_results 'pairing'



pipelines/somatic/integrated_analysis/create_production_pptx.r \
--parent ~/pipelines/somatic/integrated_analysis/ \
--project /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS \
--genome_templates /gpfs/commons/home/jshelton/pipelines/somatic/config/dna_genome_references.json \
--genome Human_GRCh37 \
--name TUV_12594_B01_SOM_WGS \
--analyst "Molly Johnson" \
--output_prefix /gpfs/commons/groups/compbio/jshelton/tests/slidedeck/small/Project_TUV_12594_B01_SOM_WGS.new.small \
--tumor_normal_pairs /data/analysis/tuvesond-528/Project_TUV_12594_B01_SOM_WGS/metadata/tumor_normal_pairs.txt \
--sort_qc 'magnitude' \
--sort_results 'pairing'


