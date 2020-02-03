#!/usr/bin/env python2.7
#	USAGE: pytest.py
#   DESCRIPTION: Functions to test scripts. For more details see help(tool).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import logging as log
# hack for relative import in non-top level directory
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
util_dir = os.path.abspath(parent_dir + '/../util')
sys.path.append(util_dir)
sys.path.append(parent_dir + '/..')
import pipe
import Colorer
##########################################################################
##############                  Custom functions              ############
##########################################################################


def test_pipeline_job_ids():
    '''
        Test a basic preprocess run. Will test paths of reference file and the
        paths of the example FASTQ files. No paths will be resolved (they will 
        just be recorded as fake_path.txt)
    '''
    import Pre_process
    import DNA_qc
    project_dir = '/nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37'
    out_dir = '/gpfs/commons/groups/compbio/jshelton/unit_test/Project_preprocess_somatic_GRCh37'
    TN_file = parent_dir + '/data/tumor_normal_pairs_WGS_preprocess.txt'
    library = 'WGS'
    queue = 'fake.q'
    dry_run = False
    reference = 'Human_GRCh37'
    reference_fa = '/gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37.fasta'
    interval_list=None
    padding=None
    read1_substring='.R1'
    samples = ['CA-0103N-D-W', 'CA-0103T-D-W', 'CA-0105N-D-W',
               'CA-0105T-D-W', 'NA12878']
               
    run_steps = ['prep_flowcell', 'merge']
    info = pipe.Project(pipeline_steps=[],
                        pipe_name='',
                        out_dir=out_dir,
                        project=project_dir,
                        alternate_project_dirs=[],
                        library=library,
                        genome_templates_file = 'config/dna_genome_references.json',
                        json_templates_file = 'config/preprocess_beta.json',
                        interval_list=interval_list,
                        resolve=False, # resolve input BAMs in case from ER
                        reference=reference,
                        TN_file=TN_file,
                        job_type='array',
                        parent_dir=parent_dir + '/..',
                        q_project='compbio_test',
                        run_steps=run_steps,
                        dry_run=False,
                        port=False,
                        testing=True)
    info.new_bam = False
    info.read_length = '150'
    info.read1_substring = '.R1'
    info.use_header = 'False'
    info.trim = 'False'
    info.filter_mouse = 'False'
    info.gatk = 'gatk4'
    job_ids = Pre_process.run_alignment(info)# start Preprocess
    info = job_ids
    run_qc_jobs = DNA_qc.run_qc(info)
    print(run_qc_jobs)
    assert run_qc_jobs, 'Failed to run pre-process dry run for Human_GRCh37'

test_pipeline_job_ids()


