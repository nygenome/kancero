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
import Colorer
##########################################################################
##############                  Custom functions              ############
##########################################################################


#def test_run_reformatting():
#    '''
#        Test the generic pipe construction of the first step in a pipeline script.
#    '''
#    import reformat_preprocess_qc
#    # =================================
#    # create fake flagstat step
#    # =================================
#    samples = ['TCGA-CV-6960-10A-01D-2317-26']
#    project_dir = '/nethome/jshelton/pipelines/somatic/unit_test/data'
#    reformatted = reformat_preprocess_qc.reformatted = reformat_flagstat(flagstat_out, sample, reformatted)
#    correct_first_command = ['sample\ttotal\tQC\tfailure\tduplicates\tmapped\tpaired in sequencing\tread1\tread2\tproperly paired\twith itself and mate mapped\tsingletons\twith mate mapped to a different chr\twith mate mapped to a different chr (mapQ>=5)\n',
#                              'test\t78781796\t0\t6094795\t78369021\t78781796\t39413793\t39368003\t74517773\t77905103\t463918\t1269983\t1266945\n']
#    assert correct_first_command == new_step.command, 'fail' + correct_first_command
#    return(True)

def test_pipe_resolve():
    '''
        Test the resolution of a path with pipe.
    '''
    import pipe
    project_dir = '/nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37'
    out_dir = '/gpfs/commons/groups/compbio/jshelton/unit_test/Project_preprocess_somatic_GRCh37'
    TN_file = parent_dir + '/data/tumor_normal_pairs_WGS_preprocess.txt'
    library = 'WGS'
    q_project = 'fake.q'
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
                        q_project=q_project,
                        run_steps=run_steps,
                        dry_run=False,
                        port=False,
                        testing=False)
    info.read_length = '150'
    info.read1_substring = '.R1'
    info.use_header = 'False'
    info.trim = 'False'
    info.filter_mouse = 'False'
    info.gatk = 'gatk4'
    good_path = info.resolve_input_path(['/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysis/CA-0105T-D-W--CA-0105N-D-W/strelka2/CA-0105T-D-W--CA-0105N-D-W.snv.strelka2.v2.9.3.vcf'])
    print('good_path', good_path)
    assert good_path, 'Failed to resolve a path with compbio'
    bad_path = info.resolve_input_path(['/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysia2/FAKE'])
    print('bad_path', bad_path)
    assert not bad_path, 'Passed a bad path when resolving'
    non_list = info.resolve_input_path('/gpfs/commons/groups/compbio/jshelton/calling/Project_somatic_GRCh38_WGS_ER/compbio/Somatic_analysia2/FAKE')
    print('non_list', non_list)
    assert not non_list, 'Should reject strings and require lists when resolving paths'
    non_compbio = info.resolve_input_path(['/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/Sample_TUMOR/compbio/analysis/TUMOR.final.bam'])
    print('non_compbio', non_compbio)
    assert non_compbio[0] == '/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting/Sample_TUMOR/analysis/TUMOR.final.bam', 'Should remove compbio subdirectory when resolving paths'

test_pipe_resolve()


