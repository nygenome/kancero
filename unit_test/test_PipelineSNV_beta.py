#!/usr/bin/env python2.7
#	USAGE: pytest.py
#   DESCRIPTION: Functions to test scripts. For more details see help(tool).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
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


class Input(object):
    
    
    def __init__(self):
        self.project_dir = '/nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37'
        self.out_dir = '/gpfs/commons/groups/compbio/jshelton/unit_test/Project_preprocess_somatic_GRCh37'
        self.TN_file = parent_dir + '/data/tumor_normal_pairs_WGS_preprocess.txt'
        self.library = 'WGS'
        self.reference = 'Human_GRCh38_full_analysis_set_plus_decoy_hla'
        self.reference_fa = '/gpfs/commons/datasets/old-nygc-resources/GRCh38_1000genomes/GRCh38_full_analysis_set_plus_decoy_hla.fa'
        self.interval_list=None
        self.padding=None
        self.samples = ['CA-0103N-D-W', 'CA-0103T-D-W', 'CA-0105N-D-W',
                   'CA-0105T-D-W', 'NA12878']
        self. run_steps = []
        self.info = pipe.Project(pipeline_steps=[],
                           pipe_name='',
                           out_dir=self.out_dir,
                           project=self.project_dir,
                           alternate_project_dirs=[],
                           library=self.library,
                           genome_templates_file = 'config/dna_genome_references.json',
                           json_templates_file = 'config/PipelineSNV_beta.json',
                           interval_list=self.interval_list,
                           resolve=False, # resolve input BAMs in case from ER
                           reference=self.reference,
                           TN_file=self.TN_file,
                           job_type='array',
                           parent_dir=parent_dir + '/..',
                           q_project='compbio_test',
                           run_steps=self.run_steps,
                           dry_run=False,
                           port=False,
                           testing=True)


def get_pairs(TN_file):
    '''
        Return list of tumor normal tuples.
    '''
    if not os.path.exists(TN_file):
        log.error('Tumor-normal file {0} cannot be found.\n'.format(TN_file))
        sys.exit(1)
    pairs = list()
    with open(TN_file) as TN:
        for line in TN:
            if not '#'==line[0]:
                toks = line.strip().split('\t')
                tumor = toks[0]
                try:
                    normal = toks[1]
                except:
                    continue
                pairs.append((tumor, normal))
    return pairs



def test_file_read():
    '''
        Test reading of a file.
    '''
    import PipelineSNV_beta
    import pickle
    insert_size_file = parent_dir + '/data/CA-0103N-D-W.dedup.MultipleMetrics.insert_size_metrics'
    insert_size_correct_file = parent_dir + '/data/CA-0103N-D-W.dedup.MultipleMetrics.insert_size_metrics.pkl'
    multiple_metrics_out = PipelineSNV_beta.read_file(insert_size_file)
    with open(insert_size_correct_file, 'rb') as correct_list:
        correct = pickle.load(correct_list)
    print(multiple_metrics_out)
    print(correct)
    assert multiple_metrics_out == correct, 'Failed to properly read file and convert to lines'


def test_reformat_multiple_metrics():
    '''
        Test getting of the MEAN insert size from Multiple Metrics output.
        '''
    import PipelineSNV_beta
    insert_size_file = parent_dir + '/data/CA-0103N-D-W.dedup.MultipleMetrics.insert_size_metrics'
    multiple_metrics_out = PipelineSNV_beta.read_file(insert_size_file)
    # get the median
    median_insert_size = PipelineSNV_beta.reformat_multiple_metrics(multiple_metrics_out=multiple_metrics_out,
                                                                    start_text='MEDIAN_INSERT_SIZE',
                                                                    value_column='MEDIAN_INSERT_SIZE')
    print('median_insert_size', median_insert_size)
    assert median_insert_size == '392', 'median_insert_size not the correct value'


def test_get_insert_size():
    '''
        Test getting of the MEAN insert size from Multiple Metrics output.
    '''
    import PipelineSNV_beta
    input = Input()
    insert_size_file = parent_dir + '/data/CA-0103N-D-W.dedup.MultipleMetrics.insert_size_metrics'
    # get the median
    median_insert_size = PipelineSNV_beta.get_insert_size(insert_size_file, input.info)
    print('median_insert_size', median_insert_size)
    assert median_insert_size == '392', 'median_insert_size not the correct value'

def test_biqseq2_config():
    '''
        Test a basic Bicseq2 run. Will test paths of reference file and the
        paths of the example FASTQ files. No paths will be resolved (they will
        just be recorded as fake_path.txt)
        '''
    import PipelineSNV_beta
    import pickle
    project_dir = '/nfs/sweng/validation/data/analysis/NYGC/Project_preprocess_somatic_GRCh37'
    out_dir = '/gpfs/commons/groups/compbio/jshelton/unit_test/Project_preprocess_somatic_GRCh37'
    TN_file = parent_dir + '/data/tumor_normal_pairs_WGS_preprocess.txt'
    library = 'WGS'
    reference = 'Human_GRCh38_full_analysis_set_plus_decoy_hla'
    reference_fa = '/gpfs/commons/datasets/old-nygc-resources/GRCh38_1000genomes/GRCh38_full_analysis_set_plus_decoy_hla.fa'
    interval_list=None
    padding=None
    samples = ['CA-0103N-D-W', 'CA-0103T-D-W', 'CA-0105N-D-W',
               'CA-0105T-D-W', 'NA12878']
    run_steps = []
    info = pipe.Project(pipeline_steps=[],
                       pipe_name='',
                       out_dir=out_dir,
                       project=project_dir,
                       alternate_project_dirs=[],
                       library=library,
                       genome_templates_file = 'config/dna_genome_references.json',
                       json_templates_file = 'config/PipelineSNV_beta.json',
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
    info.read_length = '150'
    tumor = 'CA-0105T-D-W'
    normal = 'CA-0105N-D-W'
    tmp_out_prefix = parent_dir + '/data'
    tumor_configs, normal_configs, uniq_coord_dir, tumor_norms, normal_norms = PipelineSNV_beta.write_bicseq2_config(info,
                                                                                                                     tumor,
                                                                                                                     normal,
                                                                                                                     tmp_out_prefix)
    with open(tmp_out_prefix + 'test_tumor_biqseq2.config.pkl', 'wb') as correct_list:
        pickle.dump(tumor_configs, correct_list)
    with open(tmp_out_prefix + 'test_normal_biqseq2.config.pkl', 'wb') as correct_list:
        pickle.dump(normal_configs, correct_list)

    with open(tmp_out_prefix + 'test_tumor_biqseq2.config.pkl', 'rb') as correct_list:
        tumor_correct = pickle.load(correct_list)
    with open(tmp_out_prefix + 'test_normal_biqseq2.config.pkl', 'rb') as correct_list:
        normal_correct = pickle.load(correct_list)
    print(tumor_configs)
    assert tumor_correct == tumor_configs, 'failed to match tumor config'
    print(normal_configs)
    assert normal_correct == normal_configs, 'failed to match normal config'



test_file_read()
test_get_insert_size()
test_biqseq2_config()


