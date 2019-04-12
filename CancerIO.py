#!/usr/bin/env python2.7

# Common utility functions for cancer analysis.
#
# The module contains parsers for common caller output files:
#
#   GATK vcf
#   muTect vcf/txt
#   Strelka vcf
#   SomaticSniper vcf
#   VarScan vcf
#   Virmid vcf
#
# Version 0.62 2014-11-20
# Vladimir Vacic (vvacic@nygenome.org)
# New York Genome Center


import json
import os
import re
import sys
import subprocess


XPDF = '/nethome/vvacic/bin/xpdf'

autosomes = ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13',
    '14', '15', '16', '17', '18', '19', '20', '21', '22']

chrom_order = {
    '1'  : 1,    '2'  : 2,    '3'  : 3,    '4'  : 4,    '5'  : 5,
    '6'  : 6,    '7'  : 7,    '8'  : 8,    '9'  : 9,    '10' : 10,
    '11' : 11,   '12' : 12,   '13' : 13,   '14' : 14,   '15' : 15,
    '16' : 16,   '17' : 17,   '18' : 18,   '19' : 19,   '20' : 20,
    '21' : 21,   '22' : 22,   'X'  : 23
}

aa_3_to_1 = {
    'Ala' : 'A',    'Arg' : 'R',    'Asn' : 'N',    'Asp' : 'D',
    'Cys' : 'C',    'Glu' : 'E',    'Gln' : 'Q',    'Gly' : 'G',
    'His' : 'H',    'Ile' : 'I',    'Leu' : 'L',    'Lys' : 'K',
    'Met' : 'M',    'Phe' : 'F',    'Pro' : 'P',    'Ser' : 'S',
    'Thr' : 'T',    'Trp' : 'W',    'Tyr' : 'Y',    'Val' : 'V'
}

def convert_3_to_1(aa):
    for k,v in aa_3_to_1.iteritems():
        aa = re.sub(k, v, aa)
    return aa


class Project:
    def __init__(self, pi, project_name, cancer_type, project_type, comment):
        self.pi = pi
        self.project_name = project_name
        self.cancer_type = cancer_type
        self.project_type = project_type
        self.comment = comment

    def match(self, query):
        return False


def read_json(filename):
    """
    Read a JSON configuration file.
    """
    if not os.path.isfile(filename):
        print('ERROR: JSON file {0} cannot be found.'.format(filename))
        sys.exit(1)
    else:
        json_file = open(filename)
        try:
            obj = json.load(json_file)
        except (RuntimeError, TypeError, NameError, ValueError):
            print('ERROR: JSON file {0} cannot be parsed.'.format(filename))
            sys.exit(1)
        json_file.close()
        return obj


# NOTE: Are these two functions doing the same thing? VV
def read_key_value(filename):
    """
    Reads a KEY=VALUE pair file.
    """
    key_val = list()
    f = open(filename)
    for line in f:
        key,val = line.strip().split('=')
        key_val.append([key, val])
    f.close()
    return key_val

#def get_versions(file):
#    """
#    Reads a version key-value pair file. Unclear why this exists?
#    Only used in:
#    somatic/Future_GRCh38/parse_version_metadata_generate_cmds_GRCh38.py
#    this function fails pytest so will be shut off for now (unless its use surfaces)
#    """
#    f = open(file)
#    V = {l.split("=")[0]:l.split("=")[1].rstrip() for l in f if l[0] != "#" and l != "\n"}
#    f.close()
#    return(V)

 

def read_samples(PROJECT_DIR):
    """
    Returns a list of all samples in a project based on project directory structure.
    """
    samples = list()
    for s in os.listdir(PROJECT_DIR):
        if os.path.isdir(os.path.join(PROJECT_DIR, s)) and 'Sample_' in s:
            samples.append(re.sub('Sample_', '', s))
    return samples


def read_tumor_normal_pairs(tn_file):
    """
    Returns a list of tumor-normal pairs for a given project based on metadata file.
    """
    ##TUMOR_NORMAL_FILE = os.path.join(PROJECT_DIR, 'metadata', 'tumor_normal_pairs.txt')
    TUMOR_NORMAL_FILE = tn_file
    
    if not os.path.exists(TUMOR_NORMAL_FILE):
        print('ERROR: Tumor-normal file {0} cannot be found.\n'.format(TUMOR_NORMAL_FILE))
        sys.exit(1)

    pairs = list()
    f = open(TUMOR_NORMAL_FILE)
    for line in f:
        if '#'==line[0]:
            continue

        toks = line.strip().split('\t')
        tumor = toks[0]
        normal = toks[1]
        pairs.append([tumor, normal])
    f.close()
    return pairs

def read_tumor_groups(PROJECT_DIR):
    """
    Returns group of tumor samples for a given project based on a metadata file.
    """
    TUMOR_GROUP=os.path.join(PROJECT_DIR,'metadata','tumor_groups.txt')
    if not os.path.exists(TUMOR_GROUP):
	print('ERROR: Tumor group file {0} cannot be found.\n'.format(TUMOR_GROUP))
	sys.exit(1)
    groups=dict()
    f=open(TUMOR_GROUP)
    for line in f:
	if '#'==line[0]:
	    continue
	toks = line.strip().split('\t')
        tumor = toks[0]
	group = toks[1]
        groups[tumor]=group
    f.close()
    return groups

def find_matched_normal(tumor, pairs):
    """
    Given a tumor sample and a list of all tumor-normal pairs, returns the matched normal.
    """
    i = 0
    while (i < len(pairs)):
        if pairs[i][0] == tumor:
            return pairs[i][1]
        i += 1

    return None


def print_left_justified(lines):
    """
    Utility function to pretty print a matrix. 
    """
    column_lengths = list()

    for line in lines:
        for i in range(len(line)):
            if len(column_lengths) <= i:
                column_lengths.append(len(line[i]))
            elif len(line[i]) > column_lengths[i]:
                column_lengths[i] = len(line[i])

    for line in lines:
        buffer = line[0].ljust(column_lengths[0])
        for i in range(1, len(line)):
            buffer += ' {0}'.format(line[i].ljust(column_lengths[i]))
        print buffer


def run_script(script, arg_list):
    
    call_args = [script]
    call_args += arg_list
    arg_string = " ".join(call_args)
    exit_code = os.system(arg_string)
    return(exit_code)

queue_submit = re.compile('Your job (\d+) \(')
from subprocess import Popen, PIPE
import logging as log


def write_to_batch(script, script_args, job_description, input_description,
                   REPOSITORY, dev):
    '''
        Generic function to add a command to a batch script prior to qsub 
        submission.
    '''
    if os.path.isfile(script):
        # fix for running kancero from within program repo
        script = os.path.abspath(script)
    
    if not os.path.isfile(script):
        # fix for mixture of approaches to compose script paths SV vs SNV
        log.warning('adding repository to path... '.format(script))
        script = os.path.join(REPOSITORY, script)
        if not os.path.isfile(script):
            log.error('script can\'t be located: '.format(script))
    
    log.info('writing {0} for'
             ': {1}'.format(job_description, input_description))
    command_line = ' '.join([script, " ".join(script_args) + '\n']) # Join for grammatically correct command :)
#    log.info(command_line)
    dev.write(command_line)
    return('True')


def submit_job(script, arg_list, logfile="output.txt", errfile="error.txt",
               cores=1, wait_for=None, job_name=None, q_project='compbio',
               h_vmem=None, sync="no",
               additional_args=None, testing=False):
    '''
        Submit qsubs from kancero and some unknown other scripts. Writes/appends 
        to a qdel command for the days projects to <logfile_directory>/qdel_command_Y-m-d.sh.
        execute with
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_Y-m-d.sh
        e.g.
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_2016-08-25.sh
    '''
#    if testing: # add fake job ids for tests
#        wait_for = testing
    if additional_args is None:
        additional_args=[]
    ################################
    # Make qdel file for days jobs
    ################################
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%d")
    log_dir = os.path.dirname(logfile)
    qdel_file = log_dir + '/qdel_command_' + time_stamp + '.sh'
    if not os.path.isdir(log_dir):
        os.mkdir(log_dir, 0770)
    if not os.path.isfile(qdel_file):
        with open(qdel_file,'w') as qdel:
            qdel.write('#!/bin/bash\n')
            qdel.write('qdel ')
        try:
            os.chmod(qdel_file, 0660)
        except OSError:
            pass # group members can't chmod but if the file exists it was already 660
    ################################
    # Fix variables
    ################################
    QSUB = "/opt/uge/bin/lx-amd64/qsub"
    
    if job_name is None:
        name = ''
    else:
        name = "-N " + job_name
        
    if wait_for is None:
        wait_for = ''
    else:
        empty = True
        if isinstance(wait_for, str):
            for id in wait_for.split(','):
                if id != '':
                    empty = False
                    break
            if empty:
                wait_for = '{}'
        if isinstance(wait_for, list):
            for id in wait_for:
                if id != '':
                    empty = False
                    break # hack for when testing on vm freezes at hold_jid flag
            jobs = [wait for wait in wait_for if wait != '']
            if len(jobs) > 0:
                wait_for = ",".join(jobs)
            else:
                wait_for = '{}'

    
        if empty:
            wait_for = '{}'
        wait_for = "-hold_jid " + wait_for
    if h_vmem is None:
        h_vmem = ''
    else:
        h_vmem = "-l h_vmem=" + h_vmem
        
    add_args = " ".join(additional_args) # -V
    ################################
    # Write comand
    ################################
    command_list = [QSUB, '-P', q_project, '-sync', sync, add_args,'-pe smp',
                    str(cores), h_vmem, name, '-o', logfile, '-e',
                    errfile, wait_for, script] + arg_list
    command_line = ' '.join(command_list) # Join for grammatically correct command :)
    print(command_line)
    ################################
    # Write qsub
    ################################
    time_stamp_long = strftime("%Y-%m-%dT%H:%M:%S")
    i = 1
    # ==============================
    # hack switch to taking
    # project dir as arg
    # ==============================
    script_dir = re.sub('QSUB_OUT_ERR','scripts',os.path.dirname(logfile))
    script_dir = re.sub('logs','scripts',os.path.dirname(logfile))
    if not os.path.isdir(script_dir):
        os.mkdir(script_dir, 0770)
    while True:
        qsub_file = script_dir + '/qsub_' + job_name + '_' + str(i) + '_' \
            + time_stamp_long + '.sh'
        if not os.path.isfile(qsub_file):
            with open(qsub_file,'w') as qsub:
                qsub.write('#!/bin/bash\n')
                qsub.write(command_line + '\n')
                break
            try:
                os.chmod(qsub_file, 0660)
            except OSError:
                pass # group members can't chmod but if the file exists it was already 660
        else:
            i += 1
    ################################
    # Create logs
    ################################
    if not '$JOB_ID' in logfile:
        with open(logfile, 'w') as log_file:
            pass
        try:
            os.chmod(logfile, 0660)
        except OSError:
            pass
        with open(errfile, 'w') as err_file:
            pass
        try:
            os.chmod(errfile, 0660)
        except OSError:
            pass
    ################################
    # Submit qsub
    ################################
    run = Popen(['bash', qsub_file ], stdout=PIPE,stderr=subprocess.STDOUT) # split
    # for proper Popend call
    job_id = ''
    while True:
        line = run.stdout.readline()
        if line != '':
            sys.stdout.write(line)
            if queue_submit.match(line) != None:
                job_id = queue_submit.match(line).group(1)
        if line == '' and run.poll() != None:
            break
    run.wait()
    if run.returncode == 0:
        log.info('Completed qsub without cluster reporting an error: ' + str(job_id))
    else:
        log.error(str(job_id) + 'failed with exit status: ' + str(run.returncode))
    if testing: # add fake job ids for tests
        job_id = '12345'
    ################################
    # Update qdel file for day's jobs
    ################################
    if logfile is not None:
        with open(qdel_file,'a') as qdel:
            qdel.write(job_id + ' ')
    return(job_id)


def submit_array_job(script, arg_list,
                     logfile="output.txt", errfile="error.txt",
                     cores=1, wait_for='{}', job_name='kancero_job',
                     h_vmem='1G', sync="no",
                     q_project='compbio',
                     additional_args=None,
                     array_count=1, testing=False):
    '''
        Submit array job qsubs from kancero and some unknown other scripts. 
        Writes/appends to a qdel command for the days projects to <logfile_directory>/qdel_command_Y-m-d.sh.
        execute with
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_Y-m-d.sh
        e.g.
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_2016-08-25.sh
    '''
    ################################
    # Make qdel file for days jobs
    ################################
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%d")
    log_dir = os.path.dirname(logfile)
    qdel_file = log_dir + '/qdel_command_' + time_stamp + '.sh' # make a file for deletion of jobs later
    if not os.path.isdir(log_dir):
        os.mkdir(log_dir, 0770)
    if not os.path.isfile(qdel_file):
        with open(qdel_file,'w') as qdel:
            qdel.write('#!/bin/bash\n')
            qdel.write('qdel ')
        try:
            os.chmod(qdel_file, 0660)
        except OSError:
            pass # group members can't chmod but if the file exists it was already 660
    ################################
    # Fix variables
    ################################
    QSUB = "/opt/uge/bin/lx-amd64/qsub"
    if not wait_for == '{}':
        jobs = [wait for wait in wait_for if wait != '']
        if len(jobs) > 0:
            wait_for = ",".join(jobs)
        else:
            wait_for = '{}'

    if additional_args is None:
        additional_args=[]
    add_args = " ".join(additional_args) # -V
    ################################
    # Write comand
    ################################
    command_list = [QSUB,'-P', q_project, '-sync', sync, add_args,
                    '-t', '1-' + str(array_count) ,
                    '-pe smp', str(cores),
                    '-l h_vmem=' + h_vmem,
                    '-N', job_name,
                    '-o', logfile,
                    '-e', errfile,
                    '-hold_jid ', wait_for,
                    script] + arg_list
    command_line = ' '.join(command_list) # Join for grammatically correct command :)
    print(command_line)
    ################################
    # Write qsub
    ################################
    time_stamp_long = strftime("%Y-%m-%dT%H:%M:%S")
    i = 1
    # ==============================
    # hack switch to taking
    # project dir as arg
    # ==============================
    script_dir = re.sub('QSUB_OUT_ERR','scripts',os.path.dirname(logfile))
    script_dir = re.sub('logs','scripts',os.path.dirname(logfile))
    if not os.path.isdir(script_dir):
        os.makedirs(script_dir, 0770)
    while True:
        qsub_file = script_dir + '/qsub_' + job_name + '_' + str(i) + '_' \
            + time_stamp_long + '.sh'
        if not os.path.isfile(qsub_file):
            with open(qsub_file,'w') as qsub:
                qsub.write('#!/bin/bash\n')
                qsub.write(command_line + '\n')
                break
            try:
                os.chmod(qsub_file, 0660)
            except OSError:
                pass # group members can't chmod but if the file exists it was already 660
        else:
            i += 1
    ################################
    # Create logs
    ################################
    if not '$JOB_ID' in logfile:
        with open(logfile, 'w') as log_file:
            pass
        try:
            os.chmod(logfile, 0660)
        except OSError:
            pass
        with open(errfile, 'w') as err_file:
            pass
        try:
            os.chmod(errfile, 0660)
        except OSError:
            pass
    ################################
    # Submit qsub
    ################################
    run = Popen(['bash', qsub_file ], stdout=PIPE,stderr=subprocess.STDOUT) # split
    # for proper Popend call
    job_id = ''
    array_submit = re.compile('.*job-array (.*)\.1-.*')
    while True:
        line = run.stdout.readline()
        if line != '':
            sys.stdout.write(line)
            if array_submit.match(line) != None:
                job_id = array_submit.match(line).group(1)
        if line == '' and run.poll() != None:
            break
    run.wait()
    if run.returncode == 0:
        log.info('Completed qsub without cluster reporting an error: ' + str(job_id))
    else:
        log.error(str(job_id) + 'failed with exit status: ' + str(run.returncode))
    if testing: # add fake job ids for tests
        job_id = '67891'
    ################################
    # Update qdel file for day's jobs
    ################################
    if logfile is not None:
        with open(qdel_file,'a') as qdel:
            qdel.write(job_id + ' ')
    return(job_id)


################################################################################

class Gene:
    def __init__(self, symbol):
        self.symbol = symbol
        self.uniprot = '-'
        self.snv = list()
        self.snv_vaf = list()
        self.indel = list()
        self.indel_vaf = list()
        self.log2_ratio = 0
        self.expression_z_score = 0
        self.expression_count = 0
        self.cancer_gene_census = False
        self.oncogene = False
        self.tumor_suppressor = False

class SNV:
    def __init__(self, chrom, position, rsid, ref, var, caller):
        self.chrom = chrom
        self.position = position
        self.rsid = rsid
        self.ref = ref
        self.var = var
        self.caller = caller
        self.score = 0
        self.normal_ref = 0
        self.normal_var = 0
        self.tumor_ref = 0
        self.tumor_var = 0
        self.var_filter = ''
        self.num_callers = 1

class Indel:
    def __init__(self, chrom, position, rsid, ref, var, caller):
        self.chrom = chrom
        self.position = position
        self.rsid = rsid
        self.ref = ref
        self.var = var
        self.caller = caller
        self.score = 0
        self.normal_ref = 0
        self.normal_var = 0
        self.tumor_ref = 0
        self.tumor_var = 0
        self.var_filter = ''
        self.num_callers = 1

    def length(self):
        return len(self.var) - len(self.ref)


def compare_variants(a, b):
    if a.chrom != b.chrom:
        return chrom_order[a.chrom] - chrom_order[b.chrom]
    elif a.position != b.position:
        return a.position - b.position
    else:
        return cmp(a.caller, b.caller)

def is_indel(ref, alt):
    if len(ref) > 1:
        return True
    else:
        for t in alt.split(','):
            if len(t) > 1:
                return True 
    return False


################################################################################

def parse_vcf_line(line, full_names=False):
    general = dict()
    normal = dict()
    tumor = dict()

    toks = line.strip().split('\t')
    # 0    CHROM
    # 1    POS
    # 2    ID
    # 3    REF
    # 4    ALT
    # 5    QUAL
    # 6    FILTER
    # 7    INFO
    # 8    FORMAT
    # 9    NORMAL
    # 10   TUMOR

    general['CHROM'] = toks[0]
    general['POS'] = toks[1] 
    general['ID'] = toks[2]
    general['REF'] = toks[3]
    general['ALT'] = toks[4]
    
    if '.' != toks[5]:
        general['QUAL'] = toks[5]
    if '.' != toks[6]:
        general['FILTER'] = toks[6]

    for t in toks[7].split(';'):
        keyval = t.split('=')
        if full_names is False and "_" in keyval[0]:
            keyval[0] = keyval[0].split("_")[1]
        if len(keyval) == 2:
            general[keyval[0]] = keyval[1]
        else:
            general[keyval[0]] = True 

    if len(toks) > 8:
        keys = toks[8].split(':')
        if full_names is False:
            keys = [ k.split("_")[1] if "_" in k else k for k in keys ]
        else:
            keys = [ k for k in keys ]

        values = toks[9].split(':')
        for i in range(len(values)):
            #if "_" in keys[i]:
                #keys[i] = keys[i].split("_")[1]
            normal[keys[i]] = values[i]

    if len(toks) > 10:
        values = toks[10].split(':')
        for i in range(len(values)):
            tumor[keys[i]] = values[i]

    return { 'general' : general, 'normal' : normal, 'tumor' : tumor } 



################################################################################
#
# SNV callers
#
################################################################################

def parse_gatk_snv_vcf(vcf_file, caller='gatk'):
    snvs = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0  CHROM    1
        # 1  POS      10109
        # 2  ID       .
        # 3  REF      A
        # 4  ALT      T
        # 5  QUAL     400.77
        # 6  FILTER   .
        # 7  INFO     AC=1;AF=0.500;AN=2;BaseQRankSum=1.477;DP=246;Dels=0.02;FS=0.787;HaplotypeScore=54.0375;MLEAC=1;MLEAF=0.500;MQ=15.06;MQ0=118;MQRankSum=0.379;QD=1.63;ReadPosRankSum=-1.098
        # 8  FORMAT   GT:AD:DP:GQ:PL
        # 9  TUMOR    0/1:171,68:242:99:429,0,831

        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'],
                  caller)

        snv.score = parsed_line['general']['QUAL']

        snv.normal_ref = 0
        snv.normal_var = 0

        # GATK is tumor-only, so there's no tumor-normal pairing, so column 10 is 'normal'
        tumor_reads = parsed_line['normal']['AD'].split(',')  
        snv.tumor_ref = int(tumor_reads[0])
        snv.tumor_var = int(tumor_reads[1])
        snvs.append(snv)

    f.close()

    return snvs


def parse_lofreq_snv_vcf(vcf_file, caller='lofreq', filtered_only=True):
    snvs = list()
    
    f = open(vcf_file)
    for line in f:
        if line[0] == '#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        
        #the file is already filtered!!!!
        
        # 0   CHROM   1
        # 1   POS 10147
        # 2   ID  .
        # 3   REF C
        # 4   ALT A
        # 5   QUAL    56
        # 6   FILTER  PASS
        # 7   INFO    AF=0.205882;DP=34;DP4=2,25,0,7;SB=0;UQ=51
        # 8   FORMAT  DP:NR:NA:OR:OA:BR:BA:MR:MA
        # 9   NORMAL
        # 10  TUMOR   85:75:10:0:0:17,31,35:33,33,35:23,46,60:0,29,29
        
        ##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw Depth">
        ##INFO=<ID=AF,Number=1,Type=Float,Description="Allele Frequency">
        ##INFO=<ID=SB,Number=1,Type=Integer,Description="Phred-scaled strand bias at this position">
        ##INFO=<ID=DP4,Number=4,Type=Integer,Description="Counts for ref-forward bases, ref-reverse, alt-forward and alt-reverse bases">
        ##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indicates that the variant is an INDEL.">
        ##INFO=<ID=CONSVAR,Number=0,Type=Flag,Description="Indicates that the variant is a consensus variant (as opposed to a low frequency variant).">
        ##FILTER=<ID=min_dp_10,Description="Minimum Coverage 10">
        ##FILTER=<ID=sb_holmbonf,Description="Strand-Bias Multiple Testing Correction: holmbonf corr. pvalue > 0.010000">
        ##FILTER=<ID=snvqual_bonf,Description="SNV Quality Multiple Testing Correction: bonf corr. pvalue < 10.000000">
        ##INFO=<ID=UNIQ,Number=0,Type=Flag,Description="Unique, i.e. not detectable in paired sample">
        ##INFO=<ID=UQ,Number=1,Type=Integer,Description="Phred-scaled uniq score at this position">
        ##FILTER=<ID=uq_fdr,Description="Uniq Multiple Testing Correction: fdr corr. pvalue < 0.001000">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth at this position for this sample">
        ##FORMAT=<ID=NR,Number=1,Type=Integer,Description="Number of reference bases">
        ##FORMAT=<ID=NA,Number=1,Type=Integer,Description="Number of alternate bases">
        ##FORMAT=<ID=OR,Number=1,Type=Integer,Description="Number of orphan reads supporting reference bases">
        ##FORMAT=<ID=OA,Number=1,Type=Integer,Description="Number of orphan reads supporting alternate bases">
        ##FORMAT=<ID=BR,Number=3,Type=Integer,Description="Minimum, median and maximum base-qualities for reference bases">
        ##FORMAT=<ID=BA,Number=3,Type=Integer,Description="Minimum, median and maximum base-qualities for alternate bases">
        ##FORMAT=<ID=MR,Number=3,Type=Integer,Description="Minimum, median and maximum mapping-qualities for reference bases">
        ##FORMAT=<ID=MA,Number=3,Type=Integer,Description="Minimum, median and maximum mapping-qualities for alternate bases">
        
        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue
        
        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'],
                  caller)
        try:
            snv.score = parsed_line['general']['QUAL']
        except:
            snv.score = 1
        snv.filter = parsed_line['general']['FILTER']
        
        try:
            snv.normal_ref = int(parsed_line['general']['NDP']) - int(parsed_line['general']['NAC'])
            snv.normal_var = int(parsed_line['general']['NAC'])
        except:
            snv.normal_ref = int(parsed_line['general']['LOFREQ_NDP']) - int(parsed_line['general']['LOFREQ_NAC'])
            snv.normal_var = int(parsed_line['general']['LOFREQ_NAC'])
        try:
            tumor_reads = parsed_line['general']['DP4'].split(',')
        except:
            tumor_reads = parsed_line['general']['LOFREQ_DP4'].split(',')
        snv.tumor_ref = int(tumor_reads[0]) + int(tumor_reads[1])
        snv.tumor_var = int(tumor_reads[2]) + int(tumor_reads[3])
        snvs.append(snv)


    f.close()

    return snvs

def parse_caller_UAC(vcf_file, caller):
    
    variants = list()
    
    f = open(vcf_file)
    for line in f:
        if line[0] == '#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        
        if "," in parsed_line['general']['ALT']:    # Biallelic markers only
            continue
        
        if len(parsed_line['general']['ALT']) == len(parsed_line['general']['REF']) == 1:
            
            is_indel = False
        
            variant = SNV(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'],
                      caller)
        else:
            variant = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'], 
                      caller)
            
            
        if "strelka" in caller:
            if is_indel is False:
                variant.score = parsed_line['general']['QSS']
            else:
                variant.score = parsed_line['general']['QSI']
        else:
            try:
                variant.score = int(round(float(parsed_line['general']['QUAL'])))
            except:
                variant.score = 1
        variant.filter = parsed_line['general']['FILTER']
        
        uac = parsed_line['general']['UAC']
        variant.normal_ref, variant.normal_var, variant.tumor_ref, variant.tumor_var = map(int, uac.split(","))

        variants.append(variant)

    f.close()
    return variants


def parse_snv_caller_UAC(vcf_file, caller):
    
    snvs = list()
    
    f = open(vcf_file)
    for line in f:
        if line[0] == '#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        
        if "," in parsed_line['general']['ALT']:    # Biallelic markers only
            continue
        
        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'],
                  caller)
        if caller == "strelka":
            snv.score = parsed_line['general']['QSS']
        else:
            try:
                snv.score = int(round(float(parsed_line['general']['QUAL'])))    
            except:
                snv.score = 1
        snv.filter = parsed_line['general']['FILTER']
        
        uac = parsed_line['general']['UAC']
        snv.normal_ref, snv.normal_var, snv.tumor_ref, snv.tumor_var = map(int, uac.split(","))

        snvs.append(snv)

    f.close()
    return snvs

def parse_indel_caller_UAC(vcf_file, caller):
    
    indels = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        
        if "," in parsed_line['general']['ALT']:    # Biallelic markers only
            continue

        if 'SOMATIC' not in parsed_line['general']:
            continue

        indel = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'], 
                      caller)
        if caller == "strelka":
            indel.score = parsed_line['general']['QSI']
        else:
            try:
                indel.score = int(round(float(parsed_line['general']['QUAL'])))
            except:
                indel.score = 1
        
        uac = parsed_line['general']['UAC']
        indel.normal_ref, indel.normal_var, indel.tumor_ref, indel.tumor_var = map(int, uac.split(","))

        indels.append(indel)

    f.close() 

    return indels


def parse_mutect_snv_txt(txt_file, caller='mutect'):
    snvs = list()
    column_names = dict()

    f = open(txt_file)
    for line in f:
        toks = line.strip().split('\t')
        #
        # For muTect 1.1.4
        #
        # 0	contig	1
        # 1	position	10002
        # 2	context	NNTxACC
        # 3	ref_allele	A
        # 4	alt_allele	C
        # 5	tumor_name	RCC2
        # 6	normal_name	RCCN2
        # 7	score	0
        # 8	dbsnp_site	NOVEL
        # 9	covered	COVERED
        # 10	power	0.992091
        # 11	tumor_power	0.992094
        # 12	normal_power	0.999997
        # 13	total_pairs	307
        # 14	improper_pairs	4
        # 15	map_Q0_reads	221
        # 16	t_lod_fstar	0
        # 17	tumor_f	0
        # 18	contaminant_fraction	0.02
        # 19	contaminant_lod	1.241498
        # 20	t_ref_count	2
        # 21	t_alt_count	0
        # 22	t_ref_sum	63
        # 23	t_alt_sum	0
        # 24	t_ref_max_mapq	29
        # 25	t_alt_max_mapq	0
        # 26	t_ins_count	2
        # 27	t_del_count	2
        # 28	normal_best_gt	AA
        # 29	init_n_lod	33.386544
        # 30	n_ref_count	111
        # 31	n_alt_count	0
        # 32	n_ref_sum	3465
        # 33	n_alt_sum	0
        # 34	judgement	REJECT   

        if 'contig'==toks[0]:
            for i in range(len(toks)):
                column_names[toks[i]] = i
            continue

        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        if len(toks)<32:
            continue
    
        if toks[ column_names['judgement'] ]=='REJECT':
            continue
    
        if toks[ column_names['alt_allele'] ] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        snv = SNV(toks[ column_names['contig'] ],
                  int(toks[ column_names['position'] ]),
                  '.',
                  toks[ column_names['ref_allele'] ],
                  toks[ column_names['alt_allele'] ],
                  caller)

        snv.score = int(round(float(toks[ column_names['t_lod_fstar'] ]))) 
        snv.normal_ref = int(toks[ column_names['n_ref_count'] ])
        snv.normal_var = int(toks[ column_names['n_alt_count'] ])
        snv.tumor_ref = int(toks[ column_names['t_ref_count'] ])
        snv.tumor_var = int(toks[ column_names['t_alt_count'] ])

        snvs.append(snv)

    f.close()

    return snvs


def parse_mutect_snv_vcf(vcf_file, caller='mutect'):
    snvs = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line) 
        # 0  1
        # 1  245280
        # 2  .
        # 3  T
        # 4  C
        # 5  .
        # 6  PASS
        # 7  SOMATIC;VT=SNP
        # 8  GT:AD:BQ:DP:FA:SS
        # 9  0/1:58,5:26:63:0.079:2
        # 10 0:49,0:.:29:0.00:0

        ##FILTER=<ID=PASS,Description="Accept as a confident somatic mutation">
        ##FILTER=<ID=REJECT,Description="Rejected as a confident somatic mutation">
        ##FORMAT=<ID=AD,Number=.,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
        ##FORMAT=<ID=BQ,Number=A,Type=Float,Description="Average base quality for reads supporting alleles">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">
        ##FORMAT=<ID=FA,Number=A,Type=Float,Description="Allele fraction of the alternate allele with regard to reference">
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">
        ##FORMAT=<ID=SS,Number=1,Type=Integer,Description="Variant status relative to non-adjacent Normal,0=wildtype,1=germline,2=somatic,3=LOH,4=post-transcriptional modification,5=unknown">
        ##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP Membership">
        ##INFO=<ID=MQ0,Number=1,Type=Integer,Description="Total Mapping Quality Zero Reads">
        ##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic event">
        ##INFO=<ID=VT,Number=1,Type=String,Description="Variant type, can be SNP, INS or DEL">

        if 'SOMATIC' not in parsed_line['general']:
            continue

        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  '.',
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'], 
                  caller)
        try:
            snv.score = parsed_line['general']['QUAL']
        except:
            snv.score = 1

        normal_reads = parsed_line['normal']['AD'].split(',')
        snv.normal_ref = int(normal_reads[0])
        snv.normal_var = int(normal_reads[1])
        tumor_reads = parsed_line['tumor']['AD'].split(',')
        snv.tumor_ref = int(tumor_reads[0])
        snv.tumor_var = int(tumor_reads[1])

        snvs.append(snv)

    f.close() 

    return snvs


def parse_somaticsniper_snv_vcf(vcf_file, caller='ssniper'):
    snvs = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0  CHROM    1
        # 1  POS      10177
        # 2  ID       .  <-- useless
        # 3  REF      A
        # 4  ALT      C
        # 5  QUAL     .  <-- useless
        # 6  FILTER   .  <-- useless
        # 7  INFO     .  <-- useless
        # 8  FORMAT   GT:IGT:DP:DP4:BCOUNT:GQ:JGQ:VAQ:BQ:MQ:AMQ:SS:SSC
        # 9  NORMAL   0/0:0/0:28:17,3,6,2:20,8,0,0:16:.:0:28:12:12:0:.
        # 10 TUMOR    0/1:0/1:62:31,9,10,12:40,22,0,0:37:.:37:28,25:16:16,15:2:19
    
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=IGT,Number=1,Type=String,Description="Genotype when called independently (only filled if called in joint prior mode)">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total read depth">
        ##FORMAT=<ID=DP4,Number=4,Type=Integer,Description="# high-quality ref-forward bases, ref-reverse, alt-forward and alt-reverse bases">
        ##FORMAT=<ID=BCOUNT,Number=4,Type=Integer,Description="Occurrence count for each base at this site (A,C,G,T)">
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
        ##FORMAT=<ID=JGQ,Number=1,Type=Integer,Description="Joint genotype quality (only filled if called in join prior mode)">
        ##FORMAT=<ID=VAQ,Number=1,Type=Integer,Description="Variant allele quality">
        ##FORMAT=<ID=BQ,Number=.,Type=Integer,Description="Average base quality">
        ##FORMAT=<ID=MQ,Number=1,Type=Integer,Description="Average mapping quality across all reads">
        ##FORMAT=<ID=AMQ,Number=.,Type=Integer,Description="Average mapping quality for each allele present in the genotype">
        ##FORMAT=<ID=SS,Number=1,Type=Integer,Description="Variant status relative to non-adjacent Normal, 0=wildtype,1=germline,2=somatic,3=LOH,4=unknown">
        ##FORMAT=<ID=SSC,Number=1,Type=Integer,Description="Somatic Score">

        if '2' != parsed_line['tumor']['SS']:    # Somatic only
            continue

        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'],
                  caller)

        snv.score = parsed_line['tumor']['SSC']

        normal_reads = parsed_line['normal']['DP4'].split(',')
        snv.normal_ref = int(normal_reads[0]) + int(normal_reads[1])
        snv.normal_var = int(normal_reads[2]) + int(normal_reads[3])
        tumor_reads = parsed_line['tumor']['DP4'].split(',')
        snv.tumor_ref = int(tumor_reads[0]) + int(tumor_reads[1])
        snv.tumor_var = int(tumor_reads[2]) + int(tumor_reads[3])
        snvs.append(snv)

    f.close()

    return snvs


def parse_strelka_snv_vcf(vcf_file, caller='strelka', filtered_only=True):
    snvs = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0     CHROM   1
        # 1     POS 10463
        # 2     ID  .
        # 3     REF A
        # 4     ALT C
        # 5     QUAL    .
        # 6     FILTER  QSS_ref
        # 7     INFO    NT=ref;QSS=2;QSS_NT=2;SGT=AC->AC;SOMATIC;TQSS=1;TQSS_NT=1
        # 8     FORMAT  DP:FDP:SDP:SUBDP:AU:CU:GU:TU
        # 9     NORMAL  47:5:1:0:41,87:1,2:0,1:0,1
        # 10    TUMOR   104:9:0:0: 88,159 : 7,11 : 0,1 : 0,1
        
        ##fileformat=VCFv4.1
        ##fileDate=20131006
        ##source=strelka
        ##startTime=Sun Oct  6 20:51:13 2013
        ##content=strelka somatic snv calls
        ##germlineSnvTheta=0.001
        ##priorSomaticSnvRate=1e-06
        ##INFO=<ID=QSS,Number=1,Type=Integer,Description="Quality score for any somatic snv, ie. for the ALT allele to be present at a significantly different frequency in the tumor and normal">
        ##INFO=<ID=TQSS,Number=1,Type=Integer,Description="Data tier used to compute QSS">
        ##INFO=<ID=NT,Number=1,Type=String,Description="Genotype of the normal in all data tiers, as used to classify somatic variants. One of {ref,het,hom,conflict}.">
        ##INFO=<ID=QSS_NT,Number=1,Type=Integer,Description="Quality score reflecting the joint probability of a somatic variant and NT">
        ##INFO=<ID=TQSS_NT,Number=1,Type=Integer,Description="Data tier used to compute QSS_NT">
        ##INFO=<ID=SGT,Number=1,Type=String,Description="Most likely somatic genotype excluding normal noise states">
        ##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic mutation">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth for tier1 (used+filtered)">
        ##FORMAT=<ID=FDP,Number=1,Type=Integer,Description="Number of basecalls filtered from original read depth for tier1">
        ##FORMAT=<ID=SDP,Number=1,Type=Integer,Description="Number of reads with deletions spanning this site at tier1">
        ##FORMAT=<ID=SUBDP,Number=1,Type=Integer,Description="Number of reads below tier1 mapping quality threshold aligned across this site">
        ##FORMAT=<ID=AU,Number=2,Type=Integer,Description="Number of 'A' alleles used in tiers 1,2">
        ##FORMAT=<ID=CU,Number=2,Type=Integer,Description="Number of 'C' alleles used in tiers 1,2">
        ##FORMAT=<ID=GU,Number=2,Type=Integer,Description="Number of 'G' alleles used in tiers 1,2">
        ##FORMAT=<ID=TU,Number=2,Type=Integer,Description="Number of 'T' alleles used in tiers 1,2">
        ##FILTER=<ID=DP,Description="Greater than 3.0x chromosomal mean depth in Normal sample">
        ##FILTER=<ID=BCNoise,Description="Fraction of basecalls filtered at this site in either sample is at or above 0.4">
        ##FILTER=<ID=SpanDel,Description="Fraction of reads crossing site with spanning deletions in either sample exceeeds 0.75">
        ##FILTER=<ID=QSS_ref,Description="Normal sample is not homozygous ref or ssnv Q-score < 15, ie calls with NT!=ref or QSS_NT < 15">
        ##cmdline=/data/NYGC/Software/strelka/strelka-v0.4.7/strelka/scripts/consolidateResults.pl --config=/scratch/NA12878_6L_spikein--NA12878_3L/strelka/config/run.config.ini

        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        if filtered_only:
            if parsed_line['general']['FILTER']!='PASS':
                continue
        else:
             caller = caller + '-unfiltered'

        ref = parsed_line['general']['REF']
        alt = parsed_line['general']['ALT']

        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  ref,
                  alt,
                  caller)

        snv.score = parsed_line['general']['QSS']
        snv.filter = parsed_line['general']['FILTER']

        tier = int(parsed_line['general']['TQSS'])

        normal_counts = dict()
        normal_counts['A'] = int(parsed_line['normal']['AU'].split(',')[tier-1])
        normal_counts['C'] = int(parsed_line['normal']['CU'].split(',')[tier-1])
        normal_counts['G'] = int(parsed_line['normal']['GU'].split(',')[tier-1])
        normal_counts['T'] = int(parsed_line['normal']['TU'].split(',')[tier-1])

        tumor_counts = dict()
        tumor_counts['A'] = int(parsed_line['tumor']['AU'].split(',')[tier-1])
        tumor_counts['C'] = int(parsed_line['tumor']['CU'].split(',')[tier-1])
        tumor_counts['G'] = int(parsed_line['tumor']['GU'].split(',')[tier-1])
        tumor_counts['T'] = int(parsed_line['tumor']['TU'].split(',')[tier-1])      

        snv.normal_var = normal_counts[alt]
        snv.normal_ref = normal_counts[ref]
        snv.tumor_var = tumor_counts[alt]
        snv.tumor_ref = tumor_counts[ref]

        snvs.append(snv)

    f.close()

    return snvs


def parse_varscan_snv_vcf(vcf_file, caller='varscan'):
    snvs = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0  CHROM  1
        # 1  POS    10177
        # 2  ID     .   <-- useless
        # 3  REF    A
        # 4  ALT    C
        # 5  QUAL   .   <-- useless
        # 6  FILTER PASS
        # 7  INFO   DP=22;SOMATIC;SS=2;SSC=6;GPV=1E0;SPV=2.2704E-1
        # 8  FORMAT GT:GQ:DP:RD:AD:FREQ:DP4
        # 9  NORMAL 0/0:.:9:7:0:0%:6,1,0,0
        # 10 TUMOR  0/1:.:13:9:3:25%:9,0,2,1

        ##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth of quality bases">
        ##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Indicates if record is a somatic mutation">
        ##INFO=<ID=SS,Number=1,Type=String,Description="Somatic status of variant (0=Reference,1=Germline,2=Somatic,3=LOH, or 5=Unknown)">
        ##INFO=<ID=SSC,Number=1,Type=String,Description="Somatic score in Phred scale (0-255) derived from somatic p-value">
        ##INFO=<ID=GPV,Number=1,Type=Float,Description="Fisher's Exact Test P-value of tumor+normal versus no variant for Germline calls">
        ##INFO=<ID=SPV,Number=1,Type=Float,Description="Fisher's Exact Test P-value of tumor versus normal for Somatic/LOH calls">
        ##FILTER=<ID=str10,Description="Less than 10% or more than 90% of variant supporting reads on one strand">
        ##FILTER=<ID=indelError,Description="Likely artifact due to indel reads at this position">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
        ##FORMAT=<ID=RD,Number=1,Type=Integer,Description="Depth of reference-supporting bases (reads1)">
        ##FORMAT=<ID=AD,Number=1,Type=Integer,Description="Depth of variant-supporting bases (reads2)">
        ##FORMAT=<ID=FREQ,Number=1,Type=String,Description="Variant allele frequency">
        ##FORMAT=<ID=DP4,Number=1,Type=String,Description="Strand read counts: ref/fwd, ref/rev, var/fwd, var/rev">

        if 'SOMATIC' not in parsed_line['general']:
            continue

        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'],
                  caller)

        snv.score = parsed_line['general']['SSC']

        normal_reads = parsed_line['normal']['DP4'].split(',')
        snv.normal_ref = int(normal_reads[0]) + int(normal_reads[1])
        snv.normal_var = int(normal_reads[2]) + int(normal_reads[3])
        tumor_reads = parsed_line['tumor']['DP4'].split(',')
        snv.tumor_ref = int(tumor_reads[0]) + int(tumor_reads[1])
        snv.tumor_var = int(tumor_reads[2]) + int(tumor_reads[3])

        snvs.append(snv)
    f.close() 

    return snvs


def parse_virmid_snv_vcf(vcf_file, caller='virmid', filtered_only=True):
    snvs = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0   CHROM   1
        # 1   POS 10147
        # 2   ID  .
        # 3   REF C
        # 4   ALT A
        # 5   QUAL    56
        # 6   FILTER  NM;AC
        # 7   INFO    NDP=178;NAC=19;DDP=333;DAC=33;nm=3.1;clip=0.3;naf=0.11;daf=0.1;gt=hs1
        
        ##fileformat=VCFv4.1
        ##filedate=2013/9/6
        ##source=Virmid
        ##reference=/gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37.fasta
        ##INFO=<ID:NDP,Number=1,Type=Integer,Description="Read depth in control sample">
        ##INFO=<ID:NAC,Number=1,Type=Integer,Description="Allele count in control sample">
        ##INFO=<ID:DDP,Number=1,Type=Integer,Description="Read depth in disease sample">
        ##INFO=<ID:DAC,Number=1,Type=Integer,Description="Allele count in disease sample">
        ##INFO=<ID:mq,Number=1,Type=Float,Description="Mean mapping quality of reference reads">
        ##INFO=<ID:mqmis,Number=1,Type=Float,Description="Mean mapping quality of mismatch containing reads">
        ##INFO=<ID:mq30,Number=1,Type=Float,Description="Ratio of reads whose mapping quality is less than 30">
        ##INFO=<ID:off,Number=1,Type=Integer,Description="Expected position of alternative allele in the read (read length/4)">
        ##INFO=<ID:offmis,Number=1,Type=Float,Description="Mean end-position of alternative allele in the read">
        ##INFO=<ID:prx,Number=1,Type=Float,Description="Ratio of reads that are closely located nearby indels">
        ##INFO=<ID:prxmis,Number=1,Type=Float,Description="Ratio of alternative alleles that are closely located nearby indels">
        ##INFO=<ID:majorAF,Number=1,Type=Float,Description="Major allele frequency">
        ##INFO=<ID:bqmis,Number=1,Type=Float,Description="Mean base call quality of alternative alleles">
        ##INFO=<ID:nm,Number=1,Type=Float,Description="Mean number of mismatches per read">
        ##INFO=<ID:clip,Number=1,Type=Float,Description="Ratio of soft (hard) clipped read">
        ##INFO=<ID:gt,Number=A,Type=String, Description="Genotype (h/H for hetero/Homozygous) and its probability">
        ##FILTER=<ID=MQ,Descrption="Mean mapping quality of altered allele is significantly bad">
        ##FILTER=<ID=OFF,Descrption="Altered alleles are located near both ends of reads">
        ##FILTER=<ID=PRX,Descrption="Indels found nearby location">
        ##FILTER=<ID=TRI,Descrption="Second allels found in too much of the reads">
        ##FILTER=<ID=BQ,Descrption="Mean base quality of altered allele is too low">
        ##FILTER=<ID=NM,Descrption="Number of mismaches per read is too high">
        ##FILTER=<ID=AC,Descrption="Allele count and/or allele frequency is insignificant">

        if parsed_line['general']['ALT'] not in ['A','C','G','T']:    # Biallelic markers only
            continue

        if filtered_only:
            if parsed_line['general']['FILTER']!='PASS':
                continue
        else:
             caller = caller + '-unfiltered'           

        # BUG IN VIRMID 1.0.2
        if int(parsed_line['general']['NAC']) > int(parsed_line['general']['NDP']):
            continue
        if int(parsed_line['general']['DAC']) > int(parsed_line['general']['DDP']):
            continue

        snv = SNV(parsed_line['general']['CHROM'],
                  int(parsed_line['general']['POS']),
                  parsed_line['general']['ID'],
                  parsed_line['general']['REF'],
                  parsed_line['general']['ALT'],
                  caller)

        snv.score = parsed_line['general']['QUAL']
        snv.filter = parsed_line['general']['FILTER']

        snv.normal_ref = int(parsed_line['general']['NDP']) - int(parsed_line['general']['NAC'])
        snv.normal_var = int(parsed_line['general']['NAC'])
        snv.tumor_ref = int(parsed_line['general']['DDP']) - int(parsed_line['general']['DAC'])
        snv.tumor_var = int(parsed_line['general']['DAC'])
        snvs.append(snv)

    f.close()

    return snvs



################################################################################
#
# Indel callers
#
################################################################################

def parse_scalpel_indel_vcf(vcf_file, caller='scalpel'):
    indels = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line) 

        if 'SOMATIC' not in parsed_line['general']:
            continue

        indel = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'], 
                      caller)
        try:
            indel.score = parsed_line['general']['QUAL']
        except:
            indel.score = 1
        
        try:
            tumor_reads = parsed_line['tumor']['AD'].split(',')
        except:
            tumor_reads = parsed_line['tumor']['scalpel_AD'].split(',')
        indel.tumor_ref = int(tumor_reads[0])
        indel.tumor_var = int(tumor_reads[1])
        try:
            normal_reads = parsed_line['normal']['AD'].split(',')
        except:
            normal_reads = parsed_line['normal']['scalpel_AD'].split(',')
        indel.normal_ref = int(normal_reads[0])
        indel.normal_var = int(normal_reads[1])

        indels.append(indel)

    f.close() 

    return indels

def parse_pindel_indel_vcf(vcf_file, caller='pindel'):
    indels = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:
            continue

        parsed_line = parse_vcf_line(line) 

        if 'SOMATIC' not in parsed_line['general']:
            continue

        indel = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'], 
                      caller)

        try:
            indel.score = parsed_line['general']['QUAL']
        except:
            indel.score = 1
        
        try:
            tumor_reads = parsed_line['tumor']['AD'].split(',')
        except:
            tumor_reads = parsed_line['tumor']['pindel_AD'].split(',')
        indel.tumor_ref = int(tumor_reads[0])
        indel.tumor_var = int(tumor_reads[1])
        try:
            normal_reads = parsed_line['normal']['AD'].split(',')
        except:
            normal_reads = parsed_line['normal']['pindel_AD'].split(',')
        indel.normal_ref = int(normal_reads[0])
        indel.normal_var = int(normal_reads[1])

        indels.append(indel)

    f.close() 

    return indels


def parse_sominddet_indel_vcf(vcf_file, caller='sominddet'):
    indels = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line) 

        if 'SOMATIC' not in parsed_line['general']:
            continue

        indel = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'], 
                      caller)

        try:
            indel.score = parsed_line['general']['QUAL']
        except:
            indel.score = 1
        
        tumor_reads = parsed_line['tumor']['AD'].split(',')
        indel.tumor_ref = int(tumor_reads[0])
        indel.tumor_var = int(tumor_reads[1])
        normal_reads = parsed_line['normal']['AD'].split(',')
        indel.normal_ref = int(normal_reads[0])
        indel.normal_var = int(normal_reads[1])

        indels.append(indel)

    f.close() 

    return indels


def parse_strelka_indel_vcf(vcf_file, caller='strelka', filtered_only=True):
    indels = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0     CHROM   1
        # 1     POS     83839
        # 2     ID      .
        # 3     REF     GAAAGAA
        # 4     ALT     G
        # 5     QUAL    .
        # 6     FILTER  QSI_ref
        # 7     INFO    IC=0;IHP=6;NT=ref;QSI=1;QSI_NT=1;RC=1;RU=AAAGAA;SGT=het->het;SOMATIC;TQSI=1;TQSI_NT=1
        # 8     FORMAT  DP:DP2:TAR:TIR:TOR:DP50:FDP50:SUBDP50
        # 9     NORMAL  5:5:5,8:0,0:0,0:4.26:0.27:0.00 
        # 10    TUMOR   15:15:10,13:4,5:4,3:12.35:1.37:0.00
        
        ##fileformat=VCFv4.1
        ##fileDate=20130919
        ##source=strelka
        ##startTime=Thu Sep 19 17:26:51 2013
        ##content=strelka somatic indel calls
        ##germlineIndelTheta=0.0001
        ##priorSomaticIndelRate=1e-06
        ##INFO=<ID=QSI,Number=1,Type=Integer,Description="Quality score for any somatic variant, ie. for the ALT haplotype to be present at a significantly different frequency in the tumor and normal">
        ##INFO=<ID=TQSI,Number=1,Type=Integer,Description="Data tier used to compute QSI">
        ##INFO=<ID=NT,Number=1,Type=String,Description="Genotype of the normal in all data tiers, as used to classify somatic variants. One of {ref,het,hom,conflict}.">
        ##INFO=<ID=QSI_NT,Number=1,Type=Integer,Description="Quality score reflecting the joint probability of a somatic variant and NT">
        ##INFO=<ID=TQSI_NT,Number=1,Type=Integer,Description="Data tier used to compute QSI_NT">
        ##INFO=<ID=SGT,Number=1,Type=String,Description="Most likely somatic genotype excluding normal noise states">
        ##INFO=<ID=RU,Number=1,Type=String,Description="Smallest repeating sequence unit in inserted or deleted sequence">
        ##INFO=<ID=RC,Number=1,Type=Integer,Description="Number of times RU repeats in the reference allele">
        ##INFO=<ID=IC,Number=1,Type=Integer,Description="Number of times RU repeats in the indel allele">
        ##INFO=<ID=IHP,Number=1,Type=Integer,Description="Largest reference interupted homopolymer length intersecting with the indel">
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
        ##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic mutation">
        ##INFO=<ID=OVERLAP,Number=0,Type=Flag,Description="Somatic indel possibly overlaps a second indel.">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth for tier1">
        ##FORMAT=<ID=DP2,Number=1,Type=Integer,Description="Read depth for tier2">
        ##FORMAT=<ID=TAR,Number=2,Type=Integer,Description="Reads strongly supporting alternate allele for tiers 1,2">
        ##FORMAT=<ID=TIR,Number=2,Type=Integer,Description="Reads strongly supporting indel allele for tiers 1,2">
        ##FORMAT=<ID=TOR,Number=2,Type=Integer,Description="Other reads (weak support or insufficient indel breakpoint overlap) for tiers 1,2">
        ##FORMAT=<ID=DP50,Number=1,Type=Float,Description="Average tier1 read depth within 50 bases">
        ##FORMAT=<ID=FDP50,Number=1,Type=Float,Description="Average tier1 number of basecalls filtered from original read depth within 50 bases">
        ##FORMAT=<ID=SUBDP50,Number=1,Type=Float,Description="Average number of reads below tier1 mapping quality threshold aligned across sites within 50 bases">
        ##FILTER=<ID=DP,Description="Greater than 3.0x chromosomal mean depth in Normal sample">
        ##FILTER=<ID=Repeat,Description="Sequence repeat of more than 8x in the reference sequence">
        ##FILTER=<ID=iHpol,Description="Indel overlaps an interupted homopolymer longer than 14x in the reference sequence">
        ##FILTER=<ID=BCNoise,Description="Average fraction of filtered basecalls within 50 bases of the indel exceeds 0.3">
        ##FILTER=<ID=QSI_ref,Description="Normal sample is not homozygous ref or sindel Q-score < 30, ie calls with NT!=ref or QSI_NT < 30">
        ##cmdline=/data/NYGC/Software/strelka/strelka-v0.4.7/strelka/scripts/consolidateResults.pl --config=/scratch/NA12878_6L--NA12878_3L/strelka/config/run.config.ini

        # NOTE: Strelka's filtering may be too stringent.

        if filtered_only:
            if parsed_line['general']['FILTER']!='PASS':
                continue
        else:
             caller = caller + '-unfiltered'


        indel = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'],
                      caller)

        indel.score = parsed_line['general']['QSI']

        tier = int(parsed_line['general']['TQSI'])

        if 1==tier:
            normal_depth = int(parsed_line['normal']['DP'])
            tumor_depth = int(parsed_line['tumor']['DP'])
        else:
            normal_depth = int(parsed_line['normal']['DP2'])
            tumor_depth = int(parsed_line['tumor']['DP2'])

        indel.normal_var = int(parsed_line['normal']['TIR'].split(',')[tier-1]) 
        indel.normal_ref = normal_depth - indel.normal_var
        indel.tumor_var = int(parsed_line['tumor']['TIR'].split(',')[tier-1]) 
        indel.tumor_ref = tumor_depth - indel.tumor_var

        indels.append(indel)

    f.close()

    return indels


def parse_varscan_indel_vcf(vcf_file, caller='varscan'):
    indels = list()

    f = open(vcf_file)
    for line in f:
        if line[0]=='#':
            continue

        toks = line.strip().split('\t')
        if toks[0] not in chrom_order:    # Not an autosome, or X
            continue

        parsed_line = parse_vcf_line(line)
        # 0     CHROM   1
        # 1     POS     10352
        # 2     ID      .
        # 3     REF     T
        # 4     ALT     TA
        # 5     QUAL    .
        # 6     FILTER  PASS
        # 7     INFO    DP=317;SS=1;SSC=1;GPV=3.0679E-28;SPV=7.0856E-1
        # 8     FORMAT  GT:GQ:DP:RD:AD:FREQ:DP4
        # 9     NORMAL  0/1:.:93:35:24:40.68%:13,22,4,20
        # 10    TUMOR   0/1:.:224:89:54:37.76%:20,69,10,44

        ##fileformat=VCFv4.1
        ##source=VarScan2
        ##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth of quality bases">
        ##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Indicates if record is a somatic mutation">
        ##INFO=<ID=SS,Number=1,Type=String,Description="Somatic status of variant (0=Reference,1=Germline,2=Somatic,3=LOH, or 5=Unknown)">
        ##INFO=<ID=SSC,Number=1,Type=String,Description="Somatic score in Phred scale (0-255) derived from somatic p-value">
        ##INFO=<ID=GPV,Number=1,Type=Float,Description="Fisher's Exact Test P-value of tumor+normal versus no variant for Germline calls">
        ##INFO=<ID=SPV,Number=1,Type=Float,Description="Fisher's Exact Test P-value of tumor versus normal for Somatic/LOH calls">
        ##FILTER=<ID=str10,Description="Less than 10% or more than 90% of variant supporting reads on one strand">
        ##FILTER=<ID=indelError,Description="Likely artifact due to indel reads at this position">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">
        ##FORMAT=<ID=RD,Number=1,Type=Integer,Description="Depth of reference-supporting bases (reads1)">
        ##FORMAT=<ID=AD,Number=1,Type=Integer,Description="Depth of variant-supporting bases (reads2)">
        ##FORMAT=<ID=FREQ,Number=1,Type=String,Description="Variant allele frequency">
        ##FORMAT=<ID=DP4,Number=1,Type=String,Description="Strand read counts: ref/fwd, ref/rev, var/fwd, var/rev">

        if 'SOMATIC' not in parsed_line['general']:
            continue

        indel = Indel(parsed_line['general']['CHROM'],
                      int(parsed_line['general']['POS']),
                      parsed_line['general']['ID'],
                      parsed_line['general']['REF'],
                      parsed_line['general']['ALT'],
                      caller)

        indel.score = parsed_line['general']['SSC']

        normal_reads = parsed_line['normal']['DP4'].split(',')
        indel.normal_ref = int(normal_reads[0]) + int(normal_reads[1])
        indel.normal_var = int(normal_reads[2]) + int(normal_reads[3])
        tumor_reads = parsed_line['tumor']['DP4'].split(',')
        indel.tumor_ref = int(tumor_reads[0]) + int(tumor_reads[1])
        indel.tumor_var = int(tumor_reads[2]) + int(tumor_reads[3])

        indels.append(indel)
    f.close() 

    return indels


################################################################################

def write_snvs_text(snvs, filename):
    """
    Given a list of SNV objects, writes a tab-separated file with the following fields:

        0   CHROM
        1   POS
        2   ID
        3   REF
        4   ALT
        5   SCORE
        6   T_DEPTH
        7   T_REF
        8   T_ALT
        9   T_VAF
        10  N_DEPTH
        11  N_REF
        12  N_ALT
        13  N_VAF
    """

    f = open(filename, 'w')

    f.write('#CHROM\tPOS\tID\tREF\tALT\tSCORE\tT_DEPTH\tT_REF\tT_ALT\tT_VAF\tN_DEPTH\tN_REF\tN_ALT\tN_VAF\n')

    for i in range(len(snvs)):
        normal_depth = snvs[i].normal_var + snvs[i].normal_ref
        if normal_depth > 0: 
            normal_vaf = int(round(snvs[i].normal_var * 100.0 / normal_depth))
        else:
            normal_vaf = 0

        tumor_depth = snvs[i].tumor_var + snvs[i].tumor_ref
        if tumor_depth > 0:
            tumor_vaf = int(round(snvs[i].tumor_var * 100.0 / tumor_depth))
        else:
            tumor_vaf = 0

        f.write('{0}\t{1}\t{2}\t{3}\t{4}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}\t{13}\n'.format(snvs[i].chrom,
            snvs[i].position,
            snvs[1].rsid,
            snvs[i].ref,
            snvs[i].var,
            snvs[i].score,
            tumor_depth, snvs[i].tumor_ref, snvs[i].tumor_var, tumor_vaf,
            normal_depth, snvs[i].normal_ref, snvs[i].normal_var, normal_vaf)) 

    f.close()


def write_indels_text(indels, filename):
    """
    Given a list of Indel objects, writes a tab-separated file with the following fields:

        0   CHROM
        1   POS
        2   ID
        3   REF
        4   ALT
        5   LENGTH
        6   SCORE
        7   T_DEPTH
        8   T_REF
        9   T_ALT
        10  T_VAF
        11  N_DEPTH
        12  N_REF
        13  N_ALT
        14  N_VAF
    """

    f = open(filename, 'w')

    f.write('#CHROM\tPOS\tID\tREF\tALT\tLENGTH\tSCORE\tT_DEPTH\tT_REF\tT_ALT\tT_VAF\tN_DEPTH\tN_REF\tN_ALT\tN_VAF\n')

    for i in range(len(indels)):
        normal_depth = indels[i].normal_var + indels[i].normal_ref
        if normal_depth > 0: 
            normal_vaf = int(round(indels[i].normal_var * 100.0 / normal_depth))
        else:
            normal_vaf = 0

        tumor_depth = indels[i].tumor_var + indels[i].tumor_ref
        if tumor_depth > 0:
            tumor_vaf = int(round(indels[i].tumor_var * 100.0 / tumor_depth))
        else:
            tumor_vaf = 0

        f.write('{0}\t{1}\t{2}\t{3}\t{4}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}\t{13}\t{14}\n'.format(indels[i].chrom,
            indels[i].position,
            indels[1].rsid,
            indels[i].ref,
            indels[i].var,
            indels[i].length(),
            indels[i].score,
            tumor_depth, indels[i].tumor_ref, indels[i].tumor_var, tumor_vaf,
            normal_depth, indels[i].normal_ref, indels[i].normal_var, normal_vaf)) 

    f.close()


def read_snv_indel_union_txt(filename):
    """
    Reads the caller-filtered, annotated union of SNV and indel calls tab-separated file.
    """
    affected_genes = list()

    f = open(filename)
    for line in f:
        toks = line.strip().split('\t')
        #  0  CHROM
        #  1  POS
        #  2  ID
        #  3  REF
        #  4  ALT
        #  5  CALLED_BY
        #  6  SNPEFF_GENE_NAME
        #  7  COSMIC_GENE
        #  8  COSMIC_AA_CHANGE
        #  9  COSMIC_CDS
        #  10 COSMIC_CNT
        #  11 1000G_AF
        #  12 SNPEFF_IMPACT
        #  13 SNPEFF_EFFECT
        #  14 SNPEFF_FUNCTIONAL_CLASS
        #  15 SNPEFF_AA_CHANGE
        #  16 SNPEFF_CODON_CHANGE
        #  17 SNPEFF_EXON_ID
        #  18 SNPEFF_GENE_BIOTYPE
        #  19 SNPEFF_TRANSCRIPT_ID
        #  20 ONCO_SIGNATURE
        #  21 GO_MOLFUNC
        #  22 GO_BIOLPROCESS
        #  23 GO_CELLCOMP
        #  24 KEGG
        #  25 MIR_TARGET
        #  26 TF_TARGET
        #  27 t_alt_count
        #  28 t_ref_count
        #  29 n_alt_count
        #  30 n_ref_count

        if toks[0]=='CHROM':
            continue 

        if toks[12] not in ['HIGH', 'MODERATE']:
            continue

        if toks[6] not in affected_genes:
            affected_genes[toks[6]] = Gene(toks[6])

        if len(toks[3])>1 or len(toks[4])>1:
            is_indel = True
        else:
            is_indel = False

        vaf = 100.0 * int(toks[27]) / (int(toks[27])+int(toks[28]))

        if toks[8] != 'NA' and toks[8] != 'p.?':
            variant = re.sub('p\.', '', toks[8])
        elif 'NA' not in toks[15]:
            variant = convert_3_to_1( re.sub('p\.', '', toks[15].split('/')[0]) )
        else:
            variant = toks[13].title()

        if not is_indel:
            affected_genes[toks[6]].snv.append(variant)
            affected_genes[toks[6]].snv_vaf.append(vaf)
        else:
            affected_genes[toks[6]].indel.append(variant)
            affected_genes[toks[6]].indel_vaf.append(vaf)
 
    f.close()

    return affected_genes


################################################################################

def read_snpeff_vcf(filename, blacklist=[], include=['HIGH', 'MODERATE']):
    """
    Reads a variant VCF file annotated with snpEff.
    """
    affected = dict()

    f = open(filename)
    for line in f:
        if '#' == line[0]:
            continue

        toks = line.strip().split('\t')

        if is_indel(toks[3], toks[4]):
            pass

        eff = list()
	temp_dict = dict()
#	print line
        for t in toks[7].split(';'):
            u = t.split('=')
            if u[0].startswith("SNPEFF"):
	        temp_dict[u[0]] = u[1]
#                eff = u[1].split(',')
	if "SNPEFF_IMPACT" not in temp_dict:
	    continue
	if "SNPEFF_AMINO_ACID_CHANGE" not in temp_dict:
	    temp_dict["SNPEFF_AMINO_ACID_CHANGE"] = ""
	if temp_dict["SNPEFF_IMPACT"] in include and temp_dict["SNPEFF_GENE_NAME"] not in blacklist:
	    if temp_dict["SNPEFF_GENE_NAME"] not in affected:
		affected[temp_dict["SNPEFF_GENE_NAME"]] = list()
	    affected[temp_dict["SNPEFF_GENE_NAME"]].append(
		[ 'indel' if is_indel(toks[3], toks[4]) else 'SNV',
		temp_dict["SNPEFF_IMPACT"],
		temp_dict["SNPEFF_EFFECT"],
		convert_3_to_1( re.sub('p\.', '', temp_dict["SNPEFF_AMINO_ACID_CHANGE"].split('/')[0]) ) ]
		)
#        for t in eff:
#            eff_item = re.sub('\(', '|', t).split('|')
            # 0  NON_SYNONYMOUS_CODING
            # 1  MODERATE
            # 2  MISSENSE
            # 3  gTc/gAc
            # 4  p.Val1081Asp/c.3242A>T
            # 5  FN1
            # 6  protein_coding
            # 7  CODING
            # 8  ENST00000357867
            # 9  20)
#            if eff_item[1] in include  and  eff_item[5] not in blacklist:
#                if eff_item[5] not in affected:
#                    affected[eff_item[5]] = list()

#                affected[eff_item[5]].append(
#                    [ 'indel' if is_indel(toks[3], toks[4]) else 'SNV',
#                    eff_item[1],
#                    eff_item[0],
#                    convert_3_to_1( re.sub('p\.', '', eff_item[4].split('/')[0]) ) ]
#                    )
    f.close()

    return affected

