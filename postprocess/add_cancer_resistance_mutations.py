
#!/usr/bin/env python
#	USAGE: python download_cosmic.py
#   DESCRIPTION: Downloads files from COSMIC databases.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################

# export PATH=/gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/bin:$PATH
#. /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/etc/profile.d/conda.sh
#conda activate kancero
# qsub -l h_rss=60G -P compbio -M jshelton@nygenome.org -m abe /gpfs/commons/home/jshelton/stable/kancero/util/download_cosmic.py

import sys
import os
import logging as log
import pysam
import pandas as pd
import itertools
##########################################################################
##############                  Custom functions              ############
##########################################################################


def modify_header(bcf_in):
    '''
        Add new INFO field
    '''
    bcf_in.header.info.add(id='CosmicResistanceMutation', number='.',
                           type='String',
                           description='Consequence annotations from \
                           Cancer Gene Census. Format: \
                           ID Mutation|Drug Name|Tier'
                           )
    return bcf_in

def parse_HGVSp(HGVSp, AAMutations):
    '''
        Get protein mutation from the HGVS protein sequence name
        to compare to AA Mutation from Cosmic resistance mutation database
    '''
    if HGVSp == '':
        return False
    observed_AAMutation = HGVSp.split(':')[1]
    for AAMutation in AAMutations:
        if AAMutation == observed_AAMutation:
            return AAMutation
    return False


def parse_HGVSc(HGVSc, CDSMutations):
    '''
        Get coding mutation from the HGVS coding sequence name to
        compare to CDS Mutation from Cosmic resistance mutation database
    '''
    if HGVSc == '':
        return False
    if HGVSc == 'c.?':
        return False
    observed_CDSMutation = HGVSc.split(':')[1]
    for CDSMutation in CDSMutations:
        if CDSMutation == observed_CDSMutation:
            return True
    return False


def get_csq_columns(bcf_in):
    '''
        get column names from the bar
        separated CSQ VEP annotation 
        results. CSQ are Consequence 
        annotations from Ensembl VEP.
    '''
    csq_columns = bcf_in.header.info['CSQ'].description.split()[-1].split('|') # grab the definitions
    return csq_columns


def get_csqs(record, csq_columns):
    '''
        Get new INFO field results.
    '''
    try:
        csq_values = record.info['CSQ'][0].split('|')
    except UnicodeDecodeError: # for names with accents and other unexpected characters (rare)
        line = str(record)
        csq_line = line.split('\t')[7].split('CSQ=')[1]
        csq_line = csq_line.split(';CIVIC=')[0]
        csq_values = csq_line.split('|')
    alt_count = len(record.alts)
    csq_columns
    csq_dicts = {}
    for i in range(alt_count):
        csq_dict = dict(itertools.izip(csq_columns, csq_values))
        csq_dicts[i] = csq_dict
    return csq_dicts


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
    '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def read_cosmic(cosmic_resistance_file):
    '''
        Read in annotated VCF file.
        '''
    cosmic_resistance = pd.read_csv(cosmic_resistance_file, sep='\t')
    return cosmic_resistance


def get_record(match_Mutation, key, region_cosmic_resistance, match_key):
    '''
        Get value for field from Cancer Gene Census records
        '''
    try:
        value = region_cosmic_resistance[(region_cosmic_resistance[match_key] == match_Mutation)][key].values[0]
    except (KeyError, IndexError):
        value = ''
    return value


def match_cosmic(cosmic_resistance, record, genome, csq_columns):
    '''
        Check if HGVSp or HGVSc is at the same position
        in the Cosmic Restance database return values
        for each ALT in list.
    '''
    #  =======================
    #  Set column name
    #  =======================
    if genome == 'Human_GRCh38_full_analysis_set_plus_decoy_hla':
        genome_column = 'Genome Coordinates (GRCh38)'
    if genome in  ['Human_GRCh37_decoy', 'Human_GRCh37']:
        genome_column = 'Genome Coordinates (GRCh37)'
    #  =======================
    #  Get VEP annotation
    #  =======================
    csq_dicts = get_csqs(record, csq_columns)
    cosmic_resistance_annotation = {}
    for i, alt in enumerate(record.alts):
        match_AAMutation = False
        match_CDSMutation = False
        cosmic_resistance_annotation[i] = {}
        for key in ['ID Mutation', 'Drug Name', 'Tier']:
            cosmic_resistance_annotation[i][key] = ''
        #  =======================
        #  Check for AA mutation
        #  =======================
        gene = csq_dicts[i]['NEAREST']
        sys.stdout.write(gene + ', ')
        if gene in list(cosmic_resistance['Gene Name']):
            region_cosmic_resistance = cosmic_resistance[(cosmic_resistance['Gene Name'] == gene)]
            # AA Mutation
            AAMutations = list(region_cosmic_resistance['AA Mutation'])
            match_AAMutation = parse_HGVSp(csq_dicts[i]['HGVSp'], AAMutations)
        #  =======================
        #  Check for CDS mutation
        #  =======================
        if not match_AAMutation:
            record_coord = record.contig + ':' + str(record.pos) + '..' + str(record.pos + len(alt))
            if not record_coord in list(cosmic_resistance[genome_column]):
                record_coord = record.contig.replace('chr', '') + ':' + str(record.pos) + '..' + str(record.pos + len(alt))
            if record_coord in list(cosmic_resistance[genome_column]):
                # CDS Mutation
                CDSMutations = list(region_cosmic_resistance['CDS Mutation'])
                match_CDSMutation = parse_HGVSc(csq_dicts[i]['HGVSc'], CDSMutations)
        #  =======================
        #  Update annotation
        #  =======================
        # Match AA Mutation
        if match_AAMutation:
            match_key = 'AA Mutation'
            for key in ['ID Mutation', 'Drug Name', 'Tier']:
                cosmic_resistance_annotation[i][key] = get_record(match_AAMutation,
                                                                  key,
                                                                  region_cosmic_resistance,
                                                                  match_key)
        # Match CDS Mutation
        elif match_CDSMutation:
            match_key = 'CDS Mutation'
            for key in ['ID Mutation', 'Drug Name', 'Tier']:
                cosmic_resistance_annotation[i][key] = get_record(match_CDSMutation,
                                                                  key,
                                                                  region_cosmic_resistance,
                                                                  match_key)
    #  =======================
    #  Compose annotation text
    #  =======================
    cosmic_resistance_annotation_lines = []
    for i in cosmic_resistance_annotation:
        to_join = [str(cosmic_resistance_annotation[i][annotation]) for annotation in ['ID Mutation', 'Drug Name', 'Tier']]
        cosmic_resistance_annotation_lines.append('|'.join(to_join))
    cosmic_resistance_annotation_line = ','.join(cosmic_resistance_annotation_lines)
    return cosmic_resistance_annotation_line


def write_file(bcf_in, out, genome, csq_columns, cosmic_resistance):
    '''
        Write out the header
    '''
    bcf_out = pysam.VariantFile(out, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        cosmic_resistance_annotation = match_cosmic(cosmic_resistance, record, genome, csq_columns)
        record.info['CosmicResistanceMutation'] = cosmic_resistance_annotation
        exit_status = bcf_out.write(record)
        if exit_status != 0:
            print(exit_status)


def main():
    cosmic_resistance_file = sys.argv[1]
    genome = sys.argv[2]
    vcf_file = sys.argv[3]
    out = sys.argv[4]
    assert os.path.isfile(vcf_file), 'Failed to find caller VCF call file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out)), 'Failed to find directory for ' + out
    cosmic_resistance = read_cosmic(cosmic_resistance_file)
    bcf_in = read_vcf(vcf_file)
    bcf_in = modify_header(bcf_in)
    csq_columns = get_csq_columns(bcf_in)
    write_file(bcf_in, out, genome, csq_columns, cosmic_resistance)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
