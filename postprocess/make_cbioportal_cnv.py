
#!/usr/bin/env python
    #	USAGE: python make_cbioportal_cnv.py annotated_bed out
#   DESCRIPTION: Get HUGO symbol info from HUGO Gene Nomenclature Committee (HGNC).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2019) by the New York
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

import sys
import os
import logging as log
import json
import requests
import pandas as pd
##########################################################################
##############                  Custom functions              ############
##########################################################################


def make_hgnc_dict(hgnc_file):
    ''' 
        Read in tab delimited HGNC file and output a searchable dictionary
        Only make keys for current Hugo symbol and past hugo symbols
    '''
    hgnc_dict = dict()
    with open(hgnc_file, 'r') as f:
        for line in f:
            sp = line.rstrip().split('\t')
            hgnc_dict[(0, sp[0])] = sp
            try:
                old_symbols = sp[1].replace(' ','').split(',')
                for old_symbol in old_symbols:
                    hgnc_dict[(1,old_symbol)] = sp
            except IndexError:
                pass
        return hgnc_dict
            
def query_hgnc(symbol, key='symbol'):
    '''
        Get HUGO symbol info from HUGO Gene Nomenclature Committee (HGNC).
        Query HGNC REST web-service API to verify HUGO gene name and
        entrez_id.
    '''
    url = 'http://rest.genenames.org/fetch/' + key + '/' + symbol
    headers = {
        'Accept': 'application/json',
    }
    response = requests.get(url, headers=headers)
    results = response.json()
    # internal server error
    if response.status_code in [500, 503]:
        log.error(url)
        log.error('Failed to get response with server side error status code ' + str(response.status_code) + ' for ' + symbol)
        sys.exit(1)
    # bad request or not found
    if response.status_code in [400, 404, 415]:
        log.error('Bad request error status code ' + str(response.status_code) + ' for ' + url)
        sys.exit(1)
    assert response.ok, 'Failed to get response from HGNC ' + str(response.status_code) + ' for ' + symbol
    if len(results['response']['docs']) == 0:
        return False
    return results


def get_entrez(results):
    '''
        Get entrez_id from HUGO name.
    '''
    try:
        entrez_id = results['response']['docs'][0]['entrez_id']
#    date = results['response']['docs'][0]['date_modified']
#    version = results['response']['docs'][0]['_version_']
    except KeyError:
        return False
    return entrez_id


def get_symbol(results):
    '''
        Get symbol from HUGO name.
    '''
    symbol = results['response']['docs'][0]['symbol']
    return symbol


def prep_annotated_cnv(cnv_file):
    '''
        Prep CNV data for cBioPortal ingestion.
    '''
    with open(cnv_file) as cnv:
        for line in cnv:
            if line.startswith('#'):
                header = line.rstrip().replace('#', '')
    names = header.split('\t')
    cnv_data = pd.read_csv(cnv_file, sep='\t', comment='#', names=names)
    return cnv_data


def get_genes(row):
    '''
        Grab all genes from annotation.
    '''
    genes = []
    annotations =  {result.split('=')[0]: result.split('=')[-1] for result in row['info'].split(';')}
    if 'Cancer_census' in annotations:
        genes += annotations['Cancer_census'].split(',')
    if 'Contained' in annotations:
        genes += annotations['Contained'].split(',')
    return list(set(genes))


def run_search(symbol, hgnc_dict):
    '''
        Check all lines for values.
    '''
    try:
        results = hgnc_dict[(0, symbol)]
    except KeyError:
        try:
            results = hgnc_dict[(1, symbol)]
        except KeyError:
            log.warning('No record found for symbol ' + symbol)
            return False, False
    if len(results) < 3:
        log.warning('Record for symbol ' + symbol + ' is incomplete. Skipping.')
        return False, False
    else:
        entrez_id = results[2]
        symbol = results[0]
        return entrez_id, symbol


def convert_to_gistic(cnv_data, sample_name, hgnc_dict):
    '''
        Create data in gistic-like form.
    '''
    cnv_data['genes']  = cnv_data.apply(lambda row: get_genes(row), axis=1)
    hugo = []
    entrez = []
    log2s = []
    discrete = []
    for row in cnv_data.iterrows():
        for gene in row[1].genes:
            entrez_id, symbol = run_search(gene.split('|')[0], hgnc_dict)
            if symbol or entrez_id:
                if symbol:
                    hugo.append(symbol)
                else:
                    hugo.append('')
                if entrez_id:
                    entrez.append(entrez_id)
                else:
                    entrez.append('')
                log2s.append(row[1].log2)
                if row[1].log2 < -1:
                    discrete.append(-2)
                elif row[1].log2 >= -1 and row[1].log2 < -0.2375:
                    discrete.append(-1)
                elif row[1].log2 >= -0.2375 and row[1].log2 < 0.2:
                    discrete.append(0)
                elif row[1].log2 >= 0.2 and row[1].log2 < 0.584: 
                    discrete.append(1)
                else:
                    discrete.append(2)
                
    dataLog2 = pd.DataFrame({'Hugo_Symbol' : hugo,
                         'Entrez_Gene_Id' : entrez,
                         sample_name : log2s},
                         columns = ['Hugo_Symbol','Entrez_Gene_Id',sample_name])
    
    dataDiscrete = pd.DataFrame({'Hugo_Symbol' : hugo,
                         'Entrez_Gene_Id' : entrez,
                         sample_name : discrete},
                         columns = ['Hugo_Symbol','Entrez_Gene_Id',sample_name])
    return dataLog2, dataDiscrete


def write_results(data, file):
    '''
        Write out in gistic-like form.
    '''
    data.to_csv(file, index=False, sep='\t')


def main():
    cnv_file = sys.argv[1]
    out_prefix = sys.argv[2]
    hgnc_file = sys.argv[3]
    sample_name = sys.argv[4]
    assert os.path.isfile(cnv_file), 'Failed to find annotated BED file :' + cnv_file
    assert os.path.isfile(hgnc_file), 'Failed to find HGNC file :' + cnv_file
    assert os.path.isdir(os.path.dirname(out_prefix)), 'Failed to find directory for ' + out_prefix
    hgnc_dict = make_hgnc_dict(hgnc_file)
    cnv_data = prep_annotated_cnv(cnv_file)
    dataLog2, dataDiscrete = convert_to_gistic(cnv_data, sample_name, hgnc_dict)
    write_results(dataLog2, out_prefix + '.log2.txt')
    write_results(dataDiscrete, out_prefix + '.discrete.txt')


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
