#!/usr/bin/env python2.7
################################################################################
#    usage: reformat_preprocess_qc_beta.py [-h] --manifest MANIFEST_FILE --out
#                                          OUT_PREFIX --library
#                                          {WGS,Exome,Targeted,Panel}
#
#    Reformat stadard out from aligned WGS or Exome data.
#
#    optional arguments:
#      -h, --help            show this help message and exit
#      --manifest MANIFEST_FILE
#                            Manifest for sample results files.
#      --out OUT_PREFIX      Output directory (Required).
#      --library {WGS,Exome,Targeted,Panel}
#                            Specify whether the data is WGS, Exome, Targeted or
#                            Panel. Required.
#   DESCRIPTION: Parses /data/analysis/$PI/$PROJECT/metadata/samples.txt or
# /data/analysis/$PI/$PROJECT/metadata/tumor_normal_pairs.txt if the
# --sample-file samples.txt is not used. Script sums up the QC stats.
################################################################################
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center
# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 3.0.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
#########################
# Set globals /import
#########################
import os
import re
import sys
import argparse
import logging as log
import pandas as pd
import csv
from collections import Counter
log.basicConfig(format='%(levelname)s:  %(message)s', level=log.DEBUG)

class ArgumentParser(argparse.ArgumentParser):
    '''
        Add standardized prefix to errors.
        '''
    def error(self, message):
        self.print_help(sys.stderr)
        self.exit(2, '\n%s: ERROR: %s\n\n' % (self.prog, message))

#  ========================================================================
#  Custom modules
#  ========================================================================

def test_input(filename):
    '''
        Returns false if file does not exist and True otherwise.
    '''
    if not os.path.isfile(filename):
        log.warning('file {0} was not found.\n'.format(filename))
        return(False)
    return(True)


def read_data(file, sep='\t'):
    '''
        Read in file and output a list of lines.
        '''
    data = pd.read_csv(file, sep=sep)
    return(data)


def read_file(file):
    '''
        Read in file and output a list of lines.
    '''
    buffer = []
    with open(file) as content:
        for line in content:
            buffer.append(line)
    return(buffer)



#  ====================================
#  Non-WGS functions
#  ====================================

def reformat_hs_metrics(hs_metrics_out, sample, reformatted):
    '''
        Reformat HsMetrics file text.
    '''
    for line in hs_metrics_out:
        toks = line.rstrip().split('\t')
        if toks[0] == sample:
            values = line
        if toks[0] == 'BAIT_SET':
            hs_metrics_header = line
    if not reformatted:
        reformatted = [hs_metrics_header, values]
    else:
        reformatted.append(values)
    return(reformatted)

def get_hs_metrics_mean(data, samples, type='normalized_coverage'):
    '''
        Join mean coverage dictionary.
        Get 'mean_coverage' or 'normalized_coverage'
        chrom    start    end    length    %gc    CA-0105N-D-E    CA-0105T-D-E    CA-0103T-D-E    CA-0103N-D-E...
    '''
    sample_list = list(samples)
    hs_metrics_ptc_file = data[(data.sample_id == sample_list[0])]['hs_metrics_ptc_file'].values[0]
    output = pd.read_csv(hs_metrics_ptc_file, sep='\t')
    output = output.rename(columns={'%gc':'gc'})
    output = output[['chrom', 'start', 'end', 'length', 'gc']].copy()
    for sample_id in sample_list:
        hs_metrics_ptc_file = data[(data.sample_id == sample_id)]['hs_metrics_ptc_file'].values[0]
        if test_input(hs_metrics_file):
            temp = pd.read_csv(hs_metrics_ptc_file, sep='\t')
            temp = temp.rename(columns={'%gc':'gc'})
            output[sample_id] = temp[type]
    return output

def get_hs_metrics_mean_hist(data, samples):
    '''
        Join mean coverage histogram.
        Get 'mean_coverage' or 'normalized_coverage'
        chrom    start    end    length    %gc    CA-0105N-D-E    CA-0105T-D-E    CA-0103T-D-E    CA-0103N-D-E...
    '''
    results = {}
    maximum = 0
    for sample_id in samples:
        hs_metrics_ptc_file = data[(data.sample_id == sample_id)]['hs_metrics_ptc_file'].values[0]
        if test_input(hs_metrics_file):
            temp = pd.read_csv(hs_metrics_ptc_file, sep='\t')
            temp = temp.rename(columns={'%gc':'gc'})
            temp['mean_coverage_round'] = temp.apply(lambda row: int(round(float(row.mean_coverage))),  axis=1)
            bins = temp['mean_coverage_round'].max()
            if bins > maximum:
                maximum = bins
            hist_data = pd.DataFrame(Counter(temp['mean_coverage_round']).items())
            hist_data.columns = ['READ_DEPTH', sample_id]
            hist_data = hist_data.sort_values(['READ_DEPTH']).reset_index(drop=True)
            results[sample_id] = hist_data
    final = pd.DataFrame({'READ_DEPTH' : [i+1 for i in range(maximum)]})
    final = final.set_index('READ_DEPTH')
    for sample_id in samples:
        hs_metrics_ptc_file = data[(data.sample_id == sample_id)]['hs_metrics_ptc_file'].values[0]
        if test_input(hs_metrics_file):
            final = final.join(results[sample_id].set_index('READ_DEPTH'))
    return final.fillna(0)



def reformat_hs_metrics_ptc(samples, mean_coverage, targets):
    '''
        Reformat gathered mean coverage dictionary.
    '''
    header_start = ['chrom', 'start', 'end', 'length', '%gc']
    header_end = [sample for sample in samples if sample in mean_coverage[targets[0]]]
    header = '\t'.join(header_start + header_end) + '\n'
    reformatted = [header]
    for key in targets:
        values_end = [str(mean_coverage[key][sample]) for sample in samples if sample in mean_coverage[key]]
        reformatted.append('\t'.join([key] + values_end) + '\n')
    return(reformatted)


def reformat_hs_metrics_hist_ptc(samples, mean_coverage_histogram, targets):
    '''
        Reformat gathered mean coverage histogram dictionary.
    '''
    header_start = ['READ_DEPTH']
    depths = [depth for depth in mean_coverage_histogram]
    header_end = [sample for sample in samples if sample in mean_coverage_histogram[depths[0]]]
    header = '\t'.join(header_start + header_end) + '\n'
    reformatted = [header]
    for depth in sorted(mean_coverage_histogram.keys()):
        values_end = [str(mean_coverage_histogram[depth][sample]) for sample in samples if sample in mean_coverage_histogram[depth]]
        reformatted.append('\t'.join([str(depth)] + values_end) + '\n')
    return(reformatted)

def reformat_hs_metrics_norm_ptc(samples, normalized_coverage, targets):
    '''
        Reformat gathered mean coverage histogram dictionary.
        '''
    header_start = ['chrom', 'start', 'end', 'length', '%gc']
    header_end = [sample for sample in samples if sample in normalized_coverage[targets[0]]]
    header = '\t'.join(header_start + header_end) + '\n'
    reformatted = [header]
    for key in targets:
        values_end = [str(normalized_coverage[key][sample]) for sample in samples if sample in normalized_coverage[key]]
        reformatted.append('\t'.join([key] + values_end) + '\n')
    return(reformatted)


def get_hs_metrics_ptc(hs_metrics_ptc_out, sample, mean_coverages,
                       mean_coverage_histogram, normalized_coverages, targets):
    '''
        Make dictionaries of values for reformatting.
    '''
    hs_metrics_ptc_out = hs_metrics_ptc_out.rename(columns={'%gc':'gc'})
    print('starting...')
    hs_metrics_ptc_out['key_id'] = hs_metrics_ptc_out.apply(lambda row: '\t'.join(map(str, [row.chrom, row.start, row.end, row.length, row.gc])), axis=1)
    print('done...')
    for key in hs_metrics_ptc_out.key_id:
        if key not in mean_coverages:
            targets.append(key) # make an ORDERED set
            mean_coverages[key] = dict()
            normalized_coverages[key] = dict()
        print('get mean_coverage...')
        mean_coverage = hs_metrics_ptc_out[(hs_metrics_ptc_out.key_id == key)]['mean_coverage'].values[0]
        mean_coverages[key][sample] = mean_coverage
        print('get normalized_coverage...')
#        normalized_coverage = hs_metrics_ptc_out[(hs_metrics_ptc_out.key_id == key)]['normalized_coverage'].values[0]
#        normalized_coverages[key][sample] = normalized_coverage
        # populate histogram
        round_coverage = int(round(float(mean_coverage)))
        if round_coverage not in mean_coverage_histogram:
            mean_coverage_histogram[round_coverage] = dict()
        if sample not in mean_coverage_histogram[round_coverage]:
            mean_coverage_histogram[round_coverage][sample] = 0
        mean_coverage_histogram[round_coverage][sample] += 1
#    for line in hs_metrics_ptc_out:
#        try:
#            chrom, start, end, length, name, gc, mean_coverage, normalized_coverage = line.rstrip().split('\t')
#        except ValueError:
#            chrom, start, end, length, name, gc, mean_coverage, normalized_coverage, min_normalized_coverage, max_normalized_coverage, min_coverage, max_coverage, pct_0x = line.rstrip().split('\t')
#        if chrom != 'chrom':
#            key = '\t'.join([chrom, start, end, length, gc])
#            # get raw values
#            if key not in mean_coverages:
#                targets.append(key) # make an ORDERED set
#                mean_coverages[key] = dict()
#                normalized_coverages[key] = dict()
#            mean_coverages[key][sample] = mean_coverage
#            normalized_coverages[key][sample] = normalized_coverage
#            # populate histogram
#            round_coverage = int(round(float(mean_coverage)))
#            if round_coverage not in mean_coverage_histogram:
#                mean_coverage_histogram[round_coverage] = dict()
#            if sample not in mean_coverage_histogram[round_coverage]:
#                mean_coverage_histogram[round_coverage][sample] = 0
#            mean_coverage_histogram[round_coverage][sample] += 1
    return(mean_coverages, mean_coverage_histogram, normalized_coverages, targets)

def name_reformatted(data, samples,
                     library,
                     out_prefix):
    '''
        Get output files names. Record
        Them in a manifest.
    '''
    manifest = {}
    manifest['depth_of_coverage_exome_file_reformatted'] = os.path.join(out_prefix, 'depth_of_coverage_exome.txt')
    manifest['flagstat_file_reformatted'] = os.path.join(out_prefix, 'flagstat_metrics.txt')
    manifest['alignment_summary_file_reformatted'] = os.path.join(out_prefix,
                                                                        'alignment_summary_metrics_pairs.txt')
    manifest['insert_size_file_reformatted'] = os.path.join(out_prefix, 'insert_size_metrics.txt')
    manifest['qual_by_cycle_file_reformatted'] = os.path.join(out_prefix, 'quality_by_cycle_metrics.txt')
    manifest['quality_dist_file_reformatted'] = os.path.join(out_prefix,
                                                             'quality_distribution_metrics.txt')
    manifest['quality_dist_file_reformatted_before'] = os.path.join(out_prefix,
                                                                    'quality_distribution_metrics.dedup.txt')
    manifest['picard_max_coverage_file_reformatted'] = os.path.join(out_prefix,
                                                                    'picard_coverage_histogram.txt')
    manifest['picard_coverage_metrics_file_reformatted'] = os.path.join(out_prefix,
                                                                        'picard_coverage_metrics.txt')
    manifest['gc_bias_metrics_file_reformatted'] = os.path.join(out_prefix,
                                                                'gc_bias.txt')
    manifest['autocorrelation_file_reformatted'] = os.path.join(out_prefix,
                                                                'autocorrelation.txt')
    manifest['hs_metrics_file_reformatted'] = os.path.join(out_prefix, 'hs_metrics.txt')
    manifest['hs_metrics_ptc_file_reformatted'] = os.path.join(out_prefix,
                                                                'hs_metrics_mean_coverage_per_target.txt')
    manifest['hs_metrics_hist_file_reformatted'] = os.path.join(out_prefix,
                                                                'hs_metrics_mean_coverage_per_target_histogram.txt')
    manifest['hs_metrics_norm_file_reformatted'] = os.path.join(out_prefix,
                                                                'hs_metrics_normalized_coverage_per_target.txt')
    reformatted_manifest = pd.DataFrame(manifest, index=[0])
    reformatted_manifest_file = os.path.join(out_prefix, 'reformatted_manifest.csv')
    reformatted_manifest.to_csv(reformatted_manifest_file,
                                index=False,
                                quoting=csv.QUOTE_NONE,
                                sep = '\t')
    return manifest


def run_reformatting(data, samples,
                     library,
                     out_prefix):
    '''
        Run each step if input exists. Runs slower steps only.
    '''
    manifest = name_reformatted(data, samples,
                                library,
                                out_prefix)
    #  ====================================
    #  Non-WGS metrics
    #  ====================================
    if library != 'WGS': # test again just to be able to read in one screen
#    if library == 'WGS': # use only for testing
        #  ====================================
        #  HsMetrics
        #  ====================================
        reformatted = False
        for sample_id in samples:
            hs_metrics_file = data[(data.sample_id == sample_id)]['hs_metrics_file'].values[0]
            if test_input(hs_metrics_file):
                hs_metrics_out = read_file(hs_metrics_file)
                reformatted = reformat_hs_metrics(hs_metrics_out,
                                                  sample_id,
                                                  reformatted)
        yield((reformatted, manifest['hs_metrics_file_reformatted']))
        #  ====================================
        #  HsMetrics perTargetCoverage
        #  ====================================
        mean_coverage = dict()
        mean_coverage_histogram = dict()
        normalized_coverage = dict()
        targets = list()
        reformatted = False
#        for sample_id in samples:
#            hs_metrics_ptc_file = data[(data.sample_id == sample_id)]['hs_metrics_ptc_file'].values[0]
#            if test_input(hs_metrics_ptc_file):
##                hs_metrics_ptc_out = read_file(hs_metrics_ptc_file)
#                hs_metrics_ptc_out = read_data(hs_metrics_ptc_file)
#                print('hs_metrics_ptc_file', hs_metrics_ptc_file)
#                import sys
#                sys.exit(0)
#                mean_coverage, mean_coverage_histogram, normalized_coverage, targets = get_hs_metrics_ptc(hs_metrics_ptc_out,
#                                                                                                          sample_id,
#                                                                                                          mean_coverage,
#                                                                                                          mean_coverage_histogram,
#                                                                                                          normalized_coverage,
#                                                                                                          targets)
#        reformatted = reformat_hs_metrics_ptc(samples,
#                                              mean_coverage,
#                                              targets)
        reformatted = get_hs_metrics_mean(data, samples, type='mean_coverage')
        yield((reformatted, manifest['hs_metrics_ptc_file_reformatted']))

#        reformatted = reformat_hs_metrics_hist_ptc(samples,
#                                                   mean_coverage_histogram,
#                                                   targets)
        reformatted = get_hs_metrics_mean_hist(data, samples)
        yield((reformatted, manifest['hs_metrics_hist_file_reformatted']))

#        reformatted = reformat_hs_metrics_norm_ptc(samples,
#                                                   normalized_coverage,
#                                                   targets)
        reformatted = get_hs_metrics_mean(data, samples, type='normalized_coverage')
        yield((reformatted, manifest['hs_metrics_norm_file_reformatted']))



def main():
    '''
        Stand-in for custom modular tool (runs from commandline or can be
        imported as a python module.
    '''
    log.basicConfig(format='%(levelname)s:  %(message)s', level=log.DEBUG)
    ##################################
    #           Get arguments        #
    ##################################
    parser = ArgumentParser(description='Reformat stadard out from aligned WGS or Exome data.', epilog='')
    parser.add_argument('--manifest', dest ='manifest_file',
                        help='Manifest for sample results files.',
                        type=str,
                        required=True)
    parser.add_argument('--out', dest='out_prefix',
                        help='Output directory (Required).',
                        required=True)
    parser.add_argument('--library',
                        help='Specify whether the data is WGS, Exome, Targeted or Panel. '
                        'Required.',
                        required=True,
                        choices=['WGS', 'Exome', 'Targeted', 'Panel'])
    args = parser.parse_args()
    #########################
    # Sanity checks
    #########################
    if os.path.isfile(args.manifest_file):
        manifest_file = args.manifest_file
    else:
        log.error('Manifest file {0} cannot be found.'.format(args.manifest_file))
        sys.exit(1)
    data = pd.read_csv(manifest_file)
    samples = set(data.sample_id)
    #########################
    # Make QC directory
    #########################
    out_prefix = args.out_prefix
    if not os.path.isdir(os.path.dirname(out_prefix)):
        os.makedirs(os.path.dirname(out_prefix), '0770')
    log.info('=================================================================')
    log.info('Merge metrics...')
    log.info('=================================================================')
    for reformatted, reformatted_file in run_reformatting(data, samples,
                                                          args.library,
                                                          out_prefix):
        if isinstance(reformatted, pd.DataFrame):
            reformatted.to_csv(reformatted_file,
                               index=False,
                               quoting=csv.QUOTE_NONE,
                               sep = '\t')
        else:
            try:
                if reformatted and len(reformatted) > 1 : # only write if output is longer than header line
                    with open(reformatted_file, 'w') as reformat_out:
                        for line in reformatted:
                            reformat_out.write(line)
            except OSError:
                log.error('cannot write to ' + reformatted_file + '\n')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

