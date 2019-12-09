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
    if str(filename) == 'nan':
        return False
    if not os.path.isfile(filename):
        log.warning('file {0} was not found.\n'.format(filename))
        return(False)
    return(True)


def read_data(file, sep='\t', comment='#'):
    '''
        Read in file and output a list of lines.
        '''
    data = pd.read_csv(file, sep=sep, comment=comment)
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


def reformat_depth_of_coverage_exome(data_frames, data):
    '''
        Reformat all coverage results for a project.
    '''
    new_data = pd.concat(data_frames)
    filtered_data = new_data[new_data.sample_id != 'Total']
    filtered_data['type'] = filtered_data.apply(lambda row: data[(data.sample_id == row.sample_id)]['type'].values[0], axis=1)
    return filtered_data


def reformat_flagstat(flagstat_out, sample, reformatted):
    '''
        join reformatted lines from FlagStat.
    '''
    compiled = {'total' : re.compile('(\d+)\s+in\s+total.*\n'),
                'QC failure' : re.compile('(\d+)\s+QC\s+failure.*\n'),
                'duplicates' : re.compile('(\d+)\s+duplicates.*\n'),
                'mapped' : re.compile('(\d+)\s+mapped\s+\(.*\).*\n'),
                'paired in sequencing' : re.compile('(\d+)\s+paired\s+in\s+sequencing.*\n'),
                'read1' : re.compile('(\d+)\s+read1.*\n'),
                'read2' : re.compile('(\d+)\s+read2.*\n'),
                'properly paired' : re.compile('(\d+)\s+properly\s+paired.*\n'),
                'with itself and mate mapped' : re.compile('(\d+)\s+with\s+itself\s+and\s+mate\s+mapped.*\n'),
                'singletons' : re.compile('(\d+)\s+singletons\s+\(.*\).*\n'),
                'with mate mapped to a different chr' : re.compile('(\d+)\s+with\s+mate\s+mapped\s+to\s+a\s+different\s+chr\n'),
                'with mate mapped to a different chr (mapQ>=X)' : re.compile('(\d+)\s+with\s+mate\s+mapped\s+to\s+a\s+different\s+chr\s+\(mapQ(.*)\).*\n')}
    new_line = filter(lambda line : compiled['with mate mapped to a different chr (mapQ>=X)'].match(line), flagstat_out)[0]
    mapq = compiled['with mate mapped to a different chr (mapQ>=X)'].match(new_line).group(2)
    mapq_filter = 'with mate mapped to a different chr (mapQ' +  mapq + ')'
    compiled[mapq_filter] = re.compile('(\d+)\s+with\s+mate\s+mapped\s+to\s+a\s+different\s+chr\s+\(mapQ' +  mapq + '\).*\n')
    if not reformatted:
        reformatted = ['\t'.join(['sample', 'total', 'QC failure', 'duplicates',
                                  'mapped', 'paired in sequencing', 'read1',
                                  'read2', 'properly paired',
                                  'with itself and mate mapped', 'singletons',
                                  'with mate mapped to a different chr',
                                  mapq_filter]) + '\n']
    buffer = [sample]
    for feature in ['total', 'QC failure', 'duplicates',
                    'mapped', 'paired in sequencing', 'read1',
                    'read2', 'properly paired',
                    'with itself and mate mapped', 'singletons',
                    'with mate mapped to a different chr',
                    mapq_filter]:
        new_line = filter(lambda line : compiled[feature].match(line), flagstat_out)[0]
        value = compiled[feature].match(new_line).group(1)
        buffer.append(str(value))
    metrics_line = '\t'.join(buffer) + '\n'
    reformatted.append(metrics_line)
    return(reformatted)


def reformat_alignment_summary(alignment_summary_metrics_out, sample, reformatted):
    '''
        MultipleMetrics.alignment_summary_metrics. Only grabs line describing 
        pairs (rather than the lines describing first of pairs and second of 
        pairs).
    '''
    if not reformatted:
        reformatted = ['\t'.join(['CATEGORY', 'TOTAL_READS', 'PF_READS', 'PCT_PF_READS', 'PF_NOISE_READS', 'PF_READS_ALIGNED', 'PCT_PF_READS_ALIGNED', 'PF_ALIGNED_BASES', 'PF_HQ_ALIGNED_READS', 'PF_HQ_ALIGNED_BASES', 'PF_HQ_ALIGNED_Q20_BASES', 'PF_HQ_MEDIAN_MISMATCHES', 'PF_MISMATCH_RATE', 'PF_HQ_ERROR_RATE', 'PF_INDEL_RATE', 'MEAN_READ_LENGTH', 'READS_ALIGNED_IN_PAIRS', 'PCT_READS_ALIGNED_IN_PAIRS', 'BAD_CYCLES', 'STRAND_BALANCE', 'PCT_CHIMERAS', 'PCT_ADAPTER', 'SAMPLE', 'LIBRARY', 'READ_GROUP']) + '\n']

    for line in alignment_summary_metrics_out:
        toks = line.split('\t')
        if toks[0] == 'PAIR':
            reformatted.append(re.sub('PAIR', sample, line))
    return(reformatted)


def reformat_multiple_metrics(multiple_metrics_out, sample, reformatted,
                                       max_value, start_text, value_column):
    '''
        MultipleMetrics files. Only grabs lines describing
        value and read counts in the respective bin.
    '''
    if not reformatted:
        reformatted = {}
        reformatted[sample] = {}
    new_reformatted = {}
    new_reformatted[sample] = {}
    read = False
    values_exist = False
    for line in multiple_metrics_out:
        if line != '\n':
            toks = line.rstrip().split('\t')
            if read:
                if len(toks) >= value_column:
                    values_exist = True
                    new_reformatted[sample][toks[0]] = toks[value_column]
                    current = int(toks[0])
                    if current > max_value:
                        max_value = current
                else:
                    log.warning('column not found, file may not have BQSR run on it')
            if toks[0] == start_text: # start reading in correct section of STDOUT
                read = True
    if values_exist == True:
        reformatted.update(new_reformatted)
    return(reformatted, max_value)


def adjust_for_max_multiple_metrics(samples, reformatted, max_value):
    '''
        Adjust histogram based on max of all samples.
    '''
    reformatted_text = []
    for sample in samples:
        if not reformatted:
            return False
        elif sample in reformatted:
            line = [sample]
            for i in range(1, max_value):
                if str(i) in reformatted[sample]:
                    line.append(reformatted[sample][str(i)])
                else:
                    line.append('0')
            line = '\t'.join(line) + '\n'
            reformatted_text.append(line)
    header = ['SAMPLE'] # add header based on largest insert size in all samples
    for i in range(1, max_value):
        header.append(str(i))
    header_line = '\t'.join(header) + '\n'
    reformatted_text = [header_line] + reformatted_text
    return(reformatted_text)


def get_other_picard_metrics(wgs_metrics_out, data,
                             sample, reformatted_genome_territory):
    '''
        Read the output above the picard metrics histogram.
    '''
    header_seen = False
    for line in wgs_metrics_out:
        toks = line.rstrip().split('\t')
        if header_seen:
            sample_type = data[(data.sample_id == sample)]['type'].values[0]
            reformatted_genome_territory.append(sample + '\t' + sample_type + '\t' + line)
            header_seen = False
        if toks[0] == 'GENOME_TERRITORY':
            header_seen = True
            genome_territory_header = 'SAMPLE\ttype\t' + line
    return(reformatted_genome_territory, genome_territory_header)


def adjust_for_max_picard(picard_samples, reformatted, picard_max_coverage):
    '''
        Reformat picard coverage text based on the max coverage of all samples.
    '''
    reformatted_text = []
    header = []
    header.append('Depth')
    for sample in picard_samples:
        header.append(sample)
    reformatted_text.append(('\t'.join(header) + '\n'))

    for depth in range(picard_max_coverage):
        line = []
        line.append(str(depth))
        if str(depth) not in reformatted[sample]:
            for sample in picard_samples:
                line.append('0')
        else:
            for sample in picard_samples:
                if sample in reformatted:
                    try:
                        line.append(reformatted[sample][str(depth)])
                    except IndexError:
                        line.append('0')
                else:
                    line.append('0')
        reformatted_text.append('\t'.join(line) + '\n')
    return(reformatted_text)

def reformat_gc_bias_summary(data_frames,
                             data,
                             samples,
                             reformatted):
    '''
        Reformat GC bias file text.
    '''
    new_data = pd.concat(data_frames)
    new_data['sample_id'] = samples
    new_data['type'] = new_data.apply(lambda row: data[(data.sample_id == row.sample_id)]['type'].values[0], axis=1)
    return(new_data)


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
    report_manifest = pd.DataFrame(manifest, index=[0])
    report_manifest_file = os.path.join(out_prefix, 'report_manifest.csv')
    report_manifest.to_csv(report_manifest_file,
                                index=False,
                                quoting=csv.QUOTE_NONE,
                                sep = '\t')
    return manifest


def run_reformatting(data, samples,
                     library,
                     out_prefix):
    '''
        Run each step if input exists. Only runs fastest steps.
    '''
    manifest = name_reformatted(data, samples,
                                library,
                                out_prefix)
    #  ====================================
    #  Exome coverage
    #  ====================================
    if library != 'WGS':
        reformatted = False
        data_frames = []
        for sample_id in samples:
            depth_of_coverage_exome_file = data[(data.sample_id == sample_id)]['depth_of_coverage_exome_file'].values[0]
            if test_input(depth_of_coverage_exome_file):
                data_frames.append(read_data(depth_of_coverage_exome_file))
        if len(data_frames) > 0:
            reformatted = reformat_depth_of_coverage_exome(data_frames, data)
            yield((reformatted, manifest['depth_of_coverage_exome_file_reformatted']))
    #  ====================================
    #  FlagStat
    #  ====================================
    reformatted = False
    for sample_id in samples:
        flagstat_file = data[(data.sample_id == sample_id)]['flagstat_file'].values[0]
        print(sample_id, flagstat_file)
        if test_input(flagstat_file):
            flagstat_out = read_file(flagstat_file)
            import pprint
            pprint.pprint(flagstat_out)
            reformatted = reformat_flagstat(flagstat_out,
                                            sample_id,
                                            reformatted)
    yield((reformatted, manifest['flagstat_file_reformatted']))
    #  ====================================
    #  MultipleMetrics Alignment Summary Metrics
    #  ====================================
    reformatted = False
    for sample_id in samples:
        alignment_file = data[(data.sample_id == sample_id)]['alignment_file'].values[0]
        if test_input(alignment_file):
            alignment_summary_metrics_out = read_file(alignment_file)
            reformatted = reformat_alignment_summary(alignment_summary_metrics_out,
                                                     sample_id,
                                                     reformatted)
    yield((reformatted, manifest['alignment_summary_file_reformatted']))
    #  ====================================
    #  MultipleMetrics.insert_size_metrics
    #  ====================================
    reformatted = False
    max_insert = 0
    for sample_id in samples:
        insert_size_file = data[(data.sample_id == sample_id)]['insert_size_file'].values[0]
        if test_input(insert_size_file):
            insert_size_out = read_file(insert_size_file)
            reformatted, max_insert = reformat_multiple_metrics(insert_size_out,
                                                                sample_id,
                                                                reformatted,
                                                                max_insert,
                                                                'insert_size',
                                                                value_column=1)
    reformatted_text = adjust_for_max_multiple_metrics(samples, reformatted, max_insert)
    if reformatted_text:
        yield((reformatted_text, manifest['insert_size_file_reformatted']))
    #  ====================================
    #  MultipleMetrics.quality_by_cycle_metrics
    #  ====================================
    reformatted = False
    max_cycle = 0
    for sample_id in samples:
        qual_by_cycle_file = data[(data.sample_id == sample_id)]['qual_by_cycle_file'].values[0]
        if test_input(qual_by_cycle_file):
            qual_by_cycle_out = read_file(qual_by_cycle_file)
            reformatted, max_cycle = reformat_multiple_metrics(qual_by_cycle_out,
                                                               sample_id,
                                                               reformatted,
                                                               max_cycle,
                                                               'CYCLE',
                                                               value_column=1)
        qual_by_cycle_file_pre_bqsr = data[(data.sample_id == sample_id)]['qual_by_cycle_file_pre_bqsr'].values[0]
        if test_input(qual_by_cycle_file_pre_bqsr):
            qual_by_cycle_out = read_file(qual_by_cycle_file_pre_bqsr)
            reformatted_before, max_cycle_before = reformat_multiple_metrics(qual_by_cycle_out,
                                                                             sample_id,
                                                                             reformatted,
                                                                             max_cycle,
                                                                             'CYCLE',
                                                                             value_column=1)
    reformatted_text = adjust_for_max_multiple_metrics(samples, reformatted, max_cycle)
    if reformatted_text:
        yield((reformatted_text, manifest['qual_by_cycle_file_reformatted']))
    #  ====================================
    #  MultipleMetrics.quality_distribution_metrics
    #  ====================================
    reformatted = False
    reformatted_before = False
    max_quality = 0
    max_quality_before = 0
    for sample_id in samples:
        quality_dist_file = data[(data.sample_id == sample_id)]['quality_dist_file'].values[0]
        quality_dist_file_pre_bqsr = data[(data.sample_id == sample_id)]['quality_dist_file_pre_bqsr'].values[0]
        if test_input(quality_dist_file):
            quality_dist_out = read_file(quality_dist_file)
            reformatted, max_quality = reformat_multiple_metrics(quality_dist_out,
                                                                 sample_id,
                                                                 reformatted,
                                                                 max_quality,
                                                                 'QUALITY',
                                                                 value_column=1)
        if test_input(quality_dist_file_pre_bqsr):
            quality_dist_out = read_file(quality_dist_file_pre_bqsr)
            reformatted_before, max_quality_before = reformat_multiple_metrics(quality_dist_out,
                                                                               sample_id,
                                                                               reformatted_before,
                                                                               max_quality_before,
                                                                               'QUALITY',
                                                                               value_column=1)
    reformatted_text = adjust_for_max_multiple_metrics(samples,
                                                       reformatted,
                                                       max_quality)
    if reformatted_text:
        yield((reformatted_text, manifest['quality_dist_file_reformatted']))
    reformatted_text_before = adjust_for_max_multiple_metrics(samples,
                                                       reformatted_before,
                                                       max_quality_before)
    if reformatted_text:
        yield((reformatted_text_before, manifest['quality_dist_file_reformatted_before']))

    #  ====================================
    #  WGS coverage
    #  ====================================
    # BedTools.coverage needs no reformatting use from 'qc' dir
    if library == 'WGS':
        reformatted = False
        reformatted_genome_territory = []
        #  ====================================
        #  CollectWgsMetrics
        #  ====================================
        picard_max_coverage = 0
        reformatted_text = []
        for sample_id in samples:
            wgs_metrics_file = data[(data.sample_id == sample_id)]['wgs_metrics_file'].values[0]
            if test_input(wgs_metrics_file):
                #  ====================================
                #  Get histogram
                #  ====================================
                wgs_metrics_out = read_file(wgs_metrics_file)
                reformatted, picard_max_coverage = reformat_multiple_metrics(wgs_metrics_out,
                                                                     sample_id,
                                                                     reformatted,
                                                                     picard_max_coverage,
                                                                     'coverage',
                                                                     value_column=1)
                #  ====================================
                #  get other picard metrics
                #  ====================================
                reformatted_genome_territory, genome_territory_header = get_other_picard_metrics(wgs_metrics_out,
                                                                                                 data,
                                                                                                 sample_id,
                                                                                                 reformatted_genome_territory)
        picard_samples = [sample for sample in samples if sample in reformatted]
        reformatted_text = adjust_for_max_picard(picard_samples,
                                                 reformatted,
                                                 picard_max_coverage)
        yield((reformatted_text, manifest['picard_max_coverage_file_reformatted']))
        reformatted_genome_territory = [genome_territory_header] + reformatted_genome_territory
        yield((reformatted_genome_territory, manifest['picard_coverage_metrics_file_reformatted']))
#    if library == 'WGS': # test again just to be able to read in one screen
    reformatted = []
    #  ====================================
    #  GcBiasMetrics.gc_bias_summary
    #  ====================================
    reformatted = False
    data_frames = []
    for sample_id in samples:
        gc_bias_file = data[(data.sample_id == sample_id)]['gc_bias_file'].values[0]
        if test_input(gc_bias_file):
            data_frames.append(read_data(gc_bias_file))
    if len(data_frames) > 0:
        reformatted = reformat_gc_bias_summary(data_frames,
                                               data,
                                               samples,
                                               reformatted)
    yield((reformatted, manifest['gc_bias_metrics_file_reformatted']))

    if library == 'WGS': # test again just to be able to read in one screen
        reformatted = ['Sample\tAutocorrelation\n']
        #  ====================================
        #  autocorrelation
        #  ====================================
        for sample_id in samples:
            autocorrelation_file = data[(data.sample_id == sample_id)]['autocorrelation_file'].values[0]
            if test_input(autocorrelation_file):
                autocorrelation_out = read_file(autocorrelation_file)
                reformatted += ['\t'.join([sample_id, autocorrelation_out[0]])]
        yield((reformatted, manifest['autocorrelation_file_reformatted']))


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
        os.makedirs(os.path.dirname(out_prefix), 0770)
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

