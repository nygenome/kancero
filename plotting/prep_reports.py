import os
import sys
import pandas as pd
import numpy as np
import pysam
import oncoprep_order
from collections import defaultdict
import collections
import logging as log
import prep
import json
import plotly.offline as po
import plotly.graph_objects as go
import plotly.express as px
from plotly import tools
import colorlover as cl

import prep


pd.set_option('display.max_columns', 500)


def calc_vaf(record, bcf_in, tumor, normal):
    '''
        Calc VAF from a merged VCF file.
    '''
    if 'AD' in record.samples[bcf_in.header.samples[1]].keys() \
                    and 'AD' in record.samples[bcf_in.header.samples[0]].keys():
        t_alt_count = int(record.samples[tumor]['AD'][1])
        t_ref_count = int(record.samples[tumor]['AD'][0])
        n_alt_count = int(record.samples[normal]['AD'][1])
        n_ref_count = int(record.samples[normal]['AD'][0])
    else:
        t_alt_count = False
        t_ref_count = False
        n_alt_count = False
        n_ref_count = False
    if t_alt_count:
        vaf = 100 * (float(t_alt_count) /(t_alt_count + t_ref_count))
        if (n_alt_count + n_ref_count) > 0:
            normal_vaf = 100 * (float(n_alt_count) /(n_alt_count + n_ref_count))
        else:
            normal_vaf = 0
    else:
        vaf = np.nan
        normal_vaf = np.nan
    return vaf, normal_vaf


def complement_sub(substitution):
    '''
    Return the reverse complement
    '''
    comp_sub = {'C>A': 'C>A',
                'G>T' : 'C>A',
                'C>G' : 'C>G',
                'G>C' : 'C>G',
                'C>T' : 'C>T',
                'G>A' : 'C>T',
                'T>A' : 'T>A',
                'A>T' : 'T>A',
                'T>C' : 'T>C',
                'A>G' : 'T>C',
                'T>G' : 'T>G',
                'A>C' : 'T>G'}
    if substitution in comp_sub:
        return comp_sub[substitution]
    else:
        return substitution


def color_sub(substitution):
    '''
    Return a color based on the kind of substitution
    '''
    col_sub = {'C>A': '#66c2a5',
            'C>G' : '#fc8d62',
            'C>T' : 'red',
            'T>A' : '#e78ac3',
            'T>C' : '#a6d854',
            'T>G' : '#ffd92f'}
    if substitution in col_sub:
        return col_sub[substitution]
    else:
        return 'black'


def prep_data(supplemental_vcf):
    '''
        Make dataframe to parse for all project-level report figures.
    '''
    tumor = supplemental_vcf.bcf_in.header.samples[1]
    normal = supplemental_vcf.bcf_in.header.samples[0]
    # make some lists...
    genes, HGVSps, impacts, variant_effects = ([] for i in range(4))
    positions, chroms, gene_links, bafs = ([] for i in range(4))
    cosmics, cosmic_counts, links, sifts = ([] for i in range(4))
    fathmm_somatics, fathmm_classes, fathmm_preds, polyphens = ([] for i in range(4))
    tiers, cosmics, hallmarks, cosmic_counts = ([] for i in range(4))
    callers, supporters, na_substitutions, color_substitutions = ([] for i in range(4))
    normal_vafs, call_types, var_filters, uniq_calls = ([] for i in range(4))
    color_substitutions, substitutions, fathmms, clin_sigs = ([] for i in range(4))
    HighConfidences, vafs, normal_vafs, tools = ([] for i in range(4))
    callers_aggree, supporters_aggree, confidences = ([] for i in range(3))
    for record in supplemental_vcf.bcf_in.fetch():
        var_filter = record.filter.keys()[0] # 'PASS', 'SUPPORT' are passing values
        supplemental_vcf.set_cgc_dicts(record)
        cgc_dicts = supplemental_vcf.cgc_dicts
        csq_dicts = prep.get_csqs(record, supplemental_vcf.csq_columns,
                                  vcf_backup=supplemental_vcf.vcf_backup)
        for i, alt in enumerate(record.alts):
            if 'called_by' in record.info:
                current_tools = tuple(record.info['called_by'])
            else:
                current_tools = ()
        HighConfidence = record.info['HighConfidence']
        if HighConfidence:
            confidence = 'HighConfidence'
        elif var_filter == 'PASS':
            confidence = 'LowConfidence'
        else:
            confidence = 'NYGCfiltered'
        call_type = record.info['TYPE']
        effect = csq_dicts[i]['Consequence']
        gene = csq_dicts[i]['SYMBOL']
        impact = csq_dicts[i]['IMPACT']
        clin_sig = csq_dicts[i]['CLIN_SIG']
        sift = csq_dicts[i]['SIFT']
        HGVSp = csq_dicts[i]['HGVSp']
        if 'FATHMM_SOMATIC' in csq_dicts[i]:
            fathmm_somatic = csq_dicts[i]['FATHMM_SOMATIC']
            fathmm_class = fathmm_somatic.split('(')[0]
            try:
                fathmm_pred = float(fathmm_somatic.split('(')[-1].split(')')[0])
            except ValueError:
                fathmm_pred = 1000
        else:
            fathmm_somatic = ''
            fathmm_class = ''
            fathmm_pred = ''
        tier = cgc_dicts[i]['Tier']
        if 'PolyPhen' in csq_dicts[i]:
            polyphen = csq_dicts[i]['PolyPhen']
        else:
            polyphen = ''
        if 'CosmicCoding' in csq_dicts[i]:
            cosmic = csq_dicts[i]['CosmicCoding']
            if gene != '':
                gene_link = 'https://www.genecards.org/cgi-bin/carddisp.pl?gene=' + gene
            else:
                gene_link = 'https://www.genecards.org'
            if cosmic != '':
                link = 'https://cancer.sanger.ac.uk/cosmic/mutation/overview?id=' + cosmic.replace('COSM', '')
            else:
                link = 'https://cancer.sanger.ac.uk/cosmic'
            cosmic_count = csq_dicts[i]['CosmicCoding_CNT']
        else:
            cosmic = ''
            cosmic_count = ''
            gene_link = ''
            link = ''
        if 'Hallmark' in cgc_dicts.keys():
            hallmark = cgc_dicts[i]['Hallmark']
        else:
            hallmark = ''
        vaf, normal_vaf = calc_vaf(record, supplemental_vcf.bcf_in, tumor, normal)
        count = len(current_tools)
        support_count = 0
        if 'supported_by' in record.info:
            support_count = len(record.info['supported_by'])
        na_substitution = complement_sub(str(record.ref) + '>' + str(alt))
        color_substitution = color_sub(na_substitution)
        for num, tool in enumerate(current_tools):
            if num == 0:
                uniq_calls.append(True)
            else:
                uniq_calls.append(False)
            genes.append(gene)
            tiers.append(tier)
            polyphens.append(polyphen)
            cosmics.append(cosmic)
            links.append(link)
            gene_links.append(gene_link)
            cosmic_counts.append(cosmic_count)
            hallmarks.append(hallmark)
            impacts.append(impact)
            clin_sigs.append(clin_sig)
            sifts.append(sift)
            HGVSps.append(HGVSp.split(':')[-1])
            fathmm_somatics.append(fathmm_somatic)
            fathmm_classes.append(fathmm_class)
            fathmm_preds.append(fathmm_pred)
            HighConfidences.append(HighConfidence)
            callers.append(current_tools)
            if 'supported_by' in record.info:
                supporters.append(tuple(record.info['supported_by']))
            else:
                supporters.append(())
            vafs.append(vaf)
            normal_vafs.append(normal_vaf)
            tools.append(tool)
            callers_aggree.append(count)
            supporters_aggree.append(support_count)
            variant_effects.append(effect)
            call_types.append(call_type)
            positions.append(record.pos)
            chroms.append(record.chrom)
            substitutions.append(na_substitution)
            color_substitutions.append(color_substitution)
            var_filters.append(var_filter)
            confidences.append(confidence)
    data = pd.DataFrame({'tool' : tools,
                        'vaf' : vafs,
                        'normal_vaf' : normal_vafs,
                        'callers_agree' : callers_aggree,
                        'supporters_aggree' : supporters_aggree,
                        'supporters' : supporters,
                        'callers' : callers,
                        'consequence' : variant_effects,
                        'uniq_call' : uniq_calls,
                        'chrom' : chroms,
                        'position' : positions,
                        'call_type' : call_types,
                        'substitution' : substitutions,
                        'color_substitution' : color_substitutions,
                        'gene' : genes,
                        'tier' : tiers,
                        'polyphen' : polyphens,
                        'cosmic' : cosmics,
                        'link' : links,
                        'gene_link' : gene_links,
                        'cosmic_count' : cosmic_counts,
                        'hallmark' : hallmarks,
                        'impact' : impacts,
                        'clin_sig' : clin_sigs,
                        'sift' : sifts,
                        'HGVSp' : HGVSps,
                        'fathmm_somatic' : fathmm_somatics,
                        'fathmm_class' : fathmm_classes,
                        'fathmm_pred' : fathmm_preds,
                        'HighConfidence' : HighConfidences,
                        'var_filter' : var_filters,
                        'confidence' : confidences})
    return data


def narrow(value):
    if isinstance(value, str):
        if len(value) > 12:
            rows = []
            intervals = [x for x in range(0, len(value), 12)] + [len(value)]
            for x, i in enumerate(range(0, len(value), 12)):
                rows.append(value[i:i+1])
            value = '<br>'.join(rows)
    return value


def prep_meta(meta_file, sample_ids, main_row=1):
    '''
        make table of all groups for a samples.
        take first column as the main group to sort on.
    '''
    if meta_file and str(meta_file) != 'False':
        data = pd.read_csv(meta_file)
        main_class = data.columns[main_row] # take first group as main type
        data.index = data.pair_name.tolist() # useful for quick lookup
        main_class_types = data[main_class].unique()
    else:
        main_class = 'default'
        main_class_types = ['Tumor']
        data = pd.DataFrame({'pair_name' : sample_ids,
                            'default' : ['Tumor'] * len(sample_ids)})
        data = data.set_index(pd.Index(sample_ids)) # useful for quick lookup
        for col in data.columns:
            data[col] = data.apply(lambda row: narrow(row[col]), axis=1)
    data = data[data['pair_name'].isin(sample_ids)]
    return data, main_class, main_class_types
    
    
def prep_sample_level(data, main_class, sample_ids):
    '''
        make dictionary of levels and the samples included in them
        make dictionary for main class
        {'brain' : [sample1, sample2], 'lung' : [sample3, sample5]}
    '''
    sample_level = {}
    for row in data.iterrows():
        if row[1].pair_name in sample_ids:
            try:
                sample_level[row[1][main_class]].append(row[1].pair_name)
            except KeyError:
                sample_level[row[1][main_class]] = [row[1].pair_name]
    return sample_level


class CNV():
    '''
        Prep Copy number data.
    '''
    def __init__(self, chroms, running_lengths,
                 organism=False, cosmic_census_file=False):
        self.chroms = chroms
        self.running_lengths = running_lengths
        self.organism = organism
        self.cosmic_census_file = cosmic_census_file
        self.cnv_data_list = []
        self.cnvs = prep.CNV_SV(organism=self.organism,
                                cosmic_census_file=self.cosmic_census_file)
    
    def bound(self, log2):
        if log2 < -5:
            return -5
        if log2 > 5:
            return 5
        return log2

    def add_sample(self, cnv_file, sample_id):
        '''
            Add samples to list before concating dataframe
            Data is padded to include any missing intervals and sorted.
            Length is also calculated for barplot.
        '''
        cnv_data = self.prep_annotated_cnv(cnv_file=cnv_file, chroms=self.chroms,
                                           running_lengths=self.running_lengths,
                                           organism=self.organism,
                                           cosmic_census_file=self.cosmic_census_file)
        rel_cnv_data = cnv_data[['chr', 'start', 'end', 'cumulative_start_pos',
                                 'cumulative_end_pos', 'log2', 'kind', 'Cancer_census',
                                 'Cancer_census_tier1_wrap', 'Cancer_census_tier2']].copy()
        rel_cnv_data['log2'] = rel_cnv_data.apply(lambda  row: self.bound(row.log2), axis=1)
        rel_cnv_data['log2_hover'] = rel_cnv_data.apply(lambda  row: str(round(row.log2, 4)), axis=1)
        pad_cnv_data = self.pad_cnv(rel_cnv_data)
        pad_cnv_data['sample_id'] = sample_id
        pad_cnv_data['coordinates'] = pad_cnv_data.apply(lambda row: row.chr + ':' + str(row.start) + '-' + str(row.end), axis=1)
        pad_cnv_data['length'] = pad_cnv_data.apply(lambda row: row.end - row.start, axis=1)
        self.cnv_data_list.append(pad_cnv_data)

    def join_samples(self):
        self.cnv_data = pd.concat(self.cnv_data_list, ignore_index=True)
    
    def wrap_cnvs(self, cancer_census, n=6):
        '''wrap list of GCG genes from annotation'''
        new_string = ', '.join(gene + '<br>' if ((i % n) - (n-1)) == 0 else gene for i, gene in enumerate(cancer_census.split(', ')))
        return new_string

    def prep_annotated_cnv(self, cnv_file, chroms, running_lengths,
                           organism=False, cosmic_census_file=False):
        '''
            Prep CNV data for CNV plot.
        '''
        with open(cnv_file) as cnv:
            for line in cnv:
                if line.startswith('#'):
                    header = line.rstrip().replace('#', '')
        names = header.split('\t')
        cnv_data = pd.read_csv(cnv_file, sep='\t', comment='#',
                               names=names, dtype={'chr' : str})
        cnv_data = cnv_data[(~cnv_data.chr.isin(['Y', 'chrY', 'M', 'chrM']))].copy() # remove y to match other plots
        cnv_data['kind'] = 'neutral'
        #cnv_data.loc[(cnv_data['log2'] > 0.2 ),
        #          'kind'] = 'Amplification'
        #cnv_data.loc[(cnv_data['log2'] < -0.235),
        #          'kind'] = 'Deletion'
        #cnv_data.loc[cnv_data['type'] == 'DUP', 'kind'] = 'AMP'
        #cnv_data.loc[cnv_data['type'] == 'DEL', 'kind'] = 'DEL'
        cnv_data.loc[cnv_data['log2'] <= -0.2375, 'kind'] = 'DEL'
        cnv_data.loc[cnv_data['log2'] <= -1, 'kind'] = 'DEEP DEL'
        cnv_data.loc[cnv_data['log2'] >= 0.2, 'kind'] = 'AMP'
        cnv_data.loc[cnv_data['log2'] >= 0.584, 'kind'] = 'HIGH AMP'
        earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
        if cnv_data.empty:
            cnv_data = cnv_data.assign(cumulative_start_pos=None, cumulative_end_pos=None,
                                       Cancer_census=None,
                                       Cancer_census_tier1_wrap=None, Cancer_census_tier2=None)
        else:
            cnv_data['Cancer_census'] = cnv_data.apply(lambda row: self.cnvs.get_genes(row), axis=1)
            cnv_data['Cancer_census_tier1'] = cnv_data.apply(lambda row: self.cnvs.get_tier(row, 'Tier1'), axis=1)
            cnv_data['Cancer_census_tier1_wrap'] = cnv_data.apply(lambda row: self.wrap_cnvs(cancer_census=row.Cancer_census_tier1), axis=1)
            cnv_data['Cancer_census_tier2'] = cnv_data.apply(lambda row: self.cnvs.get_tier(row, 'Tier2'), axis=1)
            cnv_data['cumulative_start_pos'] = cnv_data.apply(lambda row: row.start + earlier_bases[str(row.chr)], axis=1)
            cnv_data['cumulative_end_pos'] = cnv_data.apply(lambda row: row.end + earlier_bases[str(row.chr)], axis=1)
        return cnv_data

    def insert_row(self, idx, data, data_insert):
        ''' Insert new row within dataframe'''
        first_data = data.iloc[:idx, ]
        last_data = data.iloc[idx:, ]
        inserted = first_data.append(data_insert, sort=True).append(last_data, sort=True).reset_index(drop=True)
        return inserted

    def pad_cnv(self, cnv_data):
        ''' Add intervals skipped by CNV caller. Set log2 to np.nan (null)'''
        # chroms, lengths, running_lengths
        chrom_starts = {self.chroms[i] : self.running_lengths[i] for i in range(len(self.chroms))}
        chrom_prevs = {self.chroms[i] : self.chroms[i-1] for i in range(len(self.chroms))}
        previous_end = -1
        # sort by sample and start positions
        sorted_cnv_data = cnv_data.sort_values(by=['cumulative_start_pos', 'cumulative_end_pos'])
        padded_cnv_data = sorted_cnv_data.copy()
        for row in sorted_cnv_data.iterrows():
            # if a gap exists
            if (previous_end + 1) < row[1].cumulative_start_pos:
                chrom = row[1].chr
                # insert Null section for previous chrom
                if chrom_starts[chrom] > (previous_end + 1):
                    cumulative_start_pos = previous_end + 1
                    cumulative_end_pos = chrom_starts[chrom] - 1
                    prev_chrom = chrom_prevs[chrom]
                    start = cumulative_start_pos - chrom_starts[prev_chrom]
                    end = cumulative_end_pos - chrom_starts[prev_chrom]
                    new_row = pd.DataFrame({'Cancer_census' : [''], 'Cancer_census_tier1_wrap': [''],
                                           'Cancer_census_tier2': [''],
                                           'kind': [''],
                                           'chr': [prev_chrom], 'start' : [start], 'end' : [end],
                                           'cumulative_start_pos' : [cumulative_start_pos],
                                           'cumulative_end_pos' : [cumulative_end_pos],
                                           'log2' : [np.nan],
                                           'log2_hover' : ['']})
                    padded_cnv_data =  padded_cnv_data.append(new_row, sort=True).reset_index(drop=True)
                    previous_end = cumulative_end_pos
            # add padding to current chromosome
            if (previous_end + 1) < row[1].cumulative_start_pos:
                cumulative_start_pos = previous_end + 1
                cumulative_end_pos = row[1].cumulative_start_pos - 1
                start = cumulative_start_pos - chrom_starts[chrom]
                end = cumulative_end_pos - chrom_starts[chrom]
                new_row = pd.DataFrame({'Cancer_census' : [''], 'Cancer_census_tier1_wrap': [''],
                                       'Cancer_census_tier2': [''],
                                       'kind': [''],
                                       'chr': [chrom], 'start' : [start], 'end' : [end],
                                       'cumulative_start_pos' : [cumulative_start_pos],
                                       'cumulative_end_pos' : [cumulative_end_pos],
                                       'log2' : [np.nan],
                                       'log2_hover' : ['']
                                       })
                padded_cnv_data =  padded_cnv_data.append(new_row, sort=True).reset_index(drop=True)
            previous_end = row[1].cumulative_end_pos
        padded_cnv_data = padded_cnv_data.sort_values(by=['cumulative_start_pos',
                                                          'cumulative_end_pos']).copy()
        return padded_cnv_data


class Onco():
    '''
        Preps and sorts a heatmap.
    '''
    
    def __init__(self, meta, sample_ids, rows, main_class=None, primary_level=None, group=False, genes=None,
                 organism=False, cosmic_census_file=False, library='WGS'):
        self.silent_consequences = ['intergenic_variant', 'upstream_gene_variant',
                                    '5_prime_UTR_variant',
                                    'synonymous_variant', 'stop_retained_variant',
                                    'intron_variant',
                                    '3_prime_UTR_variant', 'downstream_gene_variant',
                                    'regulatory_region_variant',
                                    'TF_binding_site_variant',
                                    'regulatory_region_ablation',
                                    'regulatory_region_amplification',
                                    'TFBS_ablation', 'TFBS_amplification',
                                    'non_coding_transcript_variant',
                                    'NMD_transcript_variant',
                                    'incomplete_terminal_codon_variant',
                                    'transcript_amplification',
                                    'transcript_amplification',
                                    'start_retained_variant']
        self.library = library
        self.main_class = main_class # class from metadata used to organize oncoprint
        self.primary_level = primary_level # level from the main class used to order genes
        self.group = group # whether or not to order genes by level as well as gene burden
        self.genes = genes # optional list of genes to filter final oncoprint by
        self.meta = meta
        self.rows = rows
        self.sample_ids = sample_ids
        self.heat_maps = []
        self.full_list = []
        self.heat_maps_cgc = []
        self.full_list_cgc = []
        self.organism = organism
        self.cosmic_census_file = cosmic_census_file
        if cosmic_census_file:
            self.cosmic_census = pd.read_csv(cosmic_census_file, dtype={'Tier': str})
        self.cnvs = prep.CNV_SV(organism=self.organism,
                                cosmic_census_file=self.cosmic_census_file)

    def add_sample(self, data, cnv_file, sample_id, supplemental_vcf, sv_bedpe_file):
        '''
            grab input values for SNV and CNV
            supplemental_vcf is an object that can be used to lookup the CGC
            annotations including "Role in Cancer"
        '''
        self.supplemental_vcf = supplemental_vcf
        onco_snv_indel_data = self.prep_onco_snv_indel(data)
        onco_cnv_data = self.prep_annotated_cnv(cnv_file)
        if sv_bedpe_file != 'NA':
            #  =======================
            #  SVs
            #  =======================
            sv_data = prep.read_sv(sv_bedpe_file)
            sv_table_data = prep.clean_sv_table(sv_data,
                                                self.organism,
                                                self.cosmic_census_file)
            onco_sv_data = self.prep_onco_sv(sv_table_data)
        else:
            onco_sv_data = pd.DataFrame({})
        self.join_onco(onco_snv_indel_data, onco_cnv_data, onco_sv_data, sample_id, cgc=True)

    def numeric_conversion(self):
        '''
            make a numeric table for a heatmap.
        '''
        pass

    def finish_row(self, row, current_class, sample_id):
        '''
            join info to create a heatmap column
        '''
        results = [attribute for attribute in [current_class, row[sample_id]] if isinstance(attribute, str)]
        return ';'.join(results)
    
    def join_row(self, row):
        '''
            join info to create a heatmap column
        '''
        if self.library == 'WGS':
            results = [attribute for attribute in [row.snv_indel, row.cnv, row.sv] if isinstance(attribute, str)]
        else:
            results = [attribute for attribute in [row.snv_indel, row.cnv] if isinstance(attribute, str)]
        return ';'.join(results)

    def lookup_cgc_tier(self, gene):
        ''' get role in cancer and tier'''
        if self.cosmic_census_file and gene in self.cosmic_census['Gene Symbol'].tolist():
            tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                          'Tier'].values[0]
            if str(tier) == 'nan':
                tier = ''
        else:
            tier = ''
        return str(tier)

    def lookup_cgc_role(self, gene):
        ''' get role in cancer and tier'''
        if self.cosmic_census_file and gene in self.cosmic_census['Gene Symbol'].tolist():
            role = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                          'Role in Cancer'].values[0]
            if str(role) == 'nan':
                role = ''
        else:
            role = ''
        return role

    def confirm_roll(self, row, role):
        if role == 'suppressor':
            role = 'tsg'
        roles = [role.strip().lower() for role in row.actual_role.split(',')]
        return (role in roles)


    def join_onco(self, onco_snv_indel_data, onco_cnv_data,
                  onco_sv_data, sample_id, cgc=False):
        '''
            Add the current class for the main class to the heat map.
            If non is provided just add tumor.
            
        '''
        data = pd.concat([onco_snv_indel_data, onco_cnv_data, onco_sv_data],
                         axis=1, sort=False)
        data['tier'] = data.apply(lambda row: self.lookup_cgc_tier(row.name), axis=1)
        data['actual_role'] = data.apply(lambda row: self.lookup_cgc_role(row.name), axis=1)
        for role in ['suppressor', 'oncogene', 'fusion']:
            data[role] = data.apply(lambda row: self.confirm_roll(row, role), axis=1)
        data = data.reset_index()
        data = data.rename(columns={'index': 'gene'})
        data['heat_map'] = data.apply(lambda row: self.join_row(row), axis=1)
        data['sample_id'] = sample_id
        print('appending sample onco data')
        if cgc:
            data_cgc = data[data.tier.isin(['1'])].copy()
            self.heat_maps_cgc.append(pd.DataFrame({sample_id : data_cgc.heat_map.tolist()},
                                                   index=data_cgc.gene))
            self.full_list_cgc.append(data_cgc)
            #append gene function to gene here
        self.heat_maps.append(pd.DataFrame({sample_id : data.heat_map.tolist()},
                                           index=data.gene))
        self.full_list.append(data)

    def join_samples(self, full_list):
        '''
            Make a table for quick lookup for hover annotations
        '''
        full_data = pd.concat(full_list,
                                   axis=0, sort=False)
        full_data.index = full_data.gene.tolist() # useful for quick lookup
        return full_data
    
    def join_samples_heatmap(self, heat_maps):
        '''
        '''
        heat_map = pd.concat(heat_maps,
                                   axis=1, sort=False)
        for sample_id in self.sample_ids:
            try:
                current_class = self.meta.loc[sample_id, self.main_class]
            except:
                current_class = 'default'
            heat_map[sample_id] = heat_map.apply(lambda row: self.finish_row(row, current_class,
                                                                             sample_id), axis=1)
        return heat_map

    def prep_annotated_cnv(self, cnv_file):
        '''
            Prep oncoplot. WARNING: uses TYPE to determine amplification and deletion.
            In the future use cnv_data['log2'] to set high AMP and DEL.
            Currently only reports Tier1 or Tier2 genes in AMPs and DELs.
        '''
        with open(cnv_file) as cnv:
            for line in cnv:
                if line.startswith('#'):
                    header = line.rstrip().replace('#', '')
        names = header.split('\t')
        cnv_data = pd.read_csv(cnv_file, sep='\t', comment='#',
                               names=names, dtype={'chr' : str})
        cnv_data = cnv_data[(~cnv_data.chr.isin(['Y', 'chrY', 'M', 'chrM']))].copy() # remove y to match other plots
        types = {}
        log2_amps = {}
        log2_dels = {}
        cnv_data['kind'] = 'neutral'
        #cnv_data.loc[(cnv_data['log2'] > 0.2 ),
        #          'kind'] = 'Amplification'
        #cnv_data.loc[(cnv_data['log2'] < -0.235),
        #          'kind'] = 'Deletion'
        #cnv_data.loc[cnv_data['type'] == 'DUP', 'kind'] = 'AMP'
        #cnv_data.loc[cnv_data['type'] == 'DEL', 'kind'] = 'DEL'
        cnv_data.loc[cnv_data['log2'] <= -0.2375, 'kind'] = 'DEL'
        cnv_data.loc[cnv_data['log2'] <= -1, 'kind'] = 'DEEP DEL'
        cnv_data.loc[cnv_data['log2'] >= 0.2, 'kind'] = 'AMP'
        cnv_data.loc[cnv_data['log2'] >= 0.584, 'kind'] = 'HIGH AMP'
        cnv_data['Cancer_census'] = cnv_data.apply(lambda row: self.cnvs.get_genes(row), axis=1)
        for row in cnv_data.iterrows():
            if row[1].kind in ['AMP', 'DEL','HIGH AMP', 'DEEP DEL']:
                for gene in row[1].Cancer_census:
                    gene_symbol = gene.split('|')[0]
                    types[gene_symbol] = row[1].kind
                    if row[1].kind in ['AMP', 'HIGH AMP']:
                        log2_amps[gene_symbol] = str(round(row[1].log2, 2))
                        log2_dels[gene_symbol] = np.nan
                    elif row[1].kind in ['DEL','DEEP DEL']:
                        log2_dels[gene_symbol] = str(round(row[1].log2, 2))
                        log2_amps[gene_symbol] = np.nan
        genes = types.keys()
        type_list = [types[gene] for gene in genes]
        log2_amps_list = [log2_amps[gene] for gene in genes]
        log2_dels_list = [log2_dels[gene] for gene in genes]
        onco_cnv_data = pd.DataFrame({'cnv' : type_list,
                                     'log2_del': log2_dels_list,
                                     'log2_amp': log2_amps_list
                                     }, index=genes)
        return onco_cnv_data

    def match_gene(self, row, disrupt, gene):
        '''Find rows where one gene in disruptL or R is the gene of interest
        '''
        row_genes = []
        for disrupt in ['DisruptL', 'DisruptR']:
            row_genes += row[disrupt].split(';')
        if gene in row_genes:
            return True
        return False
    
    def prep_onco_sv(self, sv_table_data):
        '''
            Convert the SV table into a table with gene for index
            Coordinates1    Coordinates2    Type    DisruptL    DisruptR
        '''
        all_genes = []
        for disrupt in ['DisruptL', 'DisruptR']:
            for genes in sv_table_data[disrupt]:
                for gene in genes.split(';'):
                    all_genes.append(gene)
        gene_list = list(set(all_genes))
        Coordinates1s_list = []
        Coordinates2s_list = []
        Types_list = []
        DisruptLs_list = []
        DisruptRs_list = []
        for gene in gene_list:
            gene_match = sv_table_data.apply(lambda row : self.match_gene(row,
                                                                          disrupt,
                                                                          gene), axis=1)
            sub_data = sv_table_data[gene_match]
            Coordinates1s = []
            Coordinates2s = []
            Types = []
            DisruptLs = []
            DisruptRs = []
            for row in sub_data.iterrows():
                Coordinates1s.append(row[1].Coordinates1)
                Coordinates2s.append(row[1].Coordinates2)
                if row[1].Type == 'DEL':
                    Types.append('SV_' + row[1].Type)
                else:
                    Types.append(row[1].Type)
                DisruptLs.append(row[1].DisruptL)
                DisruptRs.append(row[1].DisruptR)
            Coordinates1s_list.append(';'.join(Coordinates1s))
            Coordinates2s_list.append(';'.join(Coordinates2s))
            Types_list.append(';'.join(Types))
            DisruptLs_list.append(';'.join(DisruptLs))
            DisruptRs_list.append(';'.join(DisruptRs))
        data = pd.DataFrame({'coordinates1': Coordinates1s_list,
                            'coordinates2': Coordinates2s_list,
                            'sv': Types_list,
                            'disrupt_l': DisruptLs_list,
                            'disrupt_r': DisruptRs_list
                            },
                            index=gene_list)
        return data

    def prep_onco_snv_indel(self, data):
        '''
            Prep a column with "HIGH" or "MODERATE" for each
            gene. Default to the HIGH if both occur.
            Ignore variants in silent consequences list
        '''
        impacts = {}
        consequences = {}
        HGVSps = {}
        # should split consequence by &
        for row in data.iterrows():
            if row[1].consequence not in self.silent_consequences and row[1].impact in ['MODERATE', 'HIGH']:
                if row[1].impact == 'HIGH':
                    impacts[row[1].gene] = row[1].impact
                    consequences[row[1].gene] = row[1].consequence
                    HGVSps[row[1].gene] = row[1].HGVSp
                else:
                    if row[1].gene not in impacts or \
                            impacts[row[1].gene] != 'HIGH':
                        impacts[row[1].gene] = row[1].impact
                        consequences[row[1].gene] = row[1].consequence
                        HGVSps[row[1].gene] = row[1].HGVSp
        genes = impacts.keys()
        impact_list = [impacts[gene] for gene in genes]
        consequence_list = [consequences[gene] for gene in genes]
        HGVSp_list = [HGVSps[gene] for gene in genes]
        onco_snv_indel_data = pd.DataFrame({'snv_indel' : impact_list,
                                           'consequence' : consequence_list,
                                           'HGVSp': HGVSp_list,
                                           }, index=genes)
        return onco_snv_indel_data

    def filter_cnv(self, row, columns, filter=True):
        '''Return only lines with small variants and SV breakpoints that interupt CGC genes.'''
        for sample_id in columns:
            for var in row[sample_id].split(';'):
                if filter:
                    if var in ['MODERATE', 'HIGH']:
                        return True
                elif var in ['DEEP DEL', 'DEL', 'HIGH AMP', 'AMP', 'HIGH', 'MODERATE', 'INV', 'TRA', 'DUP', 'SV_DEL']:
                    return True
        return False

    def prep_onco(self, heat_map, filter=True):
        '''
            Select and order and filter data for oncoplot.
            Returns the rows intended to be in the final plot.
            
            # sample_level records which level of the main metadata type the samples belong to
            sample_level = {'brain' : [sample1, sample2],
                            'lung' : [sample3, sample5]}
            levels = ['brain', 'lung'] #list of levels to the main metadata type
            # group
            group = a boolean indicating whether or not to group samples by level
        '''
        self.sample_level = prep_sample_level(self.meta,
                                               self.main_class,
                                               self.sample_ids)
        levels = list(set(self.sample_level.keys()))
        complex_heatmaps = []
        columns = list(heat_map.columns)
        heat_map = heat_map[heat_map.apply(lambda row: self.filter_cnv(row, columns,filter=filter), axis=1)]
        # no group sort yet
        for complex_heatmap in oncoprep_order.order_data(complex_heatmap=heat_map,
                                                         sample_level=self.sample_level,
                                                         levels=levels,
                                                         rows=self.rows,
                                                         group=self.group,
                                                         genes=self.genes,
                                                         primary_level=self.primary_level):
            complex_heatmaps.append(complex_heatmap)
        sorted_complex_heatmap = pd.concat(complex_heatmaps,
                                           axis=1, sort=False)
        return sorted_complex_heatmap


class Make_meta(object):
    
    
    def __init__(self, gene='', impact='', tier='',
                 sv='',
                 consequence='',
                 HGVSp='', log2_amp='', log2_del='',
                 oncogene=0, suppressor=0, fusion=0):
        '''
            Make an object to describe each variant in the oncoplot table.
            ['Tier', 'Hallmark', 'Somatic', 'Germline', 'Tumour Types(Somatic)', 'Tumour Types(Germline)', 'Cancer Syndrome', 'Tissue Type', 'Molecular Genetics', 'Role in Cancer', 'Mutation Types']
            ['Gene', 'BIOTYPE', 'CLN_CLINICAL_SIGNIFICANCE', 'Consequence', 'CosmicCoding', 'CosmicCoding_AA', 'CosmicNonCoding', 'Existing_variation', 'AF_1000G', 'GnomadExomes_AF', 'GnomadGenomes_AF', 'HGVSc', 'HGVSp', 'IMPACT', 'NEAREST', 'PolyPhen', 'FATHMM', 'FATHMM_SOMATIC', 'SIFT', 'SYMBOL', 'SYMBOL_SOURCE']
        '''
        self.gene = gene
        self.oncogene = oncogene
        self.suppressor = suppressor
        self.fusion = fusion
        if str(sv) != 'nan':
            self.sv = sv
        else:
            self.sv = ''
        if not isinstance(impact, str):
            self.impact = ''
        else:
            self.impact = impact
        if not isinstance(tier, str):
            self.tier = ''
        else:
            self.tier = tier
        if not isinstance(consequence, str):
            self.consequence = ''
        else:
            self.consequence = consequence
        if not isinstance(HGVSp, str):
            self.HGVSp = ''
        else:
            self.HGVSp = HGVSp
        if not isinstance(log2_amp, str):
            self.log2_amp = ''
        else:
            self.log2_amp = log2_amp
        if not isinstance(log2_del, str):
            self.log2_del = ''
        else:
            self.log2_del = log2_del
        self.custom = {}

    def add_custom(self, key, value):
        '''
            Add a custom value to the metadata for testing.
        '''
        self.custom[key] = value


class Onco_plot_components():
    '''
        Splits heatmap data into values useful for ploting.
    '''
    
    def __init__(self, meta, main_class,
                 sorted_complex_heatmap, full_data,
                 cgc=False, kind_colors=False, library='WGS'):
        self.library = library
        self.main_class = main_class
        self.meta = meta.copy()
        self.full_data = full_data
        self.sorted_complex_heatmap = sorted_complex_heatmap
        self.onco_colors = {'AMP' : '#f75f5f', #light red
                            'HIGH AMP' : '#aa1b1b', #dark red
                            'DEL' : '#6e93e6', #light blue
                            'DEEP DEL' : '#31487b', #dark blue
                            'MODERATE' : '#008b00', #dark green
                            'HIGH' : 'black', #black
                            'MODIFIER' : '#05E5D1', #aqua
                            'non-coding' : '#707B7C', # grey
                            'germ line' : '#DAF7A6', # pale yellow-green
                            'wild type' : '#dddddd' #light gray
                            }
#        'INV', 'TRA', 'DUP', 'SV_DEL'
        self.onco_types = self.get_onco_types()
        self.tier_colors = {'1' : {'color' : '#FF00FF', 'name' : 'Tier 1'},
                            '2': {'color' : '#ccff00', 'name' : 'Tier 2'},
                            'Tier1' : {'color' : '#FF00FF', 'name' : 'Tier 1'},
                            'Tier2': {'color' : '#ccff00', 'name' : 'Tier 2'}
                            }
        self.role_colors = {'suppressor' : {'color' : '#a559ce', 'name' : 'Suppressor'},
                                'oncogene': {'color' : '#ffb53f', 'name' : 'Oncogene'},
                                'fusion': {'color' : 'black', 'name' : 'Fusion'}
                    }
        # data
        self.genes = self.sorted_complex_heatmap.index
        self.patients = list(self.sorted_complex_heatmap.columns)
        self.moderate_coordinates = self.prep_snv_indel_coordinates('MODERATE')
        self.high_coordinates = self.prep_snv_indel_coordinates('HIGH')
        self.all_coordinates = self.prep_all_coordinates()
        self.cnv_heatmap = self.prep_cnvs()
        self.sv_heatmap = self.prep_svs()
        self.snv_indel_heatmap = self.prep_snv_indels()
        self.meta_values = self.prep_meta_values()
        self.meta_data = pd.DataFrame(self.meta_values, index=self.genes)
        self.patient_meta_data = self.meta.drop(['pair_name'], axis=1)
        self.dark_colors = (['#333366', '#990033', '#FF9900'] + cl.scales['5']['qual']['Set1'] + cl.scales['5']['qual']['Dark2'] ) + ['rgb(145,63,22)', 'rgb(9,224,165)', 'rgb(159,101,148)', 'rgb(210,236,255)', 'rgb(113,230,52)', 'rgb(211,248,152)', 'rgb(244,151,154)', 'rgb(10,18,179)', 'rgb(194,244,23)', 'rgb(245,192,140)', 'rgb(237,181,73)', 'rgb(235,243,35)', 'rgb(121,62,185)', 'rgb(80,172,103)', 'rgb(159,121,24)', 'rgb(173,173,134)', 'rgb(6,170,5)', 'rgb(49,40,188)', 'rgb(116,240,134)', 'rgb(2,171,176)', 'rgb(127,214,75)', 'rgb(71,237,132)', 'rgb(112,12,84)', 'rgb(153,1,57)', 'rgb(157,199,96)', 'rgb(42,250,97)', 'rgb(98,112,131)', 'rgb(83,72,41)', 'rgb(58,59,247)', 'rgb(114,109,20)', 'rgb(230,220,5)', 'rgb(228,111,211)', 'rgb(126,9,78)', 'rgb(252,101,38)', 'rgb(107,89,63)', 'rgb(102,45,222)', 'rgb(232,163,198)', 'rgb(13,56,173)', 'rgb(222,213,54)', 'rgb(119,182,6)', 'rgb(184,68,49)', 'rgb(168,60,171)', 'rgb(183,81,140)', 'rgb(38,112,230)', 'rgb(43,81,253)', 'rgb(5,252,53)', 'rgb(109,213,33)', 'rgb(139,37,152)', 'rgb(170,177,113)', 'rgb(168,20,217)', 'rgb(242,194,210)', 'rgb(54,37,148)', 'rgb(199,141,179)', 'rgb(132,102,123)', 'rgb(158,132,172)', 'rgb(161,231,231)', 'rgb(84,58,63)', 'rgb(138,78,2)', 'rgb(142,76,144)', 'rgb(120,90,247)', 'rgb(240,131,181)', 'rgb(161,60,94)', 'rgb(164,226,201)', 'rgb(238,108,60)', 'rgb(66,251,168)', 'rgb(239,230,202)', 'rgb(231,232,205)', 'rgb(58,81,202)', 'rgb(159,221,123)', 'rgb(2,154,63)', 'rgb(120,169,237)', 'rgb(125,104,204)', 'rgb(91,92,47)', 'rgb(88,216,224)', 'rgb(51,224,50)', 'rgb(214,3,119)', 'rgb(229,251,125)', 'rgb(223,85,228)', 'rgb(23,213,50)', 'rgb(42,244,230)', 'rgb(200,184,228)', 'rgb(86,193,86)', 'rgb(200,96,108)', 'rgb(74,81,209)', 'rgb(182,163,144)', 'rgb(73,190,76)', 'rgb(68,199,23)', 'rgb(35,115,156)', 'rgb(195,202,131)', 'rgb(152,43,187)', 'rgb(106,172,61)', 'rgb(200,56,218)', 'rgb(151,254,101)', 'rgb(60,7,70)', 'rgb(76,232,214)', 'rgb(97,71,146)', 'rgb(176,84,240)', 'rgb(130,32,131)', 'rgb(5,245,215)', 'rgb(61,76,65)']
        self.palettes = (cl.scales['5']['qual']['Set2'] + cl.scales['5']['qual']['Accent'] + cl.scales['12']['qual']['Paired'] ) + ['rgb(201,201,130)', 'rgb(56,45,150)', 'rgb(185,8,161)', 'rgb(175,79,133)', 'rgb(118,80,254)', 'rgb(30,35,115)', 'rgb(163,60,44)', 'rgb(202,183,109)', 'rgb(189,6,217)', 'rgb(224,106,152)', 'rgb(119,97,37)', 'rgb(159,11,254)', 'rgb(177,69,75)', 'rgb(159,248,124)', 'rgb(243,97,3)', 'rgb(159,63,62)', 'rgb(33,125,193)', 'rgb(115,15,215)', 'rgb(84,29,101)', 'rgb(33,69,251)', 'rgb(197,5,243)', 'rgb(46,162,134)', 'rgb(51,238,248)', 'rgb(37,150,237)', 'rgb(70,30,9)', 'rgb(33,158,48)', 'rgb(17,210,228)', 'rgb(100,141,14)', 'rgb(51,99,238)', 'rgb(228,248,174)', 'rgb(60,71,237)', 'rgb(70,62,27)', 'rgb(214,179,178)', 'rgb(27,162,86)', 'rgb(135,51,192)', 'rgb(4,246,250)', 'rgb(53,104,174)', 'rgb(227,221,100)', 'rgb(171,230,170)', 'rgb(184,148,105)', 'rgb(154,216,131)', 'rgb(110,153,247)', 'rgb(85,228,100)', 'rgb(112,212,141)', 'rgb(184,89,100)', 'rgb(149,22,119)', 'rgb(10,107,163)', 'rgb(91,157,24)', 'rgb(31,188,152)', 'rgb(35,61,237)', 'rgb(64,132,164)', 'rgb(181,158,223)', 'rgb(150,119,250)', 'rgb(41,149,127)', 'rgb(190,119,156)', 'rgb(112,145,92)', 'rgb(71,172,128)', 'rgb(101,245,202)', 'rgb(23,62,92)', 'rgb(130,100,94)', 'rgb(143,243,17)', 'rgb(116,14,65)', 'rgb(108,76,224)', 'rgb(30,170,165)', 'rgb(224,176,238)', 'rgb(133,3,183)', 'rgb(208,228,76)', 'rgb(94,82,56)', 'rgb(174,243,104)', 'rgb(150,106,242)', 'rgb(140,229,57)', 'rgb(127,217,28)', 'rgb(33,80,103)', 'rgb(152,145,124)', 'rgb(109,67,55)', 'rgb(251,91,128)', 'rgb(112,156,161)', 'rgb(197,139,87)', 'rgb(209,160,146)', 'rgb(136,127,254)', 'rgb(242,94,111)', 'rgb(248,233,186)', 'rgb(196,105,24)', 'rgb(177,169,178)', 'rgb(90,217,168)', 'rgb(162,11,33)', 'rgb(232,141,7)', 'rgb(142,4,178)', 'rgb(39,162,108)', 'rgb(182,9,174)', 'rgb(189,53,81)', 'rgb(57,65,234)', 'rgb(223,116,153)', 'rgb(161,187,229)', 'rgb(168,240,104)', 'rgb(125,141,230)', 'rgb(247,23,3)', 'rgb(1,71,145)', 'rgb(175,227,51)', 'rgb(25,46,61)']
        # add known kind-color combos
        if not kind_colors:
            self.kind_colors = {}
        else:
            self.kind_colors = kind_colors
            self.palettes = [color for color in self.palettes if color not in self.kind_colors.values()]
        self.category_continuous = {}

    def get_onco_types(self):
        onco_types = collections.OrderedDict([('AMP', {'color' : '#f75f5f',
                                                    'start' : 0.00, 'end' : 0.10}),#light red
                                                   ('DEL', {'color' : '#6e93e6',
                                                    'start' : 0.10, 'end' : 0.20}),#light blue
                                                   ('MODIFIER', {'color' : '#05E5D1',
                                                    'start' : 0.20, 'end' : 0.30}),#aqua
                                                   ('MODERATE' , {'color' : '#008b00',
                                                    'start' : 0.3, 'end' : 0.40}),#dark green
                                                   ('HIGH AMP', {'color' : '#aa1b1b',
                                                    'start' : 0.40, 'end' : 0.50}),#dark red
                                                   ('HIGH', {'color' : 'black',
                                                    'start' : 0.50, 'end' : 0.60}),#black
                                                   ('DEEP DEL', {'color' : '#31487b',
                                                    'start' : 0.60, 'end' : 0.70}),#dark blue
                                                   ('INV', {'color' : '#F6BCBA', # light yellow
                                                    'start' : 0.70, 'end' : 0.71}),
                                                   ('TRA', {'color' : '#FFC300', # light orange
                                                    'start' : 0.71, 'end' : 0.72}),
                                                   ('DUP', {'color' : '#FF5733', # dark orange
                                                    'start' : 0.72, 'end' : 0.73}),
                                                   ('SV_DEL', {'color' : '#33FFBD', # teal
                                                    'start' : 0.73, 'end' : 0.74}),
                                                   ('non-coding', {'color' : '#707B7C',
                                                    'start' : 0.74, 'end' : 0.80}),# grey
                                                   ('germ line', {'color' : '#DAF7A6',
                                                    'start' : 0.80, 'end' : 0.90}), # pale yellow-green
                                                   ('wild type', {'color' : '#dddddd',
                                                    'start' : 0.90, 'end' : 1.00})])
        return onco_types
    
    def random_color(self):
        '''Generate random colors
        '''
        colors = list(np.random.choice(range(256), size=3))
        return 'rgb(' + ','.join([str(color) for color in colors]) + ')'

    def set_height(self, axis_len):
        '''
            Adjust plot height
        '''
        height = axis_len * 50
        if height < 500:
            return 500
        return height
    
    def prep_all_coordinates(self, kinds=['MODERATE', 'HIGH', 'DEEP DEL', 'DEL', 'HIGH AMP', 'AMP',
                                          'INV', 'TRA', 'DUP', 'SV_DEL']):
            '''
                Prep coordinates for INDELs
            '''
            indels = {'gene' : [],
                      'sample_id' : []}
            for sample_id in self.patients:
                for gene in self.genes:
                    for attribute in self.sorted_complex_heatmap.loc[gene, sample_id].split(';'):
                        if attribute in kinds:
                            indels['gene'].append(gene)
                            indels['sample_id'].append(sample_id)
            indel_coodinates = pd.DataFrame(indels)
            return indel_coodinates
    
    def prep_snv_indel_coordinates(self, kind):
            '''
                Prep coordinates for INDELs
            '''
            indels = {'gene' : [],
                      'sample_id' : []}
            for sample_id in self.patients:
                for gene in self.genes:
                    for attribute in self.sorted_complex_heatmap.loc[gene, sample_id].split(';'):
                        if attribute in [kind]:
                            indels['gene'].append(gene)
                            indels['sample_id'].append(sample_id)
            indel_coodinates = pd.DataFrame(indels)
            return indel_coodinates
        
    def prep_cnvs(self):
        '''
            Prep coordinates for Amplifications or Deletions.
            This table will be printed as a heatmap
        '''
        cnvs = {}
        for sample_id in self.patients:
            cnvs[sample_id] = [1.0] * len(self.genes)
            for i,gene in enumerate(self.genes):
                for attribute in self.sorted_complex_heatmap.loc[gene, sample_id].split(';'):
                    if attribute in ['DEL','AMP','HIGH AMP','DEEP DEL']:
                        cnvs[sample_id][i] = self.onco_types[attribute]['start']
        cnv_heatmap = pd.DataFrame(cnvs, index=self.genes)
        return cnv_heatmap

    def prep_svs(self):
        '''
            Prep coordinates for 'INV', 'TRA', 'DUP', 'SV_DEL'.
            This table will be printed as a heatmap
        '''
        svs = {}
        if self.library == 'WGS':
            for sample_id in self.patients:
                svs[sample_id] = [1.0] * len(self.genes)
                for i,gene in enumerate(self.genes):
                    vars = self.sorted_complex_heatmap.loc[gene, sample_id].split(';')
                    if any([(var in ['INV', 'TRA', 'DUP', 'SV_DEL']) for var in vars]):
                        for attribute in vars:
                            if attribute in ['TRA']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                            elif attribute in ['INV']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                            elif attribute in ['SV_DEL']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                            elif attribute in ['DUP']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                    elif any([(var in ['HIGH']) for var in vars]):
                        for attribute in vars:
                            if attribute in ['HIGH']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                    elif any([(var in ['MODERATE']) for var in vars]):
                        for attribute in vars:
                            if attribute in ['MODERATE']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                    elif any([(var in ['HIGH AMP','DEEP DEL']) for var in vars]):
                        for attribute in vars:
                            if attribute in ['HIGH AMP','DEEP DEL']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
                    elif any([(var in ['DEL','AMP']) for var in vars]):
                        for attribute in vars:
                            if attribute in ['DEL','AMP']:
                                svs[sample_id][i] = self.onco_types[attribute]['start']
        sv_heatmap = pd.DataFrame(svs, index=self.genes)
        return sv_heatmap

    def prep_snv_indels(self):
        '''
            Prep coordinates for SNVs or INDELs.
            This table will be printed as a heatmap.
            Set to high if both moderate and high occur in one sample.
            Print color underneath if no SNV or INDEL is found because no clear color can be used.
        '''
        snv_indels = {}
        for sample_id in self.patients:
            snv_indels[sample_id] = [1.0] * len(self.genes)
            for i,gene in enumerate(self.genes):
                vars = self.sorted_complex_heatmap.loc[gene, sample_id].split(';')
                if any([(var in ['HIGH', 'MODERATE']) for var in vars]):
                    for attribute in vars:
                        if attribute in ['HIGH']:
                            snv_indels[sample_id][i] = self.onco_types[attribute]['start']
                        elif attribute in ['MODERATE']:
                            snv_indels[sample_id][i] = self.onco_types[attribute]['start']
                else:
                    for attribute in vars:
                        if attribute in ['DEL','AMP','HIGH AMP','DEEP DEL']:
                            snv_indels[sample_id][i] = self.onco_types[attribute]['start']
        snv_indel_heatmap = pd.DataFrame(snv_indels, index=self.genes)
        return snv_indel_heatmap

    def prep_meta_values(self):
        '''
            Prep values for hover.
        '''
        meta_values_dict = {}
        pd.set_option('display.max_rows', 100000)
        for sample_id in self.patients:
            meta_values_dict[sample_id] = []
            for gene in self.genes:
                cell_data = self.full_data[(self.full_data.gene == gene) &
                                        (self.full_data.sample_id == sample_id)]
                if not cell_data.empty:
                    if self.library == 'WGS':
                        meta_values_dict[sample_id].append(Make_meta(gene=gene,
                                                                     impact=cell_data.snv_indel.values[0],
                                                                     tier=cell_data.tier.values[0],
                                                                     sv=cell_data.sv.values[0],
                                                                     consequence=cell_data.consequence.values[0],
                                                                     log2_amp=cell_data.log2_amp.values[0],
                                                                     log2_del=cell_data.log2_del.values[0],
                                                                     HGVSp=cell_data.HGVSp.values[0],
                                                                     oncogene=int(cell_data.oncogene.values[0]),
                                                                     suppressor=int(cell_data.suppressor.values[0]),
                                                                     fusion=int(cell_data.fusion.values[0]))
                                                           )
                    else:
                        meta_values_dict[sample_id].append(Make_meta(gene=gene,
                                                                     impact=cell_data.snv_indel.values[0],
                                                                     tier=cell_data.tier.values[0],
                                                                     sv='',
                                                                     consequence=cell_data.consequence.values[0],
                                                                     log2_amp=cell_data.log2_amp.values[0],
                                                                     log2_del=cell_data.log2_del.values[0],
                                                                     HGVSp=cell_data.HGVSp.values[0],
                                                                     oncogene=int(cell_data.oncogene.values[0]),
                                                                     suppressor=int(cell_data.suppressor.values[0]),
                                                                     fusion=int(cell_data.fusion.values[0]))
                                                           )
                else:
                    meta_values_dict[sample_id].append(Make_meta())
        return meta_values_dict
    
    def get_colorscale(self, data, value):
        '''Find point after scaling from 0 to 1'''
        max_value = data.max().max()
        min_value = data.min().min()
        co_range = max_value - min_value
        dist_from_min = value - min_value
        return dist_from_min / co_range
    
    def make_color_range(self, data, call='1'):
        '''
        Generate a color scheme for the heatmap.
        MUST: be cropped to last color used or the heat
        plot will stretch colors to match ranges.
        '''
        onco_types = self.get_onco_types()
        new_onco_types = collections.OrderedDict([])
        first = True
        last_end = 0.0
        for values in onco_types.items():
            var = values[0] # ('AMP', {'color': '#f75f5f', 'start': 0.0, 'end': 0.1})
            if onco_types[var]['start'] in data.values or ((onco_types[var]['end'] == 1.0) and (1.0 in data.values)) :
                new_onco_types.update({var : onco_types[var]})
                if not first:
                    new_onco_types[var]['start'] = last_end
                last_end = new_onco_types[var]['end']
                first = False
        vars = [values[0] for values in new_onco_types.items()]
        variants = []
        for values in new_onco_types.items():
            var = values[0]
            variants.append([self.get_colorscale(data, new_onco_types[var]['start']), new_onco_types[var]['color']])
            variants.append([self.get_colorscale(data, new_onco_types[var]['end']), new_onco_types[var]['color']])
        return variants


    def get_kind_colors(self, kinds, category):
        '''
            Return a gradiant to start from if kinds are numeric.
            If variables are catagorical return colors from a palette.
            Colors for catagorical variables can be loaded from a json
        '''
        if type(list(kinds)[0]) == str:
            i = 0
            for kind in kinds:
                if not kind in self.kind_colors:
                    self.kind_colors[kind] = self.palettes[i]
                    i += 1
            self.palettes = [color for color in self.palettes if color not in self.kind_colors.values()]
            self.continuous = False
        else:
            self.range = ['white', self.dark_colors[0]]
            self.dark_colors = list(self.dark_colors[1:])
            self.continuous = True
        self.category_continuous[category] = self.continuous

    def record_kind_colors(self, kind_colors_filename):
        '''Write out colors for use in other plots'''
        if kind_colors_filename:
            kind_colors_json = json.dumps(self.kind_colors)
            with open(kind_colors_filename, 'w') as out:
                out.write(kind_colors_json)



def prep_vafs(data, sample_id):
    '''
        Return a column for each patient. Each row should be a tool
        (the count of calls for that tool).
        '''
    vaf_data = pd.DataFrame({sample_id : data.vaf.tolist()})
    return vaf_data


def prep_tool(data, sample_id, call_types = ['SNV', 'MNV']):
    '''
        Return dataframes with the rows ['tool', 'count', 'sample_id']
    '''
    data = data[(data.call_type.isin(call_types))].copy()
    tool_data = data.tool.value_counts().to_frame(name='count')
    tool_data['sample_id'] = [sample_id] * len(tool_data.index)
    tool_data = tool_data.reset_index()
    tool_data = tool_data.rename(columns={'index': 'tool'})
    return tool_data


def prep_sv(sv_bedpe_file, sv_bedpe_high_file, sample_id, library):
    '''
        Prep SV counts.
    '''
    if sv_bedpe_file == 'NA' or sv_bedpe_high_file == 'NA':
        if library == 'WGS':
            log.warning('sv_bedpe file. passing for sample ' + sample_id)
        return None
    try:
        all_count = pd.read_csv(sv_bedpe_file, comment='#',
                                sep='\t').shape[0]
    except pd.errors.EmptyDataError:
        all_count = 0
    try:
        high_count = pd.read_csv(sv_bedpe_high_file, comment='#',
                                 sep='\t').shape[0]
    except pd.errors.EmptyDataError:
        high_count = 0
    data = pd.DataFrame({'confidence' : ['HighConfidence', 'LowConfidence'],
                        'sample_id' : [sample_id, sample_id],
                        'call_type' : ['SV', 'SV'],
                        'count' : [high_count, (all_count - high_count)]
                        })
    return data


def prep_confidenceplots(data, sample_id,
                         bad_callers=['manta', 'strelka2_SNVs', 'svaba'],
                         call_type = 'INDEL'):
    '''
        The table columns will be
        ['confidence', 'count', 'sample_id']
        Each row should be
        the count for all High Confidence, Low confidence and NYGC rejected
    '''
    #call_types = ['SNV', 'MNV']
    #  =======================
    #  all calls
    #  =======================
    # exclude support callers to have similar counts to the sample reports
    #bad_callers = ['manta', 'strelka2_SNVs', 'svaba']
    if call_type == 'INDEL':
        call_types = ['INS', 'DEL']
    elif call_type == 'SNV':
        call_types = ['SNV', 'MNV']
    data = data[(~data.tool.isin(bad_callers))].copy()
    data = data[(data.call_type.isin(call_types))].copy()
    data_uniq = data[(data.uniq_call == True)].copy()
    confidence_data = data_uniq.confidence.value_counts().to_frame(name='count')
    confidence_data['sample_id'] = [sample_id] * len(confidence_data.index)
    confidence_data['call_type'] = call_type
    confidence_data = confidence_data.reset_index()
    confidence_data = confidence_data.rename(columns={'index': 'confidence'})
    mask = confidence_data['confidence'].isin(['NYGCfiltered'])
    confidence_data = confidence_data[~mask].copy()
    return confidence_data


def prep_substitutions(data, sample_id, substitutions):
    '''
        Prep for stacked barplot that shows SNVs by substition
        for each sample_id
    '''
    data_uniq = data[(data.uniq_call == True)].copy()
    sub_data = data_uniq.substitution.value_counts().to_frame(name=sample_id)
    sub_data.index.name = 'substitution'
    sub_data = sub_data.loc[sub_data.index.isin(substitutions)].copy()
    return sub_data

def prep_signatures(signatures, sample_id):
    '''
        Pre tables for mutSig table
    '''
    if signatures == 'NA':
        return None
    tumor = sample_id.split('--')[0]
    signatures_data = pd.read_csv(signatures, sep='\t')
    signatures_data = signatures_data.loc[:, (signatures_data != 0).any(axis=0)]
    signatures_data = signatures_data.round(2).transpose()
    signatures_data = signatures_data.reset_index()
    if tumor not in signatures_data.columns.tolist() or  \
            str(tumor) not in [str(ind) for ind in signatures_data.columns.tolist()]:
        tumor = sample_id
    signatures_data = signatures_data.rename(columns={tumor: 'contribution'})
    try:
        numeric_tumor = int(tumor)
        signatures_data = signatures_data.rename(columns={numeric_tumor: 'contribution'})
    except ValueError:
        pass
    signatures_data['contribution'] *= 100
    signatures_data['index'] = signatures_data['index'].str.replace('Signature.','signature ')
    signatures_data = signatures_data.rename(columns={'index': 'signature'})
    signatures_data['sample_id'] = [sample_id] * len(signatures_data.index)
    signatures_data = signatures_data.sort_values(by='signature', ascending=False) # actually plotted by sample_id so not needed
    return signatures_data


def prep_insert_size(insert_size, sample_id, sample_type):
    if insert_size == 'NA':
        print('WARNING: missing insert_size QC file. passing for sample ' + sample_id)
        return None
    else:
        insert_size_data = pd.read_csv(insert_size, sep = '\t', comment='#', skiprows=8)
        insert_size_data['All_Reads.fr_count'] = insert_size_data['All_Reads.fr_count'] / insert_size_data['All_Reads.fr_count'].sum()
        insert_size_data['sample_id'] = sample_id
        insert_size_data['sample_type'] = sample_type
        insert_size_data['median'] = pd.read_csv(insert_size, sep = '\t', comment='#', usecols=[0])['MEDIAN_INSERT_SIZE'].iloc[0]
        return insert_size_data
    

def prep_coverage(coverage, sample_id, sample_type, library):
    '''
        Prep results from GATK(formerly Picard) CollectWgsMetrics for WGS.
        Prep results from GATK(formerly Picard) HsMetrics for Exome.
    '''
    if coverage == 'NA':
        print('WARNING: missing coverage QC file. passing for sample ' + sample_id)
#        mean_coverage = pd.DataFrame({'mean_cov':[0], 'sample_id':sample_id, 'sample_type': sample_type})
        return None
    elif library == 'WGS':
        coverage_data = pd.read_csv(coverage, sep='\t', usecols=[1],comment='#')
        mean_coverage = pd.DataFrame({'mean_cov':coverage_data.iloc[0],
                                         'sample_id':sample_id,
                                         'sample_type': sample_type})
        return mean_coverage
    elif library == 'Exome':
        coverage_data = pd.read_csv(coverage, sep='\t', usecols=[22],comment='#')
        mean_coverage = pd.DataFrame({'mean_cov':coverage_data.iloc[0], 'sample_id':sample_id, 'sample_type': sample_type})
        return mean_coverage

def prep_quality(quality, sample_id, sample_type):
    if quality == 'NA':
        print('WARNING: missing base quality QC file. passing for sample ' + sample_id)
        return None
    else:
        quality_data = pd.read_csv(quality, sep = '\t', comment='#')
        quality_data['sample_id'] = sample_id
        quality_data['sample_type'] = sample_type
        return quality_data

def prep_concordance(concordance_file, sample_list):
    '''
        Prep *_*_concordance_matrix.tab
    '''
    if concordance_file == 'NA':
        print('WARNING: missing concordance QC file. passing for project')
        return None
    else:
        data = pd.read_csv(concordance_file, sep='\t')
        data.columns = [str(col) for col in data.columns]
        data = data.rename(columns={ data.columns[0]: 'first_sample' })
        data['first_sample'] = [str(val) for val in data['first_sample'].tolist()]
        data = pd.melt(data, id_vars=['first_sample'], value_vars=data.columns.tolist()[1:],
                       var_name='second_sample', value_name='concordance')
        data = data[data['first_sample'].isin(sample_list)]
        data = data[data['second_sample'].isin(sample_list)]
        return data


def find_header(flagstat):
    ''' Find lines that start after the GATK INFO log is done'''
    with open(flagstat) as flag:
        n=0
        for line in flag:
            n += 1
            if 'Tool returned:' in line:
                return n
    with open(flagstat) as flag:
        n=0
        for line in flag:
            if 'total' in line:
                return n
            n += 1


def prep_flagstat(flagstat, sample_id):
    if flagstat == 'NA':
        log.warning('missing flagstat QC file. passing for sample ' + sample_id)
        return None
    else:
        n = find_header(flagstat)
        flagstat_data = pd.read_csv(flagstat,sep = " ", usecols=[0,1],skiprows=n, header=None,
                                    names= ['flagstat','value'])
        if not flagstat_data['value'][2] == 'duplicates' \
                or not flagstat_data['value'][3] == 'mapped' \
                or not flagstat_data['value'][10] == 'with' \
                or not flagstat_data['value'][11] == 'with':
            log.error('Flagstat order not recognized')
            sys.exit(1)
        flagstat_data['value'] = ['in_total', 'QC', 'duplicates', 'mapped', 'paired', 'read1', 'read2',
                                     'properly_paired', 'with_itself_and_mate_mapped', 'singletons', 'mate_diff_chr', 'mate_diff_chr_mapq_5']
        total = flagstat_data.loc[flagstat_data['value'] == 'in_total', 'flagstat'].values[0]
        duplicates = flagstat_data.loc[flagstat_data['value'] == 'duplicates', 'flagstat'].values[0]
        mate_diff_chr = flagstat_data.loc[flagstat_data['value'] == 'mate_diff_chr', 'flagstat'].values[0]
        paired = flagstat_data.loc[flagstat_data['value'] == 'properly_paired', 'flagstat'].values[0]
        not_paired = total - paired
        singletons = flagstat_data.loc[flagstat_data['value'] == 'singletons', 'flagstat'].values[0]
        mapped = flagstat_data.loc[flagstat_data['value'] == 'mapped', 'flagstat'].values[0]
        unmapped = total - mapped
        output = pd.DataFrame([
                               ['duplicates', (duplicates/float(total)) * 100.0],
                               ['mate_diff_chr', (mate_diff_chr/float(total)) * 100.0],
                               ['not_paired', (not_paired/float(total)) * 100.0],
                               ['singletons', (singletons/float(total)) * 100.0],
                               ['unmapped', (unmapped/float(total)) * 100.0]
                           ])
        output.columns = ['flagstat','value']
        output['sample_ids'] = sample_id
        return output
    

def prep_mantis(mantis, sample_id):
    '''
        Prep MSI status info. Use final mantis file with adjusted threshold.
    '''
    if mantis == 'NA':
        return None
    mantis_data = pd.read_csv(mantis, sep='\t')
    if mantis_data.empty:
        mantis_data = pd.DataFrame({
                'MSI_Status' : ['Unknown'],
                'MSI_Score' : [np.nan],
                'Threshold' : [0.4],
                'filler' : [1]
            })
    elif not mantis_data.empty:
        mantis_data = pd.DataFrame(mantis_data.iloc[0])
        mantis_data = mantis_data.T
        mantis_data['sample_id'] = sample_id
        #set all values to 1, only differentiate by color
        mantis_data['filler'] = 1 
    return mantis_data

def prep_autocorr(autocorr, sample_id, sample_type, library):
    '''
        Get Autocorrelation value for a sample_id. Autocorrelation is only calculated for WGS.
    '''
    if library == 'Exome':
        return None
    elif autocorr == 'NA':
        print('WARNING: missing autocorrelation QC file. passing for sample ' + sample_id)
        return None
    else:
        autocorr_data = pd.read_csv(autocorr, sep='\t', header=None)
        return pd.DataFrame({'autocorrelation':[autocorr_data.iloc[0,0]], 'sample_id':sample_id, 'sample_type':sample_type})
    
def prep_contamination(contamination, tumor, normal, sample_id):
    '''Prep results from conpair contamination results. Will also process GATK results
        if that is the format of the file (the first column will be named "level").
        GATK output is described as:
        "The resulting table provides the fraction contamination, one line per sample, e.g. SampleID--TAB--Contamination. The file has no header."
        Although there is a header in the file
    '''
    if contamination == 'NA':
        print('WARNING: missing contamination QC file. passing for sample ' + sample_id)
        return None
    else:
        contamination_data = pd.read_csv(contamination, sep='\t')
        if contamination_data.columns[0] == 'level':
            t_contamination = contamination_data.contamination.values[0] * 100
            n_contamination = np.nan
        else:
            contamination_data = pd.read_csv(contamination, sep=':', header=None)
            t_contamination = float(contamination_data.iloc[1,1].strip().replace('%', ''))
            n_contamination = float(contamination_data.iloc[0,1].strip().replace('%', ''))
        data = pd.DataFrame({'sample_id': [tumor, normal],
                            'contamination' : [t_contamination, n_contamination],
                            'sample_type' : ['tumor', 'normal']})
        return data

def prep_resources(align, calling, annot):
    '''
        Prep list of software with version info for a table in the appendix.
    '''
    resources = pd.concat([pd.DataFrame(align),pd.DataFrame(calling),pd.DataFrame(annot)])
    resources = resources.loc[resources['Version'] != False]
    resources.drop_duplicates(inplace = True)
    return resources

