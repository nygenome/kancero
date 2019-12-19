import os
import sys
import pandas as pd
import numpy as np
import pysam
import oncoprep_order
from collections import defaultdict
import collections
import logging as log

import plotly.offline as po
import plotly.graph_objects as go
import plotly.express as px
from plotly import tools
import colorlover as cl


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
        csq_dicts = supplemental_vcf.get_csqs(record,
                                              supplemental_vcf.csq_columns,
                                              vcf_backup=supplemental_vcf.vcf_backup)
        cgc_dicts = supplemental_vcf.get_csqs(record,
                                              supplemental_vcf.cgc_columns,
                                              source='CancerGeneCensus',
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
        fathmm_somatic = csq_dicts[i]['FATHMM_SOMATIC']
        fathmm_class = fathmm_somatic.split('(')[0]
        try:
            fathmm_pred = float(fathmm_somatic.split('(')[-1].split(')')[0])
        except ValueError:
            fathmm_pred = 1000
        tier = cgc_dicts[i]['Tier']
        polyphen = csq_dicts[i]['PolyPhen']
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
        hallmark = cgc_dicts[i]['Hallmark']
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


def prep_meta(meta_file, sample_ids, mafs, main_row=1):
    '''
        make table of all groups for a samples.
        take first column as the main group to sort on.
    '''
    if meta_file:
        data = pd.read_csv(meta_file)
        main_class = data.columns[main_row] # take first group as main type
        data_maf = pd.DataFrame({'pair_name' : sample_ids,
                                'maf' : mafs})
        data = data.join(data_maf.set_index('pair_name'), on='pair_name')
        data.index = data.pair_name.to_list() # useful for quick lookup
        main_class_types = data[main_class].unique()
    else:
        main_class = 'default'
        main_class_types = ['Tumor']
        data = pd.DataFrame({'pair_name' : sample_ids,
                            'maf' : mafs,
                            'default' : ['Tumor'] * len(sample_ids)})
        data = data.set_index(pd.Index(sample_ids)) # useful for quick lookup
    data = data[pd.notna(data['maf'])].copy()
    return data, main_class, main_class_types
    
    
def prep_sample_group(data, main_class, sample_ids):
    '''
        make dictionary of groups and the samples included in them
        make dictionary for main class
        {'brain' : [sample1, sample2], 'lung' : [sample3, sample5]}
    '''
    sample_groups = {}
    for row in data.iterrows():
        if row[1].pair_name in sample_ids:
            try:
                sample_groups[row[1][main_class]].append(row[1].pair_name)
            except KeyError:
                sample_groups[row[1][main_class]] = [row[1].pair_name]
    return sample_groups


class Onco():
    '''
        Preps and sorts a heatmap.
    '''
    
    def __init__(self, meta, sample_ids, rows, main_class=None):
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
        self.main_class = main_class
        self.meta = meta
        self.rows = rows
        self.sample_ids = sample_ids
        self.heat_maps = []
        self.full_list = []
        self.heat_maps_cgc = []
        self.full_list_cgc = []

    def add_sample(self, data, cnv_file, sample_id, supplemental_vcf):
        '''
            grab input values for SNV and CNV
            supplemental_vcf is an object that can be used to lookup the CGC
            annotations including "Role in Cancer"
        '''
        self.supplemental_vcf = supplemental_vcf
        onco_snv_indel_data = self.prep_onco_snv_indel(data)
        onco_cnv_data = self.prep_annotated_cnv(cnv_file)
        self.join_onco(onco_snv_indel_data, onco_cnv_data, sample_id, cgc=True)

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
        results = [attribute for attribute in [row.snv_indel, row.cnv] if isinstance(attribute, str)]
        return ';'.join(results)
    
    def join_role(self, row, key):
        if isinstance(row[key + '_cnv'], float):
            return row[key + '_cnv']
        else:
            return row[key + '_snv_indel']
    
    def join_tier(self, row):
        if isinstance(row.tier_cnv, str):
            return row.tier_cnv
        else:
            return row.tier_snv_indel

    def join_onco(self, onco_snv_indel_data, onco_cnv_data, sample_id, cgc=False):
        '''
            Add the current class for the main class to the heat map.
            If non is provided just add tumor.
            
        '''
        onco_cnv_data = onco_cnv_data.rename(columns={'tier': 'tier_cnv'})
        onco_cnv_data = onco_cnv_data.rename(columns={'fusion': 'fusion_cnv'})
        onco_cnv_data = onco_cnv_data.rename(columns={'suppressor': 'suppressor_cnv'})
        onco_cnv_data = onco_cnv_data.rename(columns={'oncogene': 'oncogene_cnv'})
        onco_snv_indel_data = onco_snv_indel_data.rename(columns={'tier': 'tier_snv_indel'})
        onco_snv_indel_data = onco_snv_indel_data.rename(columns={'fusion': 'fusion_snv_indel'})
        onco_snv_indel_data = onco_snv_indel_data.rename(columns={'suppressor': 'suppressor_snv_indel'})
        onco_snv_indel_data = onco_snv_indel_data.rename(columns={'oncogene': 'oncogene_snv_indel'})
        data = pd.concat([onco_snv_indel_data, onco_cnv_data],
                         axis=1, sort=False)
        data['tier'] = data.apply(lambda row: self.join_tier(row),axis=1)
        for key in ['suppressor', 'oncogene', 'fusion']:
            data[key] = data.apply(lambda row: self.join_role(row, key),axis=1)
        data = data.reset_index()
        data = data.rename(columns={'index': 'gene'})
        data['heat_map'] = data.apply(lambda row: self.join_row(row), axis=1)
        data['sample_id'] = sample_id
        if cgc:
            data_cgc = data[data.tier.isin(['1'])].copy()
            self.heat_maps_cgc.append(pd.DataFrame({sample_id : data_cgc.heat_map.to_list()},
                                                   index=data_cgc.gene))
            self.full_list_cgc.append(data_cgc)
            #append gene function to gene here
        self.heat_maps.append(pd.DataFrame({sample_id : data.heat_map.to_list()},
                                           index=data.gene))
        self.full_list.append(data)

    def join_samples(self, full_list):
        '''
            Make a table for quick lookup for hover annotations
        '''
        full_data = pd.concat(full_list,
                                   axis=0, sort=False)
        full_data.index = full_data.gene.to_list() # useful for quick lookup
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

    def get_genes(self, row, field='Cancer_census'):
        '''
            Retrieve from inconsistantly annotated fields.
        '''
        if field in row['info']:
            return row['info'].split(field + '=')[1].split(';')[0].split(',')
        return []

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
        tiers = {}
        tsgs = {}
        fusions = {}
        oncogenes = {}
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
        cnv_data['Cancer_census'] = cnv_data.apply(lambda row: self.get_genes(row), axis=1)
        for row in cnv_data.iterrows():
            if row[1].kind in ['AMP', 'DEL','HIGH AMP', 'DEEP DEL']:
                for gene in row[1].Cancer_census:
                    tiers[gene.split('|')[0]] = gene.split('|')[1]
                    types[gene.split('|')[0]] = row[1].kind
                    self.supplemental_vcf.lookup_role_in_cancer(gene.split('|')[0]) # lookup in CGC table
                    tsgs[gene.split('|')[0]] = self.supplemental_vcf.tsg
                    fusions[gene.split('|')[0]] = self.supplemental_vcf.fusion
                    oncogenes[gene.split('|')[0]] = self.supplemental_vcf.oncogene
                    if row[1].kind == 'AMP' or row[1].kind == 'HIGH AMP':
                        log2_amps[gene.split('|')[0]] = str(round(row[1].log2, 2))
                        log2_dels[gene.split('|')[0]] = np.nan
                    elif row[1].kind == 'DEL' or row[1].kind == 'DEEP DEL':
                        log2_dels[gene.split('|')[0]] = str(round(row[1].log2, 2))
                        log2_amps[gene.split('|')[0]] = np.nan
        genes = types.keys()
        tsg_list = [tsgs[gene] for gene in genes]
        fusion_list = [fusions[gene] for gene in genes]
        oncogene_list = [oncogenes[gene] for gene in genes]
        type_list = [types[gene] for gene in genes]
        tier_list = [tiers[gene].replace('Tier','') for gene in genes]
        log2_amps_list = [log2_amps[gene] for gene in genes]
        log2_dels_list = [log2_dels[gene] for gene in genes]
        onco_cnv_data = pd.DataFrame({'cnv' : type_list,
                                     'tier': tier_list,
                                     'log2_del': log2_dels_list,
                                     'log2_amp': log2_amps_list,
                                     'suppressor' : tsg_list,
                                     'oncogene' : oncogene_list,
                                     'fusion' : fusion_list
                                     }, index=genes)
        return onco_cnv_data

    def prep_onco_snv_indel(self, data):
        '''
            Prep a column with "HIGH" or "MODERATE" for each
            gene. Default to the HIGH if both occur.
        '''
        impacts = {}
        tiers = {}
        consequences = {}
        HGVSps = {}
        tsgs = {}
        fusions = {}
        oncogenes = {}
        # should split consequence by &
        for row in data.iterrows():
            if row[1].consequence not in self.silent_consequences and row[1].impact in ['MODERATE', 'HIGH']:
                tiers[row[1].gene] = row[1].tier
                self.supplemental_vcf.lookup_role_in_cancer(row[1].gene) # lookup in CGC table
                tsgs[row[1].gene] = self.supplemental_vcf.tsg
                fusions[row[1].gene] = self.supplemental_vcf.fusion
                oncogenes[row[1].gene] = self.supplemental_vcf.oncogene
                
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
        tsg_list = [tsgs[gene] for gene in genes]
        fusion_list = [fusions[gene] for gene in genes]
        oncogene_list = [oncogenes[gene] for gene in genes]
        impact_list = [impacts[gene] for gene in genes]
        tier_list = [tiers[gene] for gene in genes]
        consequence_list = [consequences[gene] for gene in genes]
        HGVSp_list = [HGVSps[gene] for gene in genes]
        onco_snv_indel_data = pd.DataFrame({'snv_indel' : impact_list,
                                           'tier': tier_list,
                                           'consequence' : consequence_list,
                                           'HGVSp': HGVSp_list,
                                           'suppressor' : tsg_list,
                                           'fusion' : fusion_list,
                                           'oncogene' : oncogene_list
                                           }, index=genes)
        return onco_snv_indel_data

    def filter_cnv(self, row, columns):
        '''Return only lines with small variants'''
        for sample_id in columns:
            for var in row[sample_id].split(';'):
                if var in ['MODERATE', 'HIGH']:
                    return True
        return False

    def prep_onco(self, heat_map):
        '''
            Select and order and filter data for oncoplot.
            Returns the rows intended to be in the final plot.
        '''
        self.sample_groups = prep_sample_group(self.meta,
                                               self.main_class,
                                               self.sample_ids)
        group_uniq = list(set(self.sample_groups.keys()))
        complex_heatmaps = []
        columns = list(heat_map.columns)
        heat_map = heat_map[heat_map.apply(lambda row: self.filter_cnv(row, columns), axis=1)]
        # no group sort yet
        for complex_heatmap, group in oncoprep_order.order_data(heat_map,
                                                                self.sample_groups,
                                                                group_uniq,
                                                                rows=self.rows,
                                                                group=False):
            complex_heatmaps.append(complex_heatmap)
        sorted_complex_heatmap = pd.concat(complex_heatmaps,
                                           axis=1, sort=False)
        return sorted_complex_heatmap


class Make_meta(object):
    
    
    def __init__(self, impact='', tier='',
                 consequence='',
                 HGVSp='', log2_amp='', log2_del='',
                 oncogene=0.0, suppressor=0.0, fusion=0.0):
        '''
            Make an object to describe each variant in the oncoplot table.
            ['Tier', 'Hallmark', 'Somatic', 'Germline', 'Tumour Types(Somatic)', 'Tumour Types(Germline)', 'Cancer Syndrome', 'Tissue Type', 'Molecular Genetics', 'Role in Cancer', 'Mutation Types']
            ['Gene', 'BIOTYPE', 'CLN_CLINICAL_SIGNIFICANCE', 'Consequence', 'CosmicCoding', 'CosmicCoding_AA', 'CosmicNonCoding', 'Existing_variation', 'AF_1000G', 'GnomadExomes_AF', 'GnomadGenomes_AF', 'HGVSc', 'HGVSp', 'IMPACT', 'NEAREST', 'PolyPhen', 'FATHMM', 'FATHMM_SOMATIC', 'SIFT', 'SYMBOL', 'SYMBOL_SOURCE']
        '''
        self.oncogene = oncogene
        self.suppressor = suppressor
        self.fusion = fusion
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
                 cgc=False):
        self.main_class = main_class
        self.meta = meta.drop(['maf'], axis=1)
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
        self.onco_types = collections.OrderedDict([('AMP', {'color' : '#f75f5f',
                                                    'start' : 0.00, 'end' : 0.10}),#light red
                                                   ('DEL', {'color' : '#6e93e6',
                                                    'start' : 0.10, 'end' : 0.20}),#light blue
                                                   ('MODIFIER', {'color' : '#05E5D1',
                                                    'start' : 0.20, 'end' : 0.30}),#aqua
                                                   ('MODERATE IMPACT' , {'color' : '#008b00',
                                                    'start' : 0.3, 'end' : 0.40}),#dark green
                                                   ('HIGH AMP', {'color' : '#aa1b1b',
                                                    'start' : 0.40, 'end' : 0.50}),#dark red
                                                   ('HIGH IMPACT', {'color' : 'black',
                                                    'start' : 0.50, 'end' : 0.60}),#black
                                                    ('DEEP DEL', {'color' : '#31487b',
                                                    'start' : 0.60, 'end' : 0.70}),#dark blue
                                                    ('non-coding', {'color' : '#707B7C',
                                                    'start' : 0.70, 'end' : 0.80}),# grey
                                                    ('germ line', {'color' : '#DAF7A6',
                                                    'start' : 0.80, 'end' : 0.90}), # pale yellow-green
                                                    ('wild type', {'color' : '#dddddd',
                                                    'start' : 0.90, 'end' : 1.00})])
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
        self.cnv_heatmap = self.prep_cnvs()
        self.meta_values = self.prep_meta_values()
        self.meta_data = pd.DataFrame(self.meta_values, index=self.genes)
        self.patient_meta_data = self.meta.drop(['pair_name'], axis=1)
        self.dark_colors = (['#333366', '#990033', '#FF9900'] + cl.scales['5']['qual']['Set1'] + cl.scales['5']['qual']['Dark2'] ) + [self.random_color() for x in range(500)]
        self.palettes = (cl.scales['5']['qual']['Set2'] + cl.scales['5']['qual']['Accent'] + cl.scales['12']['qual']['Paired'] ) + [self.random_color() for x in range(500)]
        self.category_continuous = {}
    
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
                    meta_values_dict[sample_id].append(Make_meta(impact=cell_data.snv_indel.values[0],
                                                                 tier=cell_data.tier.values[0],
                                                                 consequence=cell_data.consequence.values[0],
                                                                 log2_amp=cell_data.log2_amp.values[0],
                                                                 log2_del=cell_data.log2_del.values[0],
                                                                 HGVSp=cell_data.HGVSp.values[0],
                                                                 oncogene=cell_data.oncogene.values[0],
                                                                 suppressor=cell_data.suppressor.values[0],
                                                                 fusion=cell_data.fusion.values[0])
                                                       )
                else:
                    meta_values_dict[sample_id].append(Make_meta())
        return meta_values_dict

                                                             
    def make_color_range(self, data):
        '''
        Generate a color scheme for the heatmap.
        MUST: be cropped to last color used or the heat
        plot will stretch colors to match ranges.
        '''
        max_val = data.max().max()
        min_val = data.min().min()
        variants = []
        startends = []
        colors = []
        for var in self.onco_types:
            if self.onco_types[var]['start'] <= max_val and self.onco_types[var]['start'] >= min_val:
                startends.append(self.onco_types[var]['start'] - min_val)
                startends.append(self.onco_types[var]['end'] - min_val)
                colors.append(self.onco_types[var]['color'])
                colors.append(self.onco_types[var]['color'])
        for i in range(len(startends)):
            variants.append([startends[i] * len(self.onco_types)/(len(startends)/2), colors[i]])
        return variants


    def get_kind_colors(self, kinds, category):
        '''
            Return a gradiant to start from if kinds are numeric.
            If variables are catagorical return colors from a palette.
        '''
        if type(list(kinds)[0]) == str:
            self.kind_colors = {kind : self.palettes[num] for num, kind in enumerate(kinds)}
            self.palettes = [color for color in self.palettes if color not in self.kind_colors.values()]
            self.continuous = False
        else:
            self.range = ['white', self.dark_colors[0]]
            self.dark_colors = list(self.dark_colors[1:])
            self.continuous = True
        self.category_continuous[category] = self.continuous



def prep_vafs(data, sample_id):
    '''
        Return a column for each patient. Each row should be a tool
        (the count of calls for that tool).
        '''
    vaf_data = pd.DataFrame({sample_id : data.vaf.to_list()})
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
    all_count = pd.read_csv(sv_bedpe_file, comment='#',
                            sep='\t').shape[0]
    high_count = pd.read_csv(sv_bedpe_high_file, comment='#',
                             sep='\t').shape[0]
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
    tumor = sample_id.split('--')[0]
    signatures_data = pd.read_csv(signatures, sep='\t')
    signatures_data = signatures_data.loc[:, (signatures_data != 0).any(axis=0)]
    signatures_data = signatures_data.round(2).transpose()
    signatures_data = signatures_data.reset_index()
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
        data = data.rename(columns={ data.columns[0]: 'first_sample' })
        data = pd.melt(data, id_vars=['first_sample'], value_vars=data.columns.to_list()[1:],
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
    mantis_data = pd.read_csv(mantis, sep='\t')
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
    resources = pd.concat([pd.DataFrame(align),pd.DataFrame(calling),pd.DataFrame(annot)])
    resources = resources.loc[resources['Version'] != False]
    resources.drop_duplicates(inplace = True)
    #print(resources)
    return resources

