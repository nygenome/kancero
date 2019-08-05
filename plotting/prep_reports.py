import os
import sys
import pandas as pd
import numpy as np
import pysam
import oncoprep_order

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
                        'variant_effect' : variant_effects,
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
        print(data.head())
        main_class_types = data[main_class].unique()
    else:
        main_class = 'Tumor'
        main_class_types = ['Tumor']
        data = pd.DataFrame({'pair_name' : sample_ids,
                            'maf' : mafs,
                            'default' : ['Tumor'] * len(sample_ids)},
                            columns=['pair_name', 'default'])

    print(data)
    return data, main_class, main_class_types
    
    
def prep_sample_group(data, main_class):
    '''
        make dictionary of groups and the samples included in them
    '''
    sample_groups = {}
    for row in data.iterrows():
        try:
            sample_groups[row[1][main_class]].append(row[1].pair_name)
        except KeyError:
            sample_groups[row[1][main_class]] = [row[1].pair_name]
    return sample_groups



def prep_onco(mafs, groups, sample_groups, sample_ids, group=False):
    '''
        Select and order data for oncoplot.
    '''
    group_uniq = list(set(groups))
    complex_heatmap = oncoprep_order.make_heatmap(mafs, groups, sample_ids)
    complex_heatmaps = []
#    print(sample_groups)
    for complex_heatmap, group in oncoprep_order.order_data(complex_heatmap,
                                                            sample_groups,
                                                            group_uniq,
                                                            group=group):
        complex_heatmaps.append(complex_heatmap)
    return complex_heatmaps


def prep_vafs(data, sample_id):
    '''
        Return a column for each patient. Each row should be a tool
        (the count of calls for that tool).
        '''
    vaf_data = pd.DataFrame({sample_id : data.vaf.to_list()})
    return vaf_data


def prep_tool(data, sample_id, call_types = ['SNV', 'MNV']):
    '''
        Return a column for each patient. Each row should be a tool
        (the count of calls for that tool).
        '''
    data = data[(data.call_type.isin(call_types))].copy()
    tool_data = data.tool.value_counts().to_frame(name='count')
    tool_data['sample_id'] = [sample_id] * len(tool_data.index)
    tool_data = tool_data.reset_index()
    tool_data = tool_data.rename(columns={'index': 'tool'})
    return tool_data



def prep_confidenceplots(data, sample_id,
                         bad_callers=['manta', 'strelka2_SNVs', 'svaba'],
                         call_types = ['SNV', 'MNV']):
    '''
        Return a column for each patient. The table columns will be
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
    data = data[(~data.tool.isin(bad_callers))].copy()
    data = data[(data.call_type.isin(call_types))].copy()
    data_uniq = data[(data.uniq_call == True)].copy()
    confidence_data = data_uniq.confidence.value_counts().to_frame(name='count')
    confidence_data['sample_id'] = [sample_id] * len(confidence_data.index)
    confidence_data = confidence_data.reset_index()
    confidence_data = confidence_data.rename(columns={'index': 'confidence'})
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

def prep_signatures(signatures):
    '''
        Pre tables for mutSig table
    '''
    signatures_data = pd.read_csv(signatures, sep='\t')
    signatures_data = signatures_data.loc[:, (signatures_data != 0).any(axis=0)]
    signatures_data = signatures_data.round(2).transpose()
    signatures_data = signatures_data.reset_index()
    signatures_data['index'] = signatures_data['index'].str.replace('Signature.','')
    signatures_data.set_index('index', inplace=True)
    return signatures_data.sort_values(by=signatures_data.columns[0], ascending=False)

def prep_insert_size(insert_size, sample_id):
    insert_size_data = pd.read_csv(insert_size, sep = '\t', comment='#', skiprows=8, index_col=0)
    insert_size_data.columns = [sample_id]
    insert_size_data[sample_id] = insert_size_data[sample_id] / insert_size_data[sample_id].sum()
    return insert_size_data

def prep_coverage(coverage_tumor, coverage_normal, sample_id):
    coverage_data = pd.read_csv(coverage_tumor, sep='\t', usecols=[2])
    mean_coverage = coverage_data.iloc[0]
    coverage_data = pd.read_csv(coverage_normal, sep='\t', usecols=[2])
    mean_coverage = mean_coverage.append(coverage_data.iloc[0])
    mean_coverage = mean_coverage.rename(sample_id)
    print(mean_coverage)
    return mean_coverage
    

def prep_quality(quality, sample_id):
    quality_data = pd.read_csv(quality, sep = '\t', comment='#', index_col=0)
    quality_data.columns = [sample_id]
    return quality_data

def prep_flagstat(flagstat, sample_id):
    flagstat_data = pd.read_csv(flagstat,sep = " ", usecols=[0], index_col=False, squeeze=True)
    
    output = pd.DataFrame([
        flagstat_data[2]/flagstat_data[0],
        (flagstat_data[10] + flagstat_data[11]) / flagstat_data[0],
        (flagstat_data[0] - flagstat_data[7]) / flagstat_data[0],
        flagstat_data[9] / flagstat_data[0],
        (flagstat_data[0] - flagstat_data[3]) / flagstat_data[0]
    ])
    output.columns = [sample_id]
    output.index = ['duplicates','mate_diff_chr','not_paired','singletons','unmapped']
    return output


