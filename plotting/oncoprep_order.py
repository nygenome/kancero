import pandas as pd
import numpy as np
import operator
import itertools
import seaborn as sns
import pysam
pd.set_option('display.max_columns', 500)


def order_by_common_genes(complex_heatmap, group=False):
    '''
        Order genes by count of patients with variants per gene.
    '''
    tmp_heatmap = complex_heatmap.copy()
    sample_ids = list(tmp_heatmap.columns)
    genes = list(tmp_heatmap.index)
    tmp_heatmap['gene_count'] = 0
    common_genes = {}
    for gene in genes:
        common_genes[gene] = 0
        for sample_id in sample_ids:
            alt_list = tmp_heatmap.loc[gene, sample_id].split(';')
            current_group = alt_list[0]
            variant_counts = len(alt_list) - 1
            if not group or current_group == group:
                if (variant_counts) > 0:
                    tmp_heatmap.loc[gene, 'gene_count'] += 1
                    common_genes[gene] += 1
#                if (variant_counts) > 0:
#                    if 'HIGH' in alt_list:
#                        tmp_heatmap.loc[gene, 'gene_count'] += 1000
#                        common_genes[gene] += 1000
#                    if 'MODERATE' in alt_list:
#                        tmp_heatmap.loc[gene, 'gene_count'] += 100
#                        common_genes[gene] += 100
#                    if 'DEL' in alt_list:
#                        tmp_heatmap.loc[gene, 'gene_count'] += 10
#                        common_genes[gene] += 10
#                    if 'AMP' in alt_list:
#                        tmp_heatmap.loc[gene, 'gene_count'] += 1
#                        common_genes[gene] += 1
    # order by most occurances in patients
    ordered_common_genes_list = sorted(common_genes.items(),
                                       key=operator.itemgetter(1), reverse=True)
    ordered_common_genes_list = [gene_num[0] for gene_num in ordered_common_genes_list]
    return ordered_common_genes_list


def binary_sort_patients(complex_heatmap, sample_groups, gene_order, group_uniq=False):
    '''
        Sort by patients by number of genes varied in greatest number of patients.
    '''
    sample_ids = list(complex_heatmap.columns)
    if not group_uniq:
        group_uniq = sample_groups.keys()
    binary_preps = {}
    large_vars = set(['DEL', 'AMP'])
    for sample_id in sample_ids:
        binary_prep = ''
        for gene in gene_order:
            current_group = complex_heatmap.loc[gene, sample_id].split(';')[0]
            vars = complex_heatmap.loc[gene, sample_id].split(';')[1:]
            tumor_mutateds = ['0'] * 3
            # check for double hits
            if len(vars) > 1:
                tumor_mutateds[0] = '1'
            # check for large variants
            elif len(set(vars).intersection(large_vars)) > 0:
                tumor_mutateds[1] = '1'
            # check for any single hit small var
            elif len(vars) == 1:
                tumor_mutateds[2] = '1'
            binary_prep += ''.join(tumor_mutateds)
#            for var in ['HIGH', 'MODERATE', 'DEL', 'AMP']:
#                tumor_mutated = 0
#                if var in vars:
#                    tumor_mutated = 1
#                binary_prep += str(tumor_mutated)
        binary_preps[sample_id] = int(binary_prep, 2)
    sorted_sample_ids = []
    for group in group_uniq:
        current_sample_ids = sample_groups[group]
        sorted_sample_ids += [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                   key=operator.itemgetter(1),
                                                                   reverse=True) if sample_id[0] in current_sample_ids]
    return sorted_sample_ids

#def binary_sort_patients(complex_heatmap, sample_groups, gene_order, group_uniq=False):
#    '''
#        Sort by patients by number of genes varied in greatest number of patients.
#    '''
#    sample_ids = list(complex_heatmap.columns)
#    if not group_uniq:
#        group_uniq = sample_groups.keys()
#    binary_preps = {}
#    for sample_id in sample_ids:
#        binary_prep = ''
#        for gene in gene_order:
#            tumor_mutated = 0
#            alt_list = complex_heatmap.loc[gene, sample_id].split(';')
#            current_group = alt_list[0]
#            variant_counts = len(complex_heatmap.loc[gene, sample_id].split(';')) - 1
#            if variant_counts > 0:
#                #tumor_mutated = 1
#                if 'HIGH' in alt_list:
#                    tumor_mutated += 1000
#                if 'MODERATE' in alt_list:
#                    tumor_mutated += 100
#                if 'DEL' in alt_list:
#                    tumor_mutated += 10
#                if 'AMP' in alt_list:
#                    tumor_mutated += 1
#            binary_prep += str(tumor_mutated).zfill(4)
#        binary_preps[sample_id] = int(binary_prep, 2)
#    sorted_sample_ids = []
#    for group in group_uniq:
#        current_sample_ids = sample_groups[group]
#        sorted_sample_ids += [sample_id[0] for sample_id in sorted(binary_preps.items(),
#                                                                   key=operator.itemgetter(1),
#                                                                   reverse=True) if sample_id[0] in current_sample_ids]
#    return sorted_sample_ids


def order_data(complex_heatmap, sample_groups, group_uniq, group=False):
    # order data
    gene_order = order_by_common_genes(complex_heatmap, group=group)
    patient_order = binary_sort_patients(complex_heatmap, sample_groups,
                                         gene_order, group_uniq=group_uniq)
    print('patient_order', patient_order)
    print('sample_groups', sample_groups)
    complex_heatmap = complex_heatmap.reindex(gene_order)
    if group:
        for group in sample_groups:
            patient_order_group = [patient for patient in patient_order if patient in sample_groups[group]]
            complex_heatmap = complex_heatmap[patient_order_group]
            # write out dataframe for onco plot
            yield complex_heatmap, group
    else:
        complex_heatmap = complex_heatmap[patient_order]
        # write out dataframe for onco plot
        yield complex_heatmap, group


def remove_group(file):
    return ';'.join(file.split(';')[1:])




