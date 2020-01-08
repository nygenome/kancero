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
    sample_ids = list(complex_heatmap.columns)
    genes = list(complex_heatmap.index)
    common_genes = {}
    for gene in genes:
        common_genes[gene] = 0
        for sample_id in sample_ids:
            alt_list = complex_heatmap.loc[gene, sample_id].split(';')
            current_group = alt_list[0]
            variant_counts = len(alt_list) - 1
            if not group or current_group == group:
                if (variant_counts) > 0:
                    common_genes[gene] += variant_counts
    # order by most occurances in patients
    ordered_common_genes_list = sorted(common_genes.items(),
                                       key=operator.itemgetter(1), reverse=True)
    ordered_common_genes_list = [gene_num[0] for gene_num in ordered_common_genes_list]
    return ordered_common_genes_list


def binary_sort_patients(complex_heatmap, sample_groups,
                         gene_order, rows, group_uniq=False,
                         group=False):
    '''
        Sort by patients by number of genes varied in greatest number of patients.
        Only sorts patients using the genes that will be displayed in the oncoprint.
        Orders groups by which group had most mutations (prioritizing with the same order
        as for the patient level sort).
    '''
    sample_ids = list(complex_heatmap.columns)
    if not group_uniq:
        group_uniq = sample_groups.keys()
    binary_preps = {}
    large_vars = set(['DEEP DEL', 'DEL', 'HIGH AMP', 'AMP'])
    for sample_id in sample_ids:
        binary_prep = ''
        for gene in gene_order[0:rows]:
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
        binary_preps[sample_id] = int(binary_prep, 2)
    sorted_sample_ids = []
    if group:
        n = 0
        # sort groups:
        group_counts = []
        for group in group_uniq:
            current_sample_ids = sample_groups[group]
            sample_ids = sorted(binary_preps.items(),
                                key=operator.itemgetter(1),
                                reverse=True)
            group_total = sum([sample_id[1] for sample_id in sample_ids if sample_id[0] in current_sample_ids])
            group_counts.append((group, group_total))
        # sort patients within groups
        sorted_groups = [group[0] for group in sorted(group_counts,
                                                       key=operator.itemgetter(1),
                                                       reverse=True)]
        for group in sorted_groups:
            n += 1
            current_sample_ids = sample_groups[group]
            sorted_sample_ids += [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                       key=operator.itemgetter(1),
                                                                       reverse=True) if sample_id[0] in current_sample_ids]
    else:
        sorted_sample_ids = [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                   key=operator.itemgetter(1),
                                                                   reverse=True)]
    return sorted_sample_ids


def order_data(complex_heatmap, sample_groups, group_uniq, rows, group=False):
    # order data
    gene_order = order_by_common_genes(complex_heatmap, group=group)
    #    gene_order = order_by_common_genes(complex_heatmap, group=True) add this in as an option...
    # no group sort if group is False
    # specify group that will exclusively be used to sort genes if wanted
    patient_order = binary_sort_patients(complex_heatmap, sample_groups,
                                         gene_order, group_uniq=group_uniq,
#                                         rows=rows, group=True) # add a flag to handle this by request
                                         rows=rows, group=group)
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




