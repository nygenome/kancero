import pandas as pd
import numpy as np
import operator
import itertools
import seaborn as sns
import pysam
pd.set_option('display.max_columns', 500)

def order_by_common_genes_pat(complex_heatmap, primary_level=False, genes_filter=False,
                              map={'pair_name' : 'pat_id', 'pair_name2' : 'pat_id2'}):
    '''
        Order genes by count of patients with variants per gene.
        Only counts patients with the primary level for the main
        type of metadata if primary_level is set
    '''
    sample_ids = list(complex_heatmap.columns)
    if genes_filter:
        genes = genes_filter
    else:
        genes = list(complex_heatmap.index)
    common_genes = {}
    by_pat_common_genes = {}
    for gene in genes:
        common_genes[gene] = 0
        for sample_id in sample_ids:
            pat_id = map[sample_id]
            alt_list = complex_heatmap.loc[gene, sample_id].split(';')
            current_level = alt_list[0]
            variant_counts = len(alt_list) - 1
            if sample_id not in by_pat_common_genes:
                by_pat_common_genes[pat_id] = variant_counts
            elif variant_counts > by_pat_common_genes[pat_id]:
                by_pat_common_genes[pat_id] = variant_counts
    # order genes by highest count out of all pat ids
    for gene in genes:
        common_genes[gene] = 0
        for pat_id in by_pat_common_genes:
            variant_counts = by_pat_common_genes[pat_id]
            if (variant_counts) > 0:
                common_genes[gene] += variant_counts
    # order by most occurances in patients
    ordered_common_genes_list = sorted(common_genes.items(),
                                       key=operator.itemgetter(1), reverse=True)
    ordered_common_genes_list = [gene_num[0] for gene_num in ordered_common_genes_list]
    return ordered_common_genes_list


def order_by_common_genes(complex_heatmap, primary_level=False, genes_filter=False):
    '''
        Order genes by count of patients with variants per gene.
        Only counts patients with the primary level for the main
        type of metadata if primary_level is set
    '''
    sample_ids = list(complex_heatmap.columns)
    if genes_filter:
        genes = genes_filter
    else:
        genes = list(complex_heatmap.index)
    common_genes = {}
    for gene in genes:
        if gene in complex_heatmap.index:
            common_genes[gene] = 0
            for sample_id in sample_ids:
                alt_list = complex_heatmap.loc[gene, sample_id].split(';')
                current_level = alt_list[0]
                variant_counts = len(alt_list) - 1
                if not primary_level or current_level == primary_level:
                    if (variant_counts) > 0:
                        common_genes[gene] += variant_counts
    # order by most occurances in patients
    ordered_common_genes_list = sorted(common_genes.items(),
                                       key=operator.itemgetter(1), reverse=True)
    ordered_common_genes_list = [gene_num[0] for gene_num in ordered_common_genes_list]
    return ordered_common_genes_list


def binary_sort_patients_pat(complex_heatmap, sample_level,
                         gene_order, rows, levels=False,
                         group=False, map={'pair_name' : 'pat_id', 'pair_name2' : 'pat_id2'}):
    '''
        Sort by patients by number of genes varied in greatest number of patients.
        Only sorts patients using the genes that will be displayed in the oncoprint.
        Orders levels by which level had most mutations (prioritizing with the same order
        as for the patient level sort).
        sample_level = {'brain' : [sample1, sample2], 'lung' : [sample3, sample5]}
        Double hits (both a high or moderate impact and an INDEL) will count more than single hits.
        Large variants (INDELs) and High impact mutations will be weighted higher than moderate impact mutations.
    '''
    sample_ids = list(complex_heatmap.columns)
    if not levels:
        levels = sample_level.keys()
    binary_preps = {}
    large_vars = set(['DEEP DEL', 'DEL', 'HIGH AMP', 'AMP'])
    sv_vars = set(['INV', 'TRA', 'DUP', 'SV_DEL'])
    for sample_id in sample_ids:
        binary_prep = ''
        for gene in gene_order[0:rows]:
            vars = complex_heatmap.loc[gene, sample_id].split(';')[1:]
            tumor_mutateds = ['0'] * 3
            # check for double hits
            if len(vars) > 1:
                tumor_mutateds[0] = '1'
            # check for large variants
            elif len(set(vars).intersection(large_vars)) > 0 or len(set(vars).intersection(sv_vars)) > 0:
                tumor_mutateds[1] = '1'
            # check for any single hit small var
            elif len(vars) == 1:
                tumor_mutateds[2] = '1'
            binary_prep += ''.join(tumor_mutateds)
        binary_preps[sample_id] = int(binary_prep, 2)
    sorted_sample_ids = []
    if group:
        n = 0
        # sort levels into groups:
        level_counts = []
        for level in levels:
            current_sample_ids = sample_level[level]
            sample_ids = sorted(binary_preps.items(),
                                key=operator.itemgetter(1),
                                reverse=True)
            level_total = sum([sample_id[1] for sample_id in sample_ids if sample_id[0] in current_sample_ids])
            level_counts.append((level, level_total))
        # sort patients within levels
        sorted_levels = [level[0] for level in sorted(level_counts,
                                                       key=operator.itemgetter(1),
                                                       reverse=True)]
        for level in sorted_levels:
            n += 1
            current_sample_ids = sample_level[level]
            sorted_sample_ids += [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                       key=operator.itemgetter(1),
                                                                       reverse=True) if sample_id[0] in current_sample_ids]
    else:
        sorted_sample_ids = [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                   key=operator.itemgetter(1),
                                                                   reverse=True)]
    pat_order = []
    for sample_id in sorted_sample_ids:
        if not map[sample_id] in pat_order:
            pat_order.append(map[sample_id])
    resorted_sample_ids = []
    for pat in pat_order:
        for sample_id in sorted_sample_ids:
            if map[sample_id] == pat:
                resorted_sample_ids.append(sample_id)
    return resorted_sample_ids


def binary_sort_patients(complex_heatmap, sample_level,
                         gene_order, rows, levels=False,
                         group=False):
    '''
        Sort by patients by number of genes varied in greatest number of patients.
        Only sorts patients using the genes that will be displayed in the oncoprint.
        Orders levels by which level had most mutations (prioritizing with the same order
        as for the patient level sort).
        sample_level = {'brain' : [sample1, sample2], 'lung' : [sample3, sample5]}
        Double hits (both a high or moderate impact and an INDEL) will count more than single hits.
        Large variants (INDELs) and High impact mutations will be weighted higher than moderate impact mutations.
        
    '''
    sample_ids = list(complex_heatmap.columns)
    if not levels:
        levels = sample_level.keys()
    binary_preps = {}
    large_vars = set(['DEEP DEL', 'DEL', 'HIGH AMP', 'AMP', 'HIGH'])
    sv_vars = set(['INV', 'TRA', 'DUP', 'SV_DEL'])
    for sample_id in sample_ids:
        binary_prep = ''
        for gene in gene_order[0:rows]:
            if gene in complex_heatmap.index:
                vars = complex_heatmap.loc[gene, sample_id].split(';')[1:]
                tumor_mutateds = ['0'] * 3
                # check for double hits
                if len(vars) > 1:
                    tumor_mutateds[0] = '1'
                # check for large variants
                elif len(set(vars).intersection(large_vars)) > 0 or len(set(vars).intersection(sv_vars)) > 0:
                    tumor_mutateds[1] = '1'
                # check for any single hit small var
                elif len(vars) == 1:
                    tumor_mutateds[2] = '1'
                binary_prep += ''.join(tumor_mutateds)
        binary_preps[sample_id] = int(binary_prep, 2)
    if len(gene_order) == 0:
        return sample_ids
    else:
        sorted_sample_ids = []
        if group:
            n = 0
            # sort levels into groups:
            level_counts = []
            for level in levels:
                current_sample_ids = sample_level[level]
                sample_ids = sorted(binary_preps.items(),
                                    key=operator.itemgetter(1),
                                    reverse=True)
                level_total = sum([sample_id[1] for sample_id in sample_ids if sample_id[0] in current_sample_ids])
                level_counts.append((level, level_total))
            # sort patients within levels
            sorted_levels = [level[0] for level in sorted(level_counts,
                                                           key=operator.itemgetter(1),
                                                           reverse=True)]
            for level in sorted_levels:
                n += 1
                current_sample_ids = sample_level[level]
                sorted_sample_ids += [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                           key=operator.itemgetter(1),
                                                                           reverse=True) if sample_id[0] in current_sample_ids]
        else:
            sorted_sample_ids = [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                       key=operator.itemgetter(1),
                                                                       reverse=True)]
    return sorted_sample_ids


def order_data(complex_heatmap, sample_level, levels, rows,
               group=False, genes=False, primary_level=False):
    '''
        # sample_level records which level of the main metadata type the samples belong to
        sample_level = {'brain' : [sample1, sample2],
                        'lung' : [sample3, sample5]}
        levels = ['brain', 'lung'] #list of levels to the main metadata type
        # group
        group = a boolean indicating whether or not to group samples by level
        primary_level = only mutations from patients with this level for the main metadata category will be used to order genes in the plot
    '''
    # order data
    gene_order = order_by_common_genes(complex_heatmap, primary_level=primary_level, genes_filter=genes)
    # no group sort if group is False
    # specify level that will exclusively be used to sort genes if wanted
    patient_order = binary_sort_patients(complex_heatmap, sample_level,
                                         gene_order, levels=levels,
                                         rows=rows, group=group)
    complex_heatmap = complex_heatmap.reindex(gene_order)
    if group:
        for current_level in sample_level:
            patient_order_level = [patient for patient in patient_order if patient in sample_level[current_level]]
            # write out dataframe for onco plot
            yield complex_heatmap[patient_order_level]
    else:
        complex_heatmap = complex_heatmap[patient_order]
        # write out dataframe for onco plot
        yield complex_heatmap


def remove_group(file):
    return ';'.join(file.split(';')[1:])




