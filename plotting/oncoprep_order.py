import pandas as pd
import numpy as np
import operator
import itertools
import seaborn as sns
import pysam
pd.set_option('display.max_columns', 500)


def not_silent(row):
    '''
        Filter out siltent mutations and mutations with no
        classification listed. If one annotation
        is Silent the variant passes and the Silent is removed
        because some part of the variant causes non-silent changes
    '''
    if row.Variant_Classification in ['Silent', np.nan]:
        return False
    if 'Silent' in row.Variant_Classification:
        classes = row.Variant_Classification.split(',')
        classes = [var_class for var_class in classes if var_class != 'Silent']
        row.Variant_Classification = ','.join(classes)
    return row.Variant_Classification


def load_maf(maf):
    '''
        Load a Maf file.
    '''
    data = pd.read_csv(maf, sep='\t')
    assert 'Hugo_Symbol' in data.columns, 'MAF missing Hugo_Symbol'
    assert 'Variant_Type' in data.columns, 'MAF missing Hugo_Symbol'
    assert 'Matched_Norm_Sample_Barcode' in data.columns, 'Matched_Norm_Sample_Barcode'
    assert 'Tumor_Sample_Barcode' in data.columns, 'Tumor_Sample_Barcode'
    known_data = data[(data['Hugo_Symbol'] != 'Unknown')].copy()
    # remove silent mutations
    known_data['Variant_Classification'] = known_data.apply(lambda row: not_silent(row), axis=1)
    non_silent_data = known_data[known_data['Variant_Classification'] != False].copy()
    return non_silent_data


#def test_columns(cols, old_cols=False):
#    '''
#        Test that MAF columns are all the same.
#    '''
#    if old_cols:
#        return cols == old_cols
#        print(cols)
#    return True




class Vcf():
    '''
        Load a VCF file and make a utf-8 or latin-1 friendly backup.
    '''
    
    def __init__(vcf, germ=False):
        '''
            Load a VCF for parsing.
        '''
        self.germ = germ
        self.vcf = vcf
        self.bcf_in = self.load_vcf()
        self.vcf_backup = self.load_utf_backup(self.germ)
    
    
    def load_vcf(self):
        '''
            Load a VCF file.
        '''
        bcf_in = pysam.VariantFile(self.vcf)  # auto-detect input format
        csq_columns = get_csq_columns(bcf_in)
        cgc_columns = get_csq_columns(bcf_in, source='CancerGeneCensus')
        assert 'IMPACT' in csq_columns, 'VCF missing IMPACT'
        assert 'Consequence' in csq_columns, 'VCF missing Consequence'
        assert 'HGVSc' in csq_columns, 'VCF missing HGVSc'
        assert 'HGVSp' in csq_columns, 'VCF missing HGVSp'
        assert 'SYMBOL' in csq_columns, 'VCF missing SYMBOL'
        assert 'FATHMM' in csq_columns, 'VCF missing FATHMM'
        assert 'FATHMM_SOMATIC' in csq_columns, 'VCF missing FATHMM_SOMATIC'
        assert 'Tier' in cgc_columns, 'VCF missing Tier'
        return bcf_in
    
    
    def find_header():
        '''
            Get VCF header line numbers (because pandas can't skip
            based on > 1 character words. ## is a comment in VCF but
            # can occur in the VCF INFO fields.
        '''
        try:
            with open(self.vcf) as vcf:
                for i, line in enumerate(vcf):
                    if line.startswith('#'):
                        last = i
        except UnicodeDecodeError:
            with open(vcf_file, encoding='latin-1') as vcf:
                for i, line in enumerate(vcf):
                    if line.startswith('#'):
                        last = i
        return last + 1

    
    def load_utf_backup(self, germ=False):
        '''
            Load searchable VCF for lines that are not ASCII.
        '''
        last = self.find_header()
        if germ:
            header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal']
        else:
            header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal', 'tumor']
        try:
            data = pd.read_csv(self.vcf, skiprows=last, sep='\t',
                               names=header, encoding = 'utf8', dtype = {'chrom' : str})
        except UnicodeDecodeError:
            data = pd.read_csv(self.vcf, skiprows=last, sep='\t',
                               names=header, encoding = 'latin-1', dtype = {'chrom' : str})
        return data


    def get_csq_columns(bcf_in, source='CSQ', vcf_backup=False):
        '''
            get column names from the bar
            separated CSQ VEP annotation
            results. CSQ are Consequence
            annotations from Ensembl VEP.
            '''
        if source == 'CSQ':
            csq_columns = bcf_in.header.info[source].description.split()[-1].split('|') # grab the definitions
        else:
            csq_columns = bcf_in.header.info[source].description.split('Format: ')[-1].lstrip().split('|') # grab the definitions
        return csq_columns


    def get_csqs(record, csq_columns, source='CSQ', vcf_backup=False):
        '''
            Get new INFO field results. Works with (python3). Skip lines starting with '#' for vcf backup.
            Because # can occur in info lines from VEP it can't be used as a comment character
        '''
        alt_count = len(record.alts)
        csq_values = []
        csq_dicts = {}
        for i in range(alt_count):
            try:
                csq_line = record.info[source][i]
            except UnicodeDecodeError: # for CSQ results with accents and other unexpected non-ascii characters (rare)
                line_data = vcf_backup[(vcf_backup.chrom == record.chrom)
                                       & (vcf_backup.pos == record.pos)
                                       & (vcf_backup.ref == record.ref)
                                       & (vcf_backup.alt == ','.join(record.alts))]
                csq_line = line_data.INFO.values.tolist()[0].split(source + '=')[1]
                csq_line = csq_line.split(';')[0]
            csq_line = csq_line.split(',')[i]
            csq_values = csq_line.split('|')
            try:
                # Works with (python2)
                csq_dict = dict(itertools.izip(csq_columns, csq_values))
            except AttributeError:
                # Works with (python3)
                csq_dict = dict(zip(csq_columns, csq_values))
            csq_dicts[i] = csq_dict
        return csq_dicts



def convert_to_table(full_data):
    '''
        Convert to a table complex heat maps can use.
    '''
    genes = full_data.Hugo_Symbol.unique()
    sample_ids = full_data.sample_id.unique()
    table = {}
    for sample_id in sample_ids:
        table[sample_id] = []
        group = full_data[(full_data.sample_id == sample_id)].group.unique()[0]
        for gene in genes:
            current = full_data[(full_data.Hugo_Symbol == gene) & (full_data.sample_id == sample_id)]
            if current.empty:
                table[sample_id].append(group)
            else:
                Variant_Types = [Variant_Type.replace(',', ';') for Variant_Type in list(current.Variant_Type.unique())]
                table[sample_id].append(';'.join([group] + Variant_Types))
    complex_heatmap = pd.DataFrame(table, index=genes)
    return complex_heatmap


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
            current_group = tmp_heatmap.loc[gene, sample_id].split(';')[0]
            variant_counts = len(tmp_heatmap.loc[gene, sample_id].split(';')) - 1
            if not group or current_group == group:
                if (variant_counts) > 0:
                    tmp_heatmap.loc[gene, 'gene_count'] += 1
                    common_genes[gene] += 1
    # order by most occurances in patients
    ordered_common_genes_list = sorted(common_genes.items(),
                                       key=operator.itemgetter(1), reverse=True)
    ordered_common_genes_list = [gene_num[0] for gene_num in ordered_common_genes_list]
    print(ordered_common_genes_list)
    return ordered_common_genes_list


def binary_sort_patients(complex_heatmap, sample_groups, gene_order, group_uniq=False):
    '''
        Sort by patients by number of genes varied in greatest number of patients.
    '''
    sample_ids = list(complex_heatmap.columns)
    if not group_uniq:
        group_uniq = sample_groups.keys()
    binary_preps = {}
    for sample_id in sample_ids:
        binary_prep = ''
        for gene in gene_order:
            tumor_mutated = 0
            current_group = complex_heatmap.loc[gene, sample_id].split(';')[0]
            variant_counts = len(complex_heatmap.loc[gene, sample_id].split(';')) - 1
            if variant_counts > 0:
                tumor_mutated = 1
            binary_prep += str(tumor_mutated)
        binary_preps[sample_id] = int(binary_prep, 2)
    sorted_sample_ids = []
    for group in group_uniq:
        current_sample_ids = sample_groups[group]
        sorted_sample_ids += [sample_id[0] for sample_id in sorted(binary_preps.items(),
                                                                   key=operator.itemgetter(1),
                                                                   reverse=True) if sample_id[0] in current_sample_ids]
#        print(sorted_sample_ids)
    return sorted_sample_ids


def parse_data(mafs, groups, sample_ids):
    '''
        Makes a table of all data based on the group (group) and
        the column. (COULD BE VCFs?)
    '''
    full_data = []
    print(sample_ids)
    for num, maf in enumerate(mafs):
        data = load_maf(maf)
        old_cols = list(data.columns)
        data['group'] = groups[num]
        data['sample_id'] = sample_ids[num]
        full_data.append(data)
    full_data = pd.concat(full_data, axis=0)
    return full_data


def make_heatmap(mafs, groups, sample_ids):
    '''
        Generate heatmap input for oncoplots.
    '''
    # load data and filter calls without Hugo gene name
    data = parse_data(mafs, groups, sample_ids)
    complex_heatmap = convert_to_table(data)
    return complex_heatmap


def load_heatmap(heatmap, group_samples, sample_ids):
    '''
        Read in heatmap input for oncoplots.
    '''
    # load data and filter calls without Hugo gene name
    complex_heatmap = pd.read_csv(heatmap, sep='\t')
    for sample_id in sample_ids:
        if sample_id in complex_heatmap.columns:
            complex_heatmap[sample_id] = group_samples[sample_id] + ';' + complex_heatmap[sample_id].astype(str)
            complex_heatmap[sample_id] = complex_heatmap.apply(lambda row: row[sample_id].replace(';nan', ''), axis=1)
            complex_heatmap[sample_id] = complex_heatmap.apply(lambda row: row[sample_id].replace('-', '_'), axis=1)
    return complex_heatmap


def order_data(complex_heatmap, sample_groups, group_uniq, group=False):
    # order data
    gene_order = order_by_common_genes(complex_heatmap, group=group)
    patient_order = binary_sort_patients(complex_heatmap, sample_groups,
                                         gene_order, group_uniq=group_uniq)
#    print('patient_order', patient_order)
    complex_heatmap = complex_heatmap.reindex(gene_order)
    for group in sample_groups:
        patient_order_group = [patient for patient in patient_order if patient in sample_groups[group]]
        complex_heatmap = complex_heatmap[patient_order]
        # write out dataframe for onco plot
        yield complex_heatmap, group


def remove_group(file):
    return ';'.join(file.split(';')[1:])


def write_data(complex_heatmap, file):
    '''
        Remove group for this version of the output
    '''
    complex_heatmap = complex_heatmap.applymap(remove_group).copy()
    complex_heatmap.to_csv(file, sep='\t')


def write_heatmap_code(complex_heatmap, group_uniq, file, pdf_file):
    '''
        Write the code for complex heatmaps for output file.
    '''
    # define variant type color
    Variant_Types = []
    for sample_id in complex_heatmap.columns:
        for type in complex_heatmap[sample_id].unique():
            Variant_Types += type.split(';')[1:]
    Variant_Types_set = set(Variant_Types)
    variant_palette = sns.color_palette("Paired").as_hex() * len(Variant_Types_set)
    # write command
    load = ['library(ComplexHeatmap)']
    load += ['onco_plot_file <- \'' + file + '\'']
    load += ['onco_plot_out_file <- \'' + pdf_file + '\'']
    load += ['mat <- read.table(onco_plot_file, sep=\'\\t\', header=TRUE, row.names = 1)']
    load += ['mat <- as.matrix(mat)']
    var_def = []
    palette = sns.cubehelix_palette(len(group_uniq)).as_hex()
    # define group color
    var_def += ['col <- c(']
    for num, group in enumerate(group_uniq):
        var_def[-1] += group + ' = \'' + palette[num] + '\', '
    for num, variant in enumerate(Variant_Types_set):
        if variant[0:3].upper() == 'DEL':
            color = 'mediumblue'
        elif variant[0:3].upper() == 'AMP':
            color = 'red1'
        else:
            color = variant_palette[num]
        var_def[-1] += variant + ' = \'' + color + '\''
        if (num + 1) == len(Variant_Types_set):
            var_def[-1] += ')'
        else:
            var_def[-1] += ','
    command = ['pdf(onco_plot_out_file, width=25, height=15)']
    group_str = '\'' + '\', \''.join(group_uniq) + '\''
    command += ['oncoPrint(mat, show_column_names = TRUE, column_order=NULL, row_order = NULL, remove_empty_columns = FALSE, barplot_ignore = c(' + group_str + '),']
    command[-1] += 'axis_gp = gpar(fontsize = 0.0005),'
    command[-1] += 'get_type = function(x) strsplit(x, ";")[[1]],'
    command[-1] +='alter_fun = list('
    for group in group_uniq:
        command[-1] += group + ' = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["' + group + '"], col = NA)),'
    for num, Variant_Type in enumerate(Variant_Types_set):
        command[-1] += Variant_Type + ' = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["' + Variant_Type + '"], col = NA))'
        if (num + 1) == len(Variant_Types_set):
            command[-1] += '), col = col)'
        else:
            command[-1] += ','
    command += ['dev.off()']
    lines = '\n'.join(load) + '\n'
    lines += '\n'.join(var_def) + '\n'
    lines += '\n'.join(command) + '\n'
    return lines

#oncoPrint(mat, show_column_names = TRUE, column_order=NULL, row_order = NULL, remove_empty_columns = FALSE, barplot_ignore = c('progressor', 'non_progressor', 'Missense_Mutation', 'Nonsense_Mutation', 'Splice_Site', 'DEL', 'DUP', 'TERT_intron', 'TERTp'),
#          axis_gp = gpar(fontsize = 0.0005),
#          get_type = function(x) strsplit(x, ";")[[1]],
#          alter_fun = list(progressor = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["progressor"], col = NA)),
#                       non_progressor = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["non_progressor"], col = NA)),
#                                 TERTp = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["TERTp"], col = NA)),
#                           TERT_intron = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["TERT_intron"], col = NA)),
#                     Missense_Mutation = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["Missense_Mutation"], col = NA)),
#                     Nonsense_Mutation = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["Nonsense_Mutation"], col = NA)),
#                           Splice_Site = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["Splice_Site"], col = NA)),
#                                   DEL = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["DEL"], col = NA)),
#                                   DUP = function(x, y, w, h) grid.rect(x, y, w*1, h*1, gp = gpar(fill = col["DUP"], col = NA)) ), col = col)
#dev.off()

    
    
def process():
#    heatmap = False
#    mafs = ['/gpfs/commons/groups/compbio/projects/Project_cell_lines/Project_NYGC_13104_mem_38_final_SOM_WGS/compbio/Somatic_analysis/HCC1187-NovaSeq--HCC-1187BL-NovaSeq/HCC1187-NovaSeq--HCC-1187BL-NovaSeq.snv.indel.final.v6.annotated.maf',
#            '/gpfs/commons/groups/compbio/projects/Project_cell_lines/Project_NYGC_13104_mem_38_final_SOM_WGS/compbio/Somatic_analysis/HCC1187--HCC-1187BL/HCC1187--HCC-1187BL.snv.indel.final.v6.annotated.maf']
#    groups = ['novaseq', 'hiseq']
#    sample_ids = ['HCC1187-NovaSeq--HCC-1187BL-NovaSeq', 'HCC1187--HCC-1187BL']
#    file = 'sorted_table3.tsv'
    mafs = False
    heatmap = '/gpfs/commons/groups/compbio/projects/Project_Cornell_Collaboration/Final_samples_WGS/compbio/additional_analyses/Oncoprint/onco_matrix.txt'
    sample_ids = ['PM0_Tissue_LM1_A', 'PM0_Tissue_LM2_A', 'PM1_Tissue', 'PM1024-Z1-1', 'PM12-Z10-1', 'PM12_Z13_1', 'PM12_Z4_2', 'PM1207-Z1-1', 'PM1232-Z16-1', 'PM1232-Z4-1', 'PM1358-Z1-1', 'PM159-Z1-1', 'PM159-Z13-1', 'PM159-Z22-1', 'PM159-Z6-1', 'PM159-Z7-1', 'PM191-Z8-1', 'PM223-Z4-1', 'PM4_Tissue_LLB_LLA_LT2_LA_MED', 'PM428-Z2-1', 'PM59-Z2-1', 'PM63-Z10-1', 'PM63-Z2-1', 'PM63-Z3-1', 'PM63-Z6-1', 'PM677-Z12-1', 'PM677-Z16-1', 'PM677-Z7-1', 'PM677-Z9-1', 'PM7_Tissue', 'PM89-Z1-1', 'PM90-Z19-1', 'PM90-Z21-1', 'PM90-Z25-1']
    groups = ['Liver', 'Liver', 'Bone', 'Brain', 'Prostate', 'Brain', 'Brain', 'Brain', 'Lymph_node', 'Lymph_node', 'Brain', 'Adrenal_gland', 'Prostate', 'Lymph_node', 'Lymph_node', 'Lung', 'Brain', 'Brain', 'Prostate', 'Brain', 'Liver', 'Prostate', 'Prostate', 'Liver', 'Lung', 'Lymph_node', 'Lung', 'Bone', 'Liver', 'Liver', 'Lymph_node', 'Lymph_node', 'Liver', 'Lymph_node']
    file_prefix = 'sorted_table_grouped'
    group_uniq = ['Brain', 'Adrenal_gland', 'Lymph_node', 'Lung', 'Liver', 'Prostate', 'Bone']
    pdf_file = 'sorted_oncoplot_all.pdf'
    r_file = 'complex_code.R'
    # gather metadata
    sample_groups = {group : [] for group in groups}
    for num, group in enumerate(groups):
        sample_groups[group] += [sample_ids[num]]
    group_samples = {}
    for num, sample_id in enumerate(sample_ids):
        group_samples[sample_id] = groups[num]
    # load data
    if mafs:
        complex_heatmap = make_heatmap(mafs, groups, sample_ids)
    if heatmap:
        complex_heatmap = load_heatmap(heatmap, group_samples, sample_ids)
    # sort data
    for complex_heatmap, group in order_data(complex_heatmap, sample_groups, group_uniq, group='Brain'):
        # write data
        write_data(complex_heatmap, file_prefix + '_' + group + '.tsv')
#    # write R code
#    lines = write_heatmap_code(complex_heatmap, group_uniq, file, pdf_file)
#    with open(r_file, 'w') as out:
#        out.write(lines)

#process()
