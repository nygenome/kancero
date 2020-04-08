import pandas as pd

pd.set_option('display.max_columns', 500)
# HCOP: Orthology Predictions Search
# Uploaded list of symbols from the cancer_gene_census.csv
# Searched for orthologs between 'Human' and 'Mouse'
# include orthologs from 'HGNC' to create cancer_gene_census_mouse_map.tsv
# mapped from https://www.genenames.org/tools/hcop/#!/

cgc_human_file = '/gpfs/commons/groups/nygcfaculty/kancero/data/cancer_gene_census.csv'
cgc_mouse_file = '/gpfs/commons/groups/nygcfaculty/kancero/data/mouse_mm10_cancer_gene_census.csv'
cgc_ortho_map = '/gpfs/commons/groups/nygcfaculty/kancero/data/cancer_gene_census_mouse_map.tsv'

map = pd.read_csv(cgc_ortho_map, sep='\t')
print(map.head())
print(map.columns)

cgc_human = pd.read_csv(cgc_human_file, sep=',')
print(cgc_human.head())
print(cgc_human.columns)


#mouse_mapping =  map.set_index('Primary symbol').to_dict()['Ortholog symbol']

cgc_human['Gene Symbol'] = map['Primary symbol']


cgc_mouse = cgc_human[['Gene Symbol', 'Name', 'Tier', 'Hallmark', 'Somatic', 'Germline',
                       'Tumour Types(Somatic)', 'Tumour Types(Germline)', 'Cancer Syndrome',
                       'Tissue Type', 'Molecular Genetics', 'Role in Cancer',
                       'Mutation Types', 'Other Germline Mut',
                       'Other Syndrome']]
print(cgc_mouse.head())

cgc_mouse.to_csv(cgc_mouse_file, index=False)

