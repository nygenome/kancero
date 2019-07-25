import plotly.offline as po
import plotly.graph_objects as go
import pandas as pd
import colorlover as cl
import collections

pd.set_option('display.max_columns', 500)

#  ===============================
#  Colors and variant types
#  ===============================

class Oncoplot(object):
    def __init__(self):
        '''
            Holds oncoplot-specific settings
        '''
        self.onco_types = collections.OrderedDict([('amplification' , {'color' : '#FF5733',
                                                    'start' : 0, 'end' : 0.10}),#light red
                                                   ('high amplification', {'color' : '#900C3F',
                                                    'start' : 0.10, 'end' : 0.20}),#dark red
                                                   ('deletion', {'color' : '#3373FF',
                                                    'start' : 0.20, 'end' : 0.30}),#light blue
                                                    ('deep deletion', {'color' : '#133786',
                                                    'start' : 0.30, 'end' : 0.40}),#dark blue
                                                    ('MODERATE', {'color' : '#A2ED1B',
                                                    'start' : 0.40, 'end' : 0.50}),#light green
                                                    ('HIGH', {'color' : '#05E52D',
                                                    'start' : 0.50, 'end' : 0.60}),#dark green
                                                    ('MODIFIER', {'color' : '#05E5D1',
                                                    'start' : 0.60, 'end' : 0.70}),#aqua
                                                    ('non-coding', {'color' : '#707B7C',
                                                    'start' : 0.70, 'end' : 0.80}),# grey
                                                    ('germ line', {'color' : '#DAF7A6',
                                                    'start' : 0.80, 'end' : 0.90}), # pale yellow-green
                                                    ('wild type', {'color' : 'white',
                                                    'start' : 0.90, 'end' : 1.00})])
        self.tier_colors = {'1' : {'color' : '#FF00FF', 'name' : 'Tier 1'},
                            '2': {'color' : '#ccff00', 'name' : 'Tier 2'}}
        # toy data
        self.genes = ['gene1', 'gene1 substitution', 'gene2', 'gene2 substitution']
#        high amplification HIGH deletion MODERATE
        self.types = {'patient_1' : [0.10, 0.50, 0.20, 0.40],
            'patient_2' : [0.0, 1.0, 0.30, 0.40],
            'patient_3' : [1.0, 1.0, 0.0, 0.50],
            'patient_4' : [1.0, 1.0, 1.0, 1.0]}
        self.data = pd.DataFrame(self.types, index=self.genes)
        self.meta_values = {'patient_1' : [make_meta(impact='', tier='1', consequence='',
                                                     log2 = 0.75),
                                           make_meta(impact='HIGH', tier='1', consequence='stop_gained',
                                                     HGVSc='', HGVSp=''),
                                           make_meta(impact='', tier='', consequence='',
                                                     log2= -0.9),
                                           make_meta(impact='', tier='', consequence='',
                                                     HGVSc='ENST00000360256.4:c.4836G>A', HGVSp='ENSP00000353393.4:p.Lys1612%3D')],
                            'patient_2' : [make_meta(impact='', tier='1', consequence='',
                                                    log2 = 0.4),
                                          make_meta(),
                                          make_meta(impact='', tier='2', consequence='',
                                                    log2= -1.5),
                                          make_meta(impact='MODERATE', tier='1', consequence='missense_variant',
                                                    HGVSc='ENST00000370101.3:c.190+25C>T', HGVSp='')],
                            'patient_3' : [make_meta(),
                                         make_meta(),
                                         make_meta(impact='', tier='2', consequence='',
                                                   log2= 0.3),
                                         make_meta(impact='MODERATE', tier='', consequence='missense_variant',
                                                   HGVSc='ENST00000360256.4:c.4836G>A', HGVSp='')],
                            'patient_4' : [make_meta(),
                                           make_meta(),
                                           make_meta(),
                                           make_meta()]}
        self.meta_data = pd.DataFrame(self.meta_values, index=self.genes)
        self.patients = list(self.data.columns)
        self.patient_meta_data = pd.DataFrame({'Smoking' : ['Heavy', 'Never', '', 'Heavy'],
                                              'Purity' : [20, 80, 70, 90]
                                              }, index=self.patients)
        self.filename = '/gpfs/commons/home/jshelton/test/plot/onco_new.html'
        self.dark_colors = ['#333366', '#990033', '#FF9900'] + cl.scales['5']['qual']['Set1'] + cl.scales['5']['qual']['Dark2']
        self.palettes = cl.scales['5']['qual']['Set2'] + cl.scales['5']['qual']['Accent'] + cl.scales['12']['qual']['Paired'] + cl.scales['12']['qual']['Set3']
        self.category_continuous = {}

    
    def make_color_range(self):
        '''
        Generate a color scheme for the heatmap.
        MUST: be cropped to last color used or the heat
        plot will stretch colors to match ranges.
        '''
        variants = []
        for var in self.onco_types:
            variants.append([self.onco_types[var]['start'], self.onco_types[var]['color']])
            variants.append([self.onco_types[var]['end'], self.onco_types[var]['color']])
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


#  ===============================
#  Class for prep steps
#  ===============================
class make_meta(object):
    
    
    def __init__(self, impact='', tier='',
                 consequence='', HGVSc='',
                 HGVSp='', log2=''):
        '''
            Make an object to describe each variant in the oncoplot table.
            ['Tier', 'Hallmark', 'Somatic', 'Germline', 'Tumour Types(Somatic)', 'Tumour Types(Germline)', 'Cancer Syndrome', 'Tissue Type', 'Molecular Genetics', 'Role in Cancer', 'Mutation Types']
            ['Gene', 'BIOTYPE', 'CLN_CLINICAL_SIGNIFICANCE', 'Consequence', 'CosmicCoding', 'CosmicCoding_AA', 'CosmicNonCoding', 'Existing_variation', 'AF_1000G', 'GnomadExomes_AF', 'GnomadGenomes_AF', 'HGVSc', 'HGVSp', 'IMPACT', 'NEAREST', 'PolyPhen', 'FATHMM', 'FATHMM_SOMATIC', 'SIFT', 'SYMBOL', 'SYMBOL_SOURCE']
        '''
        self.impact = impact
        self.tier = tier
        self.consequence = consequence
        self.HGVSc = HGVSc
        self.HGVSp = HGVSp
        self.log2 = log2
        self.custom = {}

    def add_custom(self, key, value):
        '''
            Add a custom value to the metadata for testing.
        '''
        self.custom[key] = value

#  ===============================
#  Count main bar graphs
#  ===============================


def count_burden(data, var, onco_types):
    '''
        Count the number of variants (of given type for a patient.
    '''
    burden = []
    for patient in data.columns:
        count = len([var_value for var_value in data[patient] if not var_value == 1 and onco_types[var]['start'] == var_value])
        burden.append(count)
    return burden


def count_patients(data, var, onco_types):
    '''
        Count the number of patients with type of variant for each gene.
    '''
    mut_freq = []
    for gene in data.index:
        count = len([var_value for var_value in data.loc[gene] if not var_value == 1 and onco_types[var]['start'] == var_value])
        mut_freq.append(count)
    return mut_freq


def get_cancer_gene_census(meta_data, tier):
    '''
        Return counts of a variant was classified
        as Cancer Gene Census Tier X.
    '''
    tier_booleans = []
    for num, gene in enumerate(meta_data.index):
        count = len([cell.tier for cell in meta_data.loc[gene] if not cell.tier == '' and cell.tier == tier])
        tier_booleans.append(count)
    return tier_booleans


def get_meta_choices(meta_data):
    '''
        Return all possible values for a kind of metadata in data.
    '''
    for gene in meta_data.index:
        for patient in meta_data.columns:
            yield meta_data.loc[gene][patient]
#  ===============================
#  Count custom bar graphs
#  ===============================


def get_custom(patient_meta_data, kind, category):
    '''
        Return 1 for true if a patient was classified
        as given kind of patient.
    '''
    booleans = [0 for x in patient_meta_data.index]
    for num, patient in enumerate(patient_meta_data.index):
        if kind == patient_meta_data.loc[patient][category]:
            booleans[num] = 1
    return booleans

#  ===============================
#  Make Heatmap
#  ===============================


def make_hover(meta_data):
    '''
        Add custom caption to heatplot
        self.impact = impact
        self.tier = tier
        self.consequence = consequence
        self.HGVSc = HGVSc
        self.HGVSp = HGVSp
        self.log2 = log2
        self.custom = {}
    '''
    x = meta_data.columns # patients
    y = meta_data.index # genes
    hovertext = []
    for yi, gene in enumerate(y):
        hovertext.append(list())
        for patient in x:
            cell = meta_data.loc[gene][patient]
            text = []
            if cell.consequence != '':
                text.append('Consequence: {}'.format(cell.consequence))
            if cell.tier != '':
                text.append('Tier: {}'.format(cell.tier))
            if gene.endswith('substitution'):
                if cell.HGVSc != '':
                    text.append('HGVSc: {}'.format(cell.HGVSc))
                if cell.HGVSp != '':
                    text.append('HGVSc: {}'.format(cell.HGVSp))
            else:
                if cell.HGVSp != '':
                    text.append('HGVSc: {}'.format(cell.HGVSp))
            text = '<br />'.join(text)
            hovertext[-1].append(text)
    return hovertext


def make_hover_custom(patient_meta_data, category):
    '''
        Add custom caption to heatplot
    '''
    x = patient_meta_data.index # patients
    y = [category]
    hovertext = []
    for yi, cat in enumerate(y):
        hovertext.append(list())
        for xi, patient in enumerate(x):
            hovertext[-1].append('{}: {}'.format(cat, patient_meta_data.loc[patient][cat]))
    return hovertext



def make_heat_map(data, meta_data, colorscale, ys):
    '''
        Make heatmap for center of plot
    '''
    trace1 = {
        'x': data.columns,  
        'y': data.index,
        'z': data.values,
        'hoverinfo' : 'text',
        'text' : make_hover(meta_data),
        'xaxis': 'x1',
        'yaxis': 'y' + str(ys[-2]),
        'colorbar': {
            'x': 0.99,
            'y': 0.35,
            'len': 0.75,
            'thickness': 15
        },
        'colorscale': colorscale,
        'showscale' : False,
        'type': 'heatmap'
        }
    return trace1
#  ===============================
#  Draw bar graphs
#  ===============================


def make_mutation_burden(data, var, onco_types, ys):
    '''
        Make bar graph heights for one type of variant
    '''
    trace2 = {
        'x': data.columns,
        'y': count_burden(data, var, onco_types),
        'name': '<b>' + var + '</b>',
        'type': 'bar',
        'xaxis': 'x1',
        'yaxis': 'y' + str(ys[-1]),
        'legendgroup' : '<b>Variants</b>',
        'marker' : {'color' : onco_types[var]['color']}
    }
    return trace2


def make_gene_prevalences(data, var, onco_types, ys):
    '''
        Make bar graph heights for one type of variant
        (for each gene)
    '''
    trace3 = {
        'x': count_patients(data, var, onco_types),
        'y': data.index,
        'name': '<b>' + var + '</b>',
        'orientation': 'h',
        'type': 'bar',
        'xaxis': 'x2',
        'yaxis': 'y' + str(ys[-2]),
        'legendgroup' : '<b>Variants per gene</b>',
        'showlegend' : False,
        'marker' : {'color' : onco_types[var]['color']}
    }
    return trace3


def make_cancer_gene_census(gene_meta_data, tier, tier_colors, ys):
    '''
        Make strip to indicate Cancer gene census Tier
        for each variant of a given gene.
    '''
    x = get_cancer_gene_census(gene_meta_data, tier)
    trace4 = {
        'x': x,
        'y': gene_meta_data.index,
        'name': '<b>Tier ' + tier + '</b>',
        'orientation': 'h',
        'type': 'bar',
        'xaxis': 'x3',
        'yaxis': 'y' + str(ys[-2]),
        'legendgroup' : '<b>Cancer Gene Census</b>',
        'marker' : {'color' : tier_colors[tier]['color']}
    }
    return trace4


def make_custom_continuous(patient_meta_data, range, yname, category):
    '''
        Make strip to indicate some custom catagorical
        value for each patient.
    '''
    colorscale = [[0, range[0]],
                  [1.0, range[-1]]]
    trace4 = {
        'x': patient_meta_data.index,
        'y': ['<b>' + str(category) + '</b>'] * len(patient_meta_data.index),
        'z': patient_meta_data[category],
        'hoverinfo' : 'text',
        'text' : make_hover_custom(patient_meta_data, category),
        'xaxis': 'x1',
        'yaxis': yname,
        'colorbar': {
            'x': 1.00,
            'y': 0.15,
            'len': 0.25,
            'thickness': 15,
            'title' : '<b>' + str(category) + '</b>'
        },
        'colorscale': colorscale,
        'type': 'heatmap'
    }
    return trace4


def make_custom(patient_meta_data, kind, color, yname, category):
    '''
        Make strip to indicate some custom catagorical
        value for each patient.
    '''
    y = get_custom(patient_meta_data, kind, category)
    trace4 = {
        'x': patient_meta_data.index,
        'y': y,
        'name': '<b>' + category + ' ' + str(kind) + '</b>',
        'type': 'bar',
        'xaxis': 'x1',
        'yaxis': yname,
        'hoverinfo' : 'none',
        'legendgroup' : '<b>' + str(category) + '</b>',
        'marker' : {'color' : color}
    }
    return trace4


def draft_layout(patient_meta_data, onco):
    '''
    # use 75% of y for heatmap
    # use 20% of space for counts and patient_meta_data
    # where each patient_meta_data gets half the space the counts get
    '''
    increment = 0.20 / (len(patient_meta_data.columns) + 2)
    start = 0.0
    #  ===============================
    #  Layout X-axis for Central plots and Cancer gene census
    #  ===============================
    layout = {
        'bargap' : 0.0,
        'legend' : {'traceorder' : 'grouped'},
        'barmode' : 'stack',
        'font': {
            'family': 'Arial',
            'size': 9
        },
        'title': '<b>Oncoplot</b> ',
        'xaxis': {
            'domain': [0, 0.75],
            'title': '<b>Patient</b>',
            'zeroline': True,
            'tickangle' : 90,
            'automargin' : True
        },
        'xaxis2': {'domain': [0.80, 0.95],
                    'title': '<b>Count</b>'},
        'xaxis3': {'domain': [0.97, 1.0],
                    'title': '<b>Tier</b>',
                    'ticks' : '',
                    'showticklabels' : False}
    }
    #  ===============================
    #  Layout custom tracks
    #  ===============================
    for num, category in enumerate(patient_meta_data.columns):
        if num == 0:
            yaxis = 'yaxis'
        else:
            yaxis = 'yaxis' + str(num + 1)
        if onco.category_continuous[category]:
            layout[yaxis] = {'domain': [start, start + increment],
                            'title': ' '}
        else:
            layout[yaxis] = {'domain' : [start, start + increment],
                            'showgrid' : False,
                            'tickvals' : [0.5],
                            'ticktext' : ['<b>' + str(category) + '</b>'],
                            'title': ' '}
        start += increment
    #  standard_y_layout
    start += 0.02
    layout['yaxis' + str(num + 2)] = {
                'dtick' : 2,
                'autorange' : 'reversed',
                'domain': [start , start + 0.73],
                'title': '<b>Gene</b>',
                'zeroline': True,
                'automargin' : True
            }
    layout['yaxis' + str(num + 3)] = {'domain': [start + 0.05 + 0.73, start + 0.05 + 0.73 + (2 * increment)],
                                        'title': '<b>Count</b>'}
    return layout


def draft(data, meta_data, patient_meta_data, onco):
    '''
        Compose oncoplot
    '''
    ys = [x + 1 for x in range(len(patient_meta_data.columns))] + [len(patient_meta_data.columns) + 1, len(patient_meta_data.columns) + 2]
    #  ===============================
    #  Central plots
    #  ===============================
    heat_map = make_heat_map(data, meta_data, onco.make_color_range(), ys)
    mutation_burdens = []
    for var in onco.onco_types:
       mutation_burdens.append(make_mutation_burden(data, var, onco.onco_types, ys))
    gene_prevalences = []
    for var in onco.onco_types:
        gene_prevalences.append(make_gene_prevalences(data, var, onco.onco_types, ys))
    fig_data = [heat_map] + mutation_burdens + gene_prevalences
    #  ===============================
    #  Draw Cancer gene census Tier and Custom tracks
    #  ===============================
    cancer_gene_censuses = []
    tiers = set([choice.tier for choice in get_meta_choices(meta_data)
                 if not choice.tier == ''])
    for tier in tiers:
        cancer_gene_censuses.append(make_cancer_gene_census(meta_data,
                                                            tier, onco.tier_colors, ys))
    fig_data += cancer_gene_censuses
    customs = []
    for y_num, category in enumerate(patient_meta_data.columns):
        kinds = set([kind for kind in patient_meta_data[category] if not kind == ''])
        onco.get_kind_colors(kinds, category)
        yname = 'y' + str(ys[y_num])
        if not onco.continuous:
            for num, kind in enumerate(kinds):
                customs.append(make_custom(patient_meta_data, kind,
                                           onco.kind_colors[kind], yname,
                                           category))
        else:
            customs.append(make_custom_continuous(patient_meta_data,
                                                  onco.range, yname,
                                                  category))

    fig_data += customs
    layout = draft_layout(patient_meta_data, onco)
    #  ===============================
    #  Make figure
    #  ===============================
    fig = go.Figure(data=fig_data, layout=layout)
    return fig


def plot(fig, file):
    '''
        Write the figure to an html file
    '''
    po.plot(fig, filename=file, auto_open=False)


def main(data=False, filename=False,
         meta_data=False, patient_meta_data=False):
    '''
        Run all steps to create an oncoplot from a dataframe
    '''
    onco = Oncoplot()
    if not data:
        data = onco.data
        filename = onco.filename
        meta_data = onco.meta_data
        patient_meta_data = onco.patient_meta_data
    fig = draft(data, meta_data, patient_meta_data, onco)
    plot(fig, filename)

main()

