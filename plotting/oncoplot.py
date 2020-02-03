import plotly.offline as po
import plotly.graph_objects as go
import pandas as pd
import colorlover as cl
import collections
import logging as log

pd.set_option('display.max_columns', 500)



#  ===============================
#  Count main bar graphs
#  ===============================


def count_burden(data, var, onco_types):
    '''
        Count the number of variants (of given type for a patient.
    '''
    burden = []
    for patient in data.columns:
        count = sum([1 for vars in data[patient].to_list() if var in vars.split(';')[1:]])
        burden.append(count)
    return burden


def count_patients(data, var, onco_types):
    '''
        Count the number of patients with type of variant for each gene.
    '''
    mut_freq = []
    for gene in data.index:
        count = sum([1 for vars in data.loc[gene] if var in vars.split(';')[1:]])
        mut_freq.append(count)
    return mut_freq


def get_cancer_gene_census(meta_data, tier):
    '''
        Return 0 or 1 counts of a variant was classified
        as Cancer Gene Census Tier X.
    '''
    tier_booleans = []
    for num, gene in enumerate(meta_data.index):
        count = len([cell.tier for cell in meta_data.loc[gene] if not cell.tier == '' and cell.tier == tier])
        if count > 0:
            tier_booleans.append(1)
        else:
            tier_booleans.append(0)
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

def make_hover_all(meta_data, tier=False):
    '''
        Add custom caption to heatplot
        self.impact = impact
        self.tier = tier
        self.consequence = consequence
        self.HGVSp = HGVSp
        self.log2 = log2
        self.custom = {}
    '''
    x = meta_data.columns # patients
    y = meta_data.index # genes
    hovertext = list() # test
    for yi, gene in enumerate(y):
        hovertext.append(list())
        for xi, patient in enumerate(x):
            cell = meta_data.loc[gene][patient]
#            text = ''
            text = str(yi) + ':' + str(xi)
#            if tier:
#                if cell.tier != '':
#                    text += 'Tier: {}'.format(cell.tier)
            log2 = False
            if cell.log2_amp != '' or cell.log2_del != '':
                if cell.log2_amp != '':
                    log2 = cell.log2_amp
                if cell.log2_del != '':
                    log2 = cell.log2_del
            if cell.consequence != '' and cell.HGVSp != '' and log2 != False:
                hovertext[-1].append('Consequence:{}<br>HGVSp:{}<br>log2:{}'.format(cell.consequence, cell.HGVSp, log2))
            elif cell.consequence == '' and cell.HGVSp != '' and log2 != False:
                hovertext[-1].append('HGVSp:{}<br>log2: {}'.format(cell.HGVSp, log2))
            elif cell.consequence == '' and cell.HGVSp == '' and log2 != False:
                hovertext[-1].append('log2:{}'.format(log2))
            elif cell.consequence == '' and cell.HGVSp == '' and log2 == False:
                hovertext[-1].append('')
            elif cell.consequence != '' and cell.HGVSp != '' and log2 == False:
                hovertext[-1].append('Consequence: {}<br>HGVSp:{}'.format(cell.consequence, cell.HGVSp))
            elif cell.consequence == '' and cell.HGVSp != '' and log2 != False:
                hovertext[-1].append('HGVSp:{}<br>log2:{}'.format(cell.HGVSp, log2))
            else:
                print(['FORGOT: ',cell.consequence, cell.HGVSp, log2 ])
    import pprint
    pprint.pprint(hovertext)
    return hovertext


def make_hover_all(meta_data, hover_xs, hover_ys, tier=False):
    '''
        Add custom caption to heatplot
        self.impact = impact
        self.tier = tier
        self.consequence = consequence
        self.HGVSp = HGVSp
        self.log2 = log2
        self.custom = {}
    '''
    x = meta_data.columns # patients
    y = meta_data.index # genes
    hovertext = []
    for i, patient in enumerate(hover_xs):
        gene = hover_ys[i]
        cell = meta_data.loc[gene][patient]
        text = []
        if tier:
            if cell.tier != '':
                text += '<b>Tier:</b> {}'.format(cell.tier)
        if cell.consequence != '':
            text.append('<b>Consequence:</b> {}'.format(cell.consequence))
        if cell.HGVSp != '':
            text.append('<b>HGVSp:</b> {}'.format(cell.HGVSp))
        if cell.log2_amp != '':
            text.append('<b>log2:</b> {}'.format(cell.log2_amp))
        elif cell.log2_del != '':
            text.append('<b>log2:</b> {}'.format(cell.log2_del))
        full_text = r"{}".format(r'<br />'.join(text))
        hovertext.append(full_text)
    return hovertext

def make_hover_cnv(meta_data):
    '''
        Add custom caption to heatplot
        self.impact = impact
        self.tier = tier
        self.consequence = consequence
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
            if cell.tier != '':
                text.append('Tier: {}'.format(cell.tier))
            if cell.log2_amp != '':
                text.append('log2: {}'.format(cell.log2_amp))
            if cell.log2_del != '':
                text.append('log2: {}'.format(cell.log2_del))
            text = '<br />'.join(text)
            hovertext[-1].append(text)
    return hovertext


def make_hover(xs, ys, meta_data):
    '''
        Add custom caption to heatplot
        self.impact = impact
        self.tier = tier
        self.consequence = consequence
        self.HGVSp = HGVSp
        self.log2 = log2
        self.custom = {}
    '''
#    x = meta_data.columns # patients
#    y = meta_data.index # genes
    hovertext = []
    for i in range(len(xs)):
        cell = meta_data.loc[ys[i]][xs[i]]
        text = []
        if cell.consequence != '':
            text.append('Consequence: {}'.format(cell.consequence))
        if cell.tier != '':
            text.append('Tier: {}'.format(cell.tier))
        if cell.HGVSp != '':
            text.append('HGVSp: {}'.format(cell.HGVSp))
        text = '<br />'.join(text)
        hovertext.append(text)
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
        'hoverinfo' : 'none',
        'name' : 'CNV',
        'xaxis': 'x1',
        'yaxis': 'y' + str(ys[-2]),
        'hoverlabel' : {'namelength' : -1},
        'colorbar': {
            'x': 0.99,
            'y': 0.35,
            'len': 0.75,
            'thickness': 15
        },
        'colorscale': colorscale,
        'showscale' : False,
        'type': 'heatmap',
        'xgap': 2,
        'ygap': 2
        }
    return trace1


def make_overlay_moderate(mod_xs, mod_ys, ys, color, meta_data):
    '''
        Make overlay for moderate impact snv/indel
    '''
    patients = meta_data.columns.tolist() # patients
    if len(patients) < 5:
        size = 18
    if len(patients) < 7:
        size = 14
    else:
        size = 10
    traceZ = {
        'x': mod_xs,
        'y': mod_ys,
        'mode' : 'markers',
        'marker' : {'size': size,
                    'color' : color,
                    'symbol' : 'square',
                    'line': {
                        'width': 0.5,
                        'color':'white'
                    }
        },
        'fillcolor' : color,
        'hoverlabel' : {'namelength' : -1},
        'hoverinfo' : 'none',
        'name' : 'MODERATE',
        'xaxis': 'x1',
        'showlegend' : False,
        'yaxis': 'y' + str(ys[-2]),
        'type': 'scatter'
    }
    return traceZ


def make_overlay_high(high_xs, high_ys, ys, color, meta_data):
    '''
        Make overlay for high impact snv/indel
    '''
    patients = meta_data.columns.tolist() # patients
    if len(patients) < 5:
        size = 18
    if len(patients) < 7:
        size = 14
    else:
        size = 10
    traceZ = {
        'x': high_xs,
        'y': high_ys,
        'mode' : 'markers',
        'marker' : {'size': size,
                    'color' : color,
                    'symbol' : 'square',
                    'line': {
                        'width': 0.5,
                        'color':'white'
                    }
        },
        'hoverlabel' : {'namelength' : -1},
        'fillcolor' : color,
        'name' : 'HIGH',
        'hoverinfo' : 'none',
        'xaxis': 'x1',
        'showlegend' : False,
        'yaxis': 'y' + str(ys[-2]),
        'type': 'scatter'
        }
    return traceZ


def make_overlay_hover(hover_xs, hover_ys, ys, meta_data, color='white'):
    '''
        Make overlay for hover
    '''
    x = meta_data.columns # patients
    y = meta_data.index # genes
    traceZ = {
        'x': hover_xs,
        'y': hover_ys,
        'mode' : 'markers',
        'marker' : {'size': 12,
                    'color' : 'white',
                    'opacity': 0.0,
                    'symbol' : 'circle',
                    'line': {
                        'width': 0.5,
                        'color':'white'
                    }
        },
        'hoverlabel' : {'namelength' : -1},
        'fillcolor' : color,
        'name' : 'HIGH',
        'hoverinfo' : 'text',
        'text' : make_hover_all(meta_data, hover_xs, hover_ys),
        'xaxis': 'x1',
        'showlegend' : False,
        'yaxis': 'y' + str(ys[-2]),
        'type': 'scatter'
        }
    return traceZ


#  ===============================
#  Draw bar graphs
#  ===============================


def make_mutation_burden(data, sorted_complex_heatmap, var, onco_types, ys):
    '''
        Make bar graph heights for one type of variant
    '''
    trace2 = {
        'x': sorted_complex_heatmap.columns,
        'y': count_burden(sorted_complex_heatmap, var, onco_types),
        'name': '<b>' + var + '</b>',
        'type': 'bar',
        'hovertemplate' : '<b>sample: %{x}</b><br><b>count: %{y}</b>',
        'xaxis': 'x1',
        'yaxis': 'y' + str(ys[-1]),
        'legendgroup' : '<b>Variants</b>',
        'marker' : {'color' : onco_types[var]['color'], 'line': {'width':0}}
    }
    return trace2


def make_gene_prevalences(data, sorted_complex_heatmap, var, onco_types, ys):
    '''
        Make bar graph heights for one type of variant
        (for each gene)
    '''
    trace3 = {
        'x': count_patients(sorted_complex_heatmap, var, onco_types),
        'y': sorted_complex_heatmap.index,
        'name': '<b>' + var + '</b>',
        'orientation': 'h',
        'type': 'bar',
        'hovertemplate' : '<b>gene: %{y}</b><br><b>count: %{x}</b>',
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
        'hovertemplate' : '<b>%{y}</b>',
        'xaxis': 'x3',
        'yaxis': 'y' + str(ys[-2]),
        'legendgroup' : 'Cancer Gene Census',
        'marker' : {'color' : tier_colors[tier]['color']}
    }
    return trace4


def make_role(gene_meta_data, role, role_colors, ys, xaxis):
    '''
        Make strip to indicate if Cancer gene census lists a gene as a suppressor.
    '''
    x = []
    for num, gene in enumerate(gene_meta_data.index):
        if role == 'suppressor':
            try:
                suppressor = max([pat.suppressor for pat in gene_meta_data.loc[gene] if pat.suppressor > -0.05])
            except ValueError:
                suppressor = 0.0
            x.append(suppressor)
        elif role == 'oncogene':
            try:
                oncogene = max([pat.oncogene for pat in gene_meta_data.loc[gene] if pat.oncogene > -0.05])
            except ValueError:
                oncogene = 0.0
            x.append(oncogene)
        elif role == 'fusion':
            try:
                fusion = max([pat.fusion for pat in gene_meta_data.loc[gene] if pat.fusion > -0.05])
            except ValueError:
                fusion = 0.0
            x.append(fusion)
    trace4 = {
        'x': x,
        'y': gene_meta_data.index,
        'name': '<b>' + role + '</b>',
        'orientation': 'h',
        'type': 'bar',
        'hovertemplate' : '<b>%{y}</b>',
        'xaxis': xaxis,
        'yaxis': 'y' + str(ys[-2]),
        'legendgroup' : 'Cancer Gene Census',
        'marker' : {'color' : role_colors[role]['color']}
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
        'hoverinfo' : 'text',
        'hovertext': kind,
        'legendgroup' : '<b>' + str(category) + '</b>',
        'marker' : {'color' : color}
    }
    return trace4


def draft_layout(patient_meta_data, onco_plot_components):
    '''
    # use 75% of y for heatmap
    # use 20% of space for counts and patient_meta_data
    # where each patient_meta_data gets half the space the counts get
    '''
    #  ===============================
    #  Layout X-axis for Central plots and Cancer gene census
    #  ===============================
    #  ===============================
    #  Set plot proportions
    #  ===============================
    height = len(onco_plot_components.genes) * 40
    if height < 600:
        height = (len(onco_plot_components.genes) * 40) + 300
    width = 25 * (len(onco_plot_components.patients) + 3.7)
    width *= 1 + (300/width)
    if len(onco_plot_components.patients) < 3:
        width = 467
#    width *= 1 + (275/width)
    print('width', width)
    # requires 25 for each oncogene column
    onco_heat_end = width - 50
    #  ===============================
    #  Set x-axis proportions
    #  ===============================
    start = 0.0
    onco_end = onco_heat_end / width
    oncogene_start = (width - 49)/width
    oncogene_end = (width - 26)/width
    suppressor_start = (width - 25)/width
    suppressor_end = 1.0
    layout = {
        'bargap' : 0.05,
        'height' : height,
        'width': width,
        'paper_bgcolor' : 'rgba(255,255,255,1)',
        'plot_bgcolor' : 'rgba(255,255,255,1)',
        'legend' : {'traceorder' : 'grouped'},
        'barmode' : 'stack',
        'font': {
            'family': 'Arial',
            'size': 7
        },
        'title': '<b>Oncoprint</b> ',
        'xaxis': {
            'domain': [0, onco_end],
            'title': '<b>Patient</b>',
            'zeroline': True,
            'tickangle' : 90,
            'automargin' : True
        },
#        'xaxis2': {'domain': [heatmap_len + heatmap_gap_len,
#                              heatmap_len + heatmap_gap_len + gene_count_len],
#                    'title': '<b>Count</b>'},
        'xaxis4': {'domain': [oncogene_start,
                              oncogene_end],
                    'title': '<b></b>',
                    'tickangle' : 90,
                    'ticks' : '',
                    'showticklabels' : False
        },
        'xaxis5': {'domain': [suppressor_start,
                              suppressor_end],
                    'title': '<b>Role</b>',
                    'tickangle' : 90,
                    'ticks' : '',
                    'showticklabels' : False
        }
    }
    
    #  ===============================
    #  Set y-axis proportions
    #  ===============================
    start = 0.0
    increment = 0.025
    #  ===============================
    #  Layout custom tracks
    #  ===============================
    for num, category in enumerate(patient_meta_data.columns):
        if category != 'default':
            if num == 0:
                yaxis = 'yaxis'
            else:
                yaxis = 'yaxis' + str(num + 1)
            if onco_plot_components.category_continuous[category]:
                meta_row_end = start + increment
                layout[yaxis] = {'domain': [start, meta_row_end],
                                'title': ' '}
            else:
                meta_row_end = start + increment
                layout[yaxis] = {'domain' : [start, meta_row_end],
                                'showgrid' : False,
                                'tickvals' : [0.5],
                                'ticktext' : ['<b>' + str(category) + '</b>'],
                                'title': ' '}
            start += increment
    #  ===============================
    #  Set heatmap y-axis proportions
    #  ===============================
    heatmap_start = start + 0.0025
    heatmap_end = 0.91
    burden_start = heatmap_end + 0.0025 # y-axis domain for burden
    burden_end = 1.0
    layout['yaxis' + str(num + 2)] = {
                'dtick' : 1,
                'autorange' : 'reversed',
                'domain': [heatmap_start , heatmap_end],
                'title': '<b>Gene</b>',
                'zeroline': True,
                'automargin' : True
            }
    layout['yaxis' + str(num + 3)] = {'domain': [burden_start, burden_end],
                                        'title': '<b>Count</b>'}
    return layout


def draft(data, sorted_complex_heatmap, meta_data, patient_meta_data, onco_plot_components, kind_colors_filename=False):
    '''
        Compose oncoplot
        meta_data include informatino about each gene in the oncoprint
        patient_meta_data includes information about each sample_id
    '''
    ys = [x + 1 for x in range(len(patient_meta_data.columns))] + [len(patient_meta_data.columns) + 1, len(patient_meta_data.columns) + 2]
    #  ===============================
    #  Central plots
    #  ===============================
    heat_map = make_heat_map(data, meta_data, onco_plot_components.make_color_range(data), ys)
    over_lay_moderate = make_overlay_moderate(onco_plot_components.moderate_coordinates.sample_id,
                                    onco_plot_components.moderate_coordinates.gene, ys,
                                    onco_plot_components.onco_colors['MODERATE'], meta_data)
    over_lay_high = make_overlay_high(onco_plot_components.high_coordinates.sample_id,
                                    onco_plot_components.high_coordinates.gene, ys,
                                    onco_plot_components.onco_colors['HIGH'], meta_data)
    over_lay_hover = make_overlay_hover(onco_plot_components.all_coordinates.sample_id,
                                        onco_plot_components.all_coordinates.gene, ys, meta_data)
    mutation_burdens = []
    vars = []
    for sample_id in sorted_complex_heatmap.columns:
        all_vars = [vars for vars in sorted_complex_heatmap[sample_id].to_list() if isinstance(vars, str)]
        for var in all_vars:
            if not len(var.split(';')[1:]) == 0:
                vars += var.split(';')[1:]
    for var in set(vars):
        #adjustment required to make legend HIGH to HIGH IMPACT
        if var == 'MODERATE' or var == 'HIGH':
            var = var + ' IMPACT'
        mutation_burdens.append(make_mutation_burden(data, sorted_complex_heatmap, var,
                                                     onco_plot_components.onco_types, ys))
#    gene_prevalences = []
#    for var in set(vars):
#        gene_prevalences.append(make_gene_prevalences(data, sorted_complex_heatmap, var, onco_plot_components.onco_types, ys))
#    fig_data = [heat_map, over_lay_moderate, over_lay_high] + mutation_burdens + gene_prevalences
    fig_data = [heat_map, over_lay_moderate, over_lay_high, over_lay_hover] + mutation_burdens
    #  ===============================
    #  Draw Cancer gene census Tier and Custom tracks
    #  ===============================
#    cancer_gene_censuses = []
#    tiers = ['1', '2']
#    for tier in tiers:
#        cancer_gene_censuses.append(make_cancer_gene_census(meta_data,
#                                                            tier,
#                                                            onco_plot_components.tier_colors, ys))
#    fig_data += cancer_gene_censuses
    #  ===============================
    #  Draw Cancer gene census Tier and Custom tracks
    #  ===============================
    cancer_gene_censuses = []
    xaxis_list = ['x4', 'x5', 'x6']
    for i, role in enumerate(['oncogene', 'suppressor']):
        cancer_gene_censuses.append(make_role(meta_data,
                                              role=role,
                                              role_colors=onco_plot_components.role_colors,
                                              ys=ys,
                                              xaxis=xaxis_list[i]))
    fig_data += cancer_gene_censuses
    customs = []
    for y_num, category in enumerate(patient_meta_data.columns):
        if category != 'default':
            kinds = set([kind for kind in patient_meta_data[category] if not kind == ''])
            onco_plot_components.get_kind_colors(kinds, category)
            yname = 'y' + str(ys[y_num])
            if not onco_plot_components.continuous:
                for num, kind in enumerate(kinds):
                    customs.append(make_custom(patient_meta_data, kind,
                                               onco_plot_components.kind_colors[kind], yname,
                                               category))
            else:
                customs.append(make_custom_continuous(patient_meta_data,
                                                      onco_plot_components.range, yname,
                                                      category))
    onco_plot_components.record_kind_colors(kind_colors_filename)

    fig_data += customs
    layout = draft_layout(patient_meta_data, onco_plot_components)
    #  ===============================
    #  Make figure
    #  ===============================
    fig = go.Figure(data=fig_data, layout=layout)
    num_samples = len(onco_plot_components.patients)
    if num_samples < 3:
        legend_x = 3.0
    elif num_samples < 4:
        legend_x = 2.0
    elif num_samples < 10:
        legend_x = 1.9
    else:
        legend_x = 2.0013 * num_samples**(-0.1347)
    fig.layout.legend.x = legend_x
    fig.layout.legend.y = 0.5
    fig.layout.legend.xanchor = 'right'
    fig.layout.legend.yanchor = 'middle'
    fig.update_xaxes(tickangle=45)
    fig.update_layout(margin = dict(t=20,r=75,b=5,l=5))
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    print(fig.layout['width'])
    print('legend_x', legend_x, 'width', fig.layout['width'], 'height', fig.layout['height'])
    return fig


def plot(fig, file):
    '''
        Write the figure to an html file
    '''
    po.plot(fig, filename=file, auto_open=False)



