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
            #hovertext.append(text)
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
        'hoverinfo' : 'text',
        'name' : 'CNV',
        'text' : make_hover_cnv(meta_data),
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
    traceZ = {
        'x': mod_xs,
        'y': mod_ys,
        'mode' : 'markers',
        'marker' : {"size": 10,
                    'color' : color,
                    'symbol' : 'square',
                    'line': {
                        'width': 0.5,
                        'color':'white'
                    }
        },
        'fillcolor' : color,
        'hoverlabel' : {'namelength' : -1},
        'hoverinfo' : 'text',
        'text' : make_hover(mod_xs, mod_ys, meta_data),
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
    traceZ = {
        'x': high_xs,
        'y': high_ys,
        'mode' : 'markers',
        'marker' : {'size': 10,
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
        'hoverinfo' : 'text',
        'text' : make_hover(high_xs, high_ys, meta_data),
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


def draft_layout(patient_meta_data, onco):
    '''
    # use 75% of y for heatmap
    # use 20% of space for counts and patient_meta_data
    # where each patient_meta_data gets half the space the counts get
    '''
    increment = 0.10 / (len(patient_meta_data.columns) + 2)
    start = 0.0
    #  ===============================
    #  Layout X-axis for Central plots and Cancer gene census
    #  ===============================
    #if len(onco.patients) < 10:
    #    heatmap_len = heatmap_len * len(onco.patients)
    heatmap_gap_len = 0.005
    #gene_count_len = 0.1
    #gene_count_gap_len = 0.01
    #tier_bar_len = 0.03
    height = len(onco.genes) * 48
    width = (20.0 * (len(onco.patients) + 4)) + 250 # add 4 columns for onco role info
    onco_end = (1-(200.0/width))
    #  ===============================
    #  Adjust for extra barplots
    #  ===============================
    per_patient = onco_end / (len(onco.patients) + 7.0)
    role_len = (per_patient * 6)
    onco_end -= role_len
    oncogene_start = onco_end + (per_patient * 1)
    suppressor_start = oncogene_start + (per_patient * 1.5)
    fusion_start = suppressor_start + (per_patient * 1.5)
    layout = {
        'bargap' : 0.05,
        'height' : height,
        'width': width + 20,
        'paper_bgcolor' : 'rgba(255,255,255,1)',
        'plot_bgcolor' : 'rgba(255,255,255,1)',
        'legend' : {'traceorder' : 'grouped'},
        'barmode' : 'stack',
        'font': {
            'family': 'Arial',
            'size': 9
        },
        'title': '<b>Oncoplot</b> ',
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
                              oncogene_start + (per_patient * 1.5)],
                    'title': '<b></b>',
                    'tickangle' : 90,
                    'ticks' : '',
                    'showticklabels' : False
        },
        'xaxis5': {'domain': [suppressor_start,
                              suppressor_start + (per_patient * 1.5)],
                    'title': '<b>Role</b>',
                    'tickangle' : 90,
                    'ticks' : '',
                    'showticklabels' : False
        },
        'xaxis6': {'domain': [fusion_start,
                              fusion_start + (per_patient * 1.5)],
                    'title': '<b></b>',
                    'tickangle' : 90,
                    'ticks' : '',
                    'showticklabels' : False
        }
    }
    #  ===============================
    #  Layout custom tracks
    #  ===============================
    for num, category in enumerate(patient_meta_data.columns):
        if category != 'default':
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
    heatmap_start = start + 0.005
    heatmap_end = heatmap_start + 0.88
    layout['yaxis' + str(num + 2)] = {
                'dtick' : 1,
                'autorange' : 'reversed',
                'domain': [heatmap_start , heatmap_end],
                'title': '<b>Gene</b>',
                'zeroline': True,
                'automargin' : True
            }
    burden_start = heatmap_end
    burden_end = 1
    layout['yaxis' + str(num + 3)] = {'domain': [burden_start, burden_end],
                                        'title': '<b>Count</b>'}
    return layout


def draft(data, sorted_complex_heatmap, meta_data, patient_meta_data, onco):
    '''
        Compose oncoplot
    '''
    ys = [x + 1 for x in range(len(patient_meta_data.columns))] + [len(patient_meta_data.columns) + 1, len(patient_meta_data.columns) + 2]
    #  ===============================
    #  Central plots
    #  ===============================
    heat_map = make_heat_map(data, meta_data, onco.make_color_range(data), ys)
    over_lay_moderate = make_overlay_moderate(onco.moderate_coordinates.sample_id,
                                    onco.moderate_coordinates.gene, ys,
                                    onco.onco_colors['MODERATE'], meta_data)
    over_lay_high = make_overlay_high(onco.high_coordinates.sample_id,
                                    onco.high_coordinates.gene, ys,
                                    onco.onco_colors['HIGH'], meta_data)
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
        mutation_burdens.append(make_mutation_burden(data, sorted_complex_heatmap, var, onco.onco_types, ys))
#    gene_prevalences = []
#    for var in set(vars):
#        gene_prevalences.append(make_gene_prevalences(data, sorted_complex_heatmap, var, onco.onco_types, ys))
#    fig_data = [heat_map, over_lay_moderate, over_lay_high] + mutation_burdens + gene_prevalences
    fig_data = [heat_map, over_lay_moderate, over_lay_high] + mutation_burdens
    #  ===============================
    #  Draw Cancer gene census Tier and Custom tracks
    #  ===============================
#    cancer_gene_censuses = []
#    tiers = ['1', '2']
#    for tier in tiers:
#        cancer_gene_censuses.append(make_cancer_gene_census(meta_data,
#                                                            tier,
#                                                            onco.tier_colors, ys))
#    fig_data += cancer_gene_censuses
    #  ===============================
    #  Draw Cancer gene census Tier and Custom tracks
    #  ===============================
    cancer_gene_censuses = []
    xaxis_list = ['x4', 'x5', 'x6']
    for i, role in enumerate(['oncogene', 'suppressor']):
        cancer_gene_censuses.append(make_role(meta_data,
                                              role=role,
                                              role_colors=onco.role_colors,
                                              ys=ys,
                                              xaxis=xaxis_list[i]))
    fig_data += cancer_gene_censuses
    customs = []
    for y_num, category in enumerate(patient_meta_data.columns):
        if category != 'default':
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
    fig.update_xaxes(tickangle=45)
    fig.update_layout(margin = dict(t=20,r=5,b=5,l=5))
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    return fig


def plot(fig, file):
    '''
        Write the figure to an html file
    '''
    po.plot(fig, filename=file, auto_open=False)



