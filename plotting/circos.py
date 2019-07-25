import sys
import logging as log
import plotly.offline as po
import numpy as np
import plotly.figure_factory as ff
import plotly.graph_objects as go
import webcolors
import pandas as pd
import string
import re

import prep_vcf
import prep
import plot

#  ======================
#  mapping on a circle
#  ======================


def moduloAB(x, a, b):
    '''
    maps a real number onto the unit circle identified with
    the interval [a,b), b-a=2*PI
    '''
    if a >= b:
        raise ValueError('Incorrect interval ends')
    y = (x-a) % (b-a)
    return y+b if y<0 else y+a


def test_2PI(x):
    '''
    Test that x is on the unit circle
    '''
    return 0 <= x < (2 * np.pi)


def get_ideogram_interval(len_on_unit_circ, gap):
    '''
    Returns angular coordiantes for the chromosome
    by adding starts and leaving room for gaps
    '''
    ideo_ends = []
    left = 0
    for k in range(len(len_on_unit_circ)):
        right = left + len_on_unit_circ[k]
        ideo_ends.append([left, right])
        left = right + gap
    return ideo_ends


def make_ideogram_arc(radius, phi, a=50):
    '''
    # R is the circle radius
    # phi is the list of ends angle coordinates of an arc
    # a is a parameter that controls the number of points to be evaluated on an arc
    '''
    if not test_2PI(phi[0]) or not test_2PI(phi[1]):
        phi=[moduloAB(t, 0, 2 * np.pi) for t in phi]
    length=(phi[1]-phi[0])% 2 * np.pi
    nr = 5 if length <= np.pi/4 else int(a*length/np.pi)

    if phi[0] < phi[1]:
        theta = np.linspace(phi[0], phi[1], nr)
    else:
        phi = [moduloAB(t, -np.pi, np.pi) for t in phi]
        theta = np.linspace(phi[0], phi[1], nr)
    return radius * np.exp(1j * theta)


def map_loci(position, radius, genome_length, clockwise=False):
    '''
        Maps a location in the genome onto the unit circle
    '''
    pos = loc_on_unit_circle(position, genome_length, clockwise=clockwise)
    z = radius * np.exp(1j * pos)
    return z


def make_ideo_shape(path, fill_color, line_color=False, width=0.45):
    '''
    Make ideogram shape
    line_color is the color of the shape boundary
    fill_color is the color assigned to an ideogram
    '''
    if not line_color:
        line_color = fill_color
    return  dict(
                  line=dict(
                  color=line_color,
                  width=width
                 ),

            path = path,
            type = 'path',
            fillcolor = fill_color,
            layer = 'below'
        )
#  ======================
#  Make SV chords
#  ======================

# Set the radius of Bézier control point, $b_1$, for each ribbon associated to a diagonal data entry
radii_sribb = [0.4, 0.30, 0.35, 0.39, 0.12]


def control_pts(angle, radius):
    '''
        # angle is a  3-list containing angular coordinates of the control points b0, b1, b2
        # radius is the distance from b1 to the  origin O(0,0)
        '''
    if len(angle)!=3:
        log.error('angle must have len =3')
    b_cplx = np.array([np.exp(1j * angle[k]) for k in range(3)])
    b_cplx[1] = radius * b_cplx[1]
    points = [(b_cplx.real[i], b_cplx.imag[i]) for i in range(len(b_cplx.real))]
    return points


def ctrl_rib_chord(l, r, radius):
    '''
        # this function returns a 1-list containing control polygons of the two quadratic Bezier
        #curves that are opposite sides in a ribbon
        #l (r) the list of angular variables of the ribbon arc ends defining
        #the ribbon starting (ending) arc
        # radius is a common parameter for both control polygons
        '''
    return control_pts([l, (l + r)/2, r], radius)



def make_q_bezier(b):
    '''
        # defines the Plotly SVG path for a quadratic Bezier curve defined by the
        #list of its control points
        '''
    if len(b)!=3:
        log.error('control polygon must have 3 points')
    A, B, C=b
    return 'M '+str(A[0])+',' +str(A[1])+' '+'Q '+\
        str(B[0])+', '+str(B[1])+ ' '+\
        str(C[0])+', '+str(C[1])


def make_rib_hover(l, r, color, text, radius=0.2, width=0.10):
    '''
        Makes annotation for ribbon connecting subarcs in two distinct ideograms
        l and r represents the opposite arcs in the ribbon
        line_color is the color of the shape boundary
        '''
    ideograms = []
    polygon = ctrl_rib_chord(l,r, radius)
    for x,y in [polygon[0], polygon[2]]:
        ideograms.append(go.Scatter(x=[x],
                                    y=[y],
                                    mode = 'lines',
                                    legendgroup='TRA',
                                    line ={'color' : color,
                                    'shape' : 'spline',
                                    'width' : width},
                                    text=text,
                                    hoverinfo='text'
                                    )
                         )
    return ideograms


def plot_point(position, genome_length, name, color, text, radius=0.2,
               width=0.25, clockwise=False):
    '''
        Makes a point on a circle a given distance from the plot center.
    '''
    ideograms = []
    z = map_loci(position, radius, genome_length, clockwise=clockwise)
    ideograms.append(go.Scatter(x=[z.real],
                                y=[z.imag],
                                mode='markers',
                                legendgroup=name,
                                marker = dict(
                                              size = 4,
                                              color = color
                                              ),
                                text=text,
                                name=name,
                                hoverinfo='text'
                                )
                     )
    return ideograms



def make_rib(l, r, line_color, fill_color, radius=0.2):
    '''
        Makes a ribbon connecting subarcs in two distinct ideograms
        l and r represents the opposite arcs in the ribbon
        line_color is the color of the shape boundary
        fill_color is the fill color for the ribbon shape
        '''
    polygon = ctrl_rib_chord(l,r, radius)
    b = polygon
    back_polygon = ctrl_rib_chord(r,l, radius)
    c = polygon
    return  dict(
                 line=dict(
                           color=line_color, width=2.0
                           ),
                 path = make_q_bezier(b) + make_q_bezier(c),
                 type='path',
                 fillcolor=fill_color,
                 layer='below'
                 )

#  ======================
#  Gather Genomic information
#  ======================


class Ideo_values(object):
    
    def __init__(self, results):
        '''
            Prep generic data for circos rings
            Find locations on the unit circle for chroms and gaps
        '''
        self.chroms = list(results.chroms)
        self.formatted_chroms = list(results.formatted_chroms)
        self.chrom_lengths = list(results.lengths)
        self.genome_length =  results.running_lengths[-1]
        self.clockwise = results.clockwise
        #set the gap between two consecutive ideograms
        self.gap_percent = 0.001
        self.gap = 2 * np.pi * self.gap_percent
        self.gap_in_bp = self.genome_length * self.gap_percent
        self.running_lengths = list(results.running_lengths)
        self.running_lengths_minus = []
        for i, length in enumerate(results.running_lengths):
            self.running_lengths_minus.append(length - (self.gap_in_bp * i))
        self.genome_length_plot = self.running_lengths_minus[-1]
        self.cumulative_pos_dict = dict(zip(self.chroms, self.running_lengths))
        self.chrom_length_dict = dict(zip(self.chroms, self.chrom_lengths))
        self.cnv_data = results.cnv_data.copy()
        self.sv_data_high = results.sv_data_high.copy()
        self.sv_data_high = self.sv_data_high[(self.sv_data_high.chr1.isin(self.chroms))].copy()
        self.sv_data_high = self.sv_data_high[(self.sv_data_high.chr2.isin(self.chroms))].copy()
        self.adjust_log2copyRatio()
        self.amp_data = self.cnv_data[(self.cnv_data['log2'] > 0.2 )].copy()
        self.del_data = self.cnv_data[(self.cnv_data['log2'] < -0.2 )].copy()
        self.sv_data_high_tra = self.sv_data_high[(self.sv_data_high.type == 'TRA')]
        self.sv_data_high_inv = self.sv_data_high[(self.sv_data_high.type == 'INV')]
        self.sv_data_high_dup = self.sv_data_high[(self.sv_data_high.type == 'DUP')]
        self.sv_data_high_del = self.sv_data_high[(self.sv_data_high.type == 'DEL')]
        self.number_chroms = np.ones(len(results.chroms))
        self.segment_fract = self.chrom_lengths / self.genome_length
        #        self.segment_fract = np.array([1 - len for len in self.segment_fract])
        self.len_on_unit_circ =  2 * np.pi * self.segment_fract
        # adjust for breaks
        self.len_on_unit_circ -=  self.gap * self.number_chroms
        self.cumulative_pos_unit_circ = dict(zip(self.chroms, self.len_on_unit_circ))
        
        self.chrom_range = (1.0, 1.15)
        self.inv_bp_range = (1.16, 1.26)
        self.del_bp_range = (1.27, 1.37)
        self.amp_bp_range = (1.38, 1.48)
        self.mut_range = (1.49, 1.59)
        self.del_range = (1.60, 1.75)
        self.amp_range = (1.76, 1.91)
#        self.del_feat_range = (1.30, 1.40) # always add 1
#        self.amp_feat_range = (1.44, 1.54)
        self.karyotype = results.karyotype
        self.parse_karyotype()
        self.chrom_colors = ['rgb(153,102,0)',
                             'rgb(102,102,0)',
                             'rgb(153,153,30)',
                             'rgb(204,0,0)',
                             'rgb(255,0,0)',
                             'rgb(255,0,204)',
                             'rgb(255,204,204)',
                             'rgb(255,153,0)',
                             'rgb(255,204,0)',
                             'rgb(255,255,0)',
                             'rgb(204,255,0)',
                             'rgb(0,255,0)',
                             'rgb(53,128,0)',
                             'rgb(0,0,204)',
                             'rgb(102,153,255)',
                             'rgb(153,204,255)',
                             'rgb(0,255,255)',
                             'rgb(204,255,255)',
                             'rgb(153,0,204)',
                             'rgb(204,51,255)',
                             'rgb(204,153,255)',
                             'rgb(102,102,102)',
                             'rgb(153,153,153)',
                             'rgb(153,153,153)',
                             'rgb(204,204,204)',
                             'rgb(204,204,204)',
                             'rgb(204,204,153)',
                             'rgb(204,204,153)',
                             'rgb(121,204,61)',
                             'rgb(255,255,255)']
        self.chrom_color_dict = dict(zip(self.chroms, self.chrom_colors))
        self.chrom_color_dict['Key'] = 'rgb(255,255,255)' # last is for key
    
    
    def adjust_for_gap(self, pos, chrom):
        '''
            Adjust a point based on the gap added to the circos plot.
        '''
        pos = pos - ((float(pos) / self.chrom_length_dict[chrom]) * self.gap_in_bp)
        return pos + self.cumulative_pos_dict[chrom]
    
    def create_fig(self, layers, layout):
        '''
            Make a plotly offline figure our of all layers of the plot
        '''
        fig = go.Figure(layers, layout=layout)
        return fig
    
    
    def create_html(self, fig):
        '''
            Get div for fig
        '''
#        po.plot(fig, filename=filename, auto_open=False)
        circos_div = po.plot(fig,
                             include_plotlyjs=False,
                             output_type='div',
                             config={'modeBarButtonsToRemove':
                             ['sendDataToCloud',
                              'toggleSpikelines',
                              'hoverCompareCartesian',
                              'zoom2d',
                              'zoomIn2d',
                              'zoomOut2d',
                              'autoScale2d',
                              'resetScale2d',
                              'select2d',
                              'lasso2d']},
                             auto_open=False)
        circos_div = re.sub(r'\n\s+' , '\n', circos_div)
        div_list = circos_div.split('</div>')
        div = '\n' + div_list[0].strip() + '</div>\n'
        script = '\n' + div_list[1].split('<div')[-1] + '\n'
        return script, div
    
    
    def plot_key(self):
        '''
            plot alphabet chracters for key.
        '''
        key_names = ['Translocations', 'Cytogenetic ideogram', 'Inversions', 'Deletions',
                     'Amplifications', 'SNP/INDELs', 'CNV Deletions', 'CNV Amplifications']
        ideograms = []
        string.ascii_uppercase
        ring_ranges = [[self.chrom_range[0] - 0.1], self.chrom_range,
                       self.inv_bp_range, self.del_bp_range,
                       self.amp_bp_range, self.mut_range,
                       self.del_range, self.amp_range]
        keys = list(string.ascii_uppercase)[0:len(ring_ranges)]
        position = self.running_lengths[-1] - ((self.running_lengths[-1] - self.running_lengths[-2]) / 2.0)
        xs = []
        ys = []
        ring_ranges = [ring_range[0] + 0.08 for ring_range in ring_ranges]
        for radius in ring_ranges:
            z = map_loci(position, radius, self.genome_length, clockwise=self.clockwise)
            xs.append(z.real)
            ys.append(z.imag)
        position = self.running_lengths[-1] - ((self.running_lengths[-1] - self.running_lengths[-2]) / 2.0)
        pos = loc_on_unit_circle(position, self.genome_length, clockwise=self.clockwise)
        for i, radius in enumerate(ring_ranges):
            ideograms.append(go.Scatter(
                                        x=[xs[i]],
                                        y=[ys[i]],
                                        mode='text',
                                        legendgroup='CHROMS',
                                        text=keys[i],
                                        name=key_names[i],
                                        hoverinfo='name',
                                        textposition='bottom center'
                                        ))
        return ideograms
    
    
    def plot_chroms(self):
        '''
            plot chroms name.
        '''
        ideograms = []
        radius = start = self.amp_range[1] + 0.15
        for i, chrom in enumerate(self.formatted_chroms):
            middle = (self.running_lengths[i + 1] - self.running_lengths[i])/2.0
            start = middle - (middle * self.gap_percent)
            start = start + self.running_lengths[i]
            z = map_loci(start, radius, self.genome_length, clockwise=self.clockwise)
            ideograms.append(go.Scatter(x=[z.real],
                                        y=[z.imag],
                                        legendgroup='CHROMS',
                                        mode='text',
                                        text=[chrom],
                                        textposition='middle center',
                                        hoverinfo='skip'
                                        )
                             )
        return ideograms
                                                   
                                                   
    def parse_karyotype(self):
        '''
        # Chrom portion of karyotype
        #    chr_band :  chromosome
        #    dash_parent_chr : only dash
        #    ID :  is the identifier used in data files
        #    LABEL :  text that will appear next to the ideogram on the image
        #    start : the size of the chromosome
        #    end : the size of the chromosome
        # Band portion of karyotype
        #    chr_band :  band
        #    dash_parent_chr :  id of the parent chromosome
        '''
        self.circos_data = pd.read_csv(self.karyotype, sep=' ', header=None,
                       dtype={'ID': str}, comment='#',
                       names=['chr_band', 'dash_parent_chr', 'ID', 'LABEL', 'START', 'END', 'COLOR'])

        self.chrom_data = self.circos_data[(self.circos_data.dash_parent_chr == '-')].copy()
        self.band_data = self.circos_data[(self.circos_data.dash_parent_chr != '-')].copy()
        self.opacity = '0.2'
        self.band_colors = {'gpos100' : 'rgba(0,0,0,' +  self.opacity + ')',
                            'gpos' : 'rgba(0,0,0,' +  self.opacity + ')',
                            'gpos75' : 'rgba(130,130,130,' +  self.opacity + ')',
                            'gpos66' : 'rgba(160,160,160,' +  self.opacity + ')',
                            'gpos50' : 'rgba(200,200,200,' +  self.opacity + ')',
                            'gpos33' : 'rgba(210,210,210,' +  self.opacity + ')',
                            'gpos25' : 'rgba(200,200,200,' +  self.opacity + ')',
                            'gvar' : 'rgba(220,220,220,' +  self.opacity + ')',
                            'gneg' : 'rgba(255,255,255,' +  self.opacity + ')',
                            'acen' : 'rgba(217,47,39,' +  self.opacity + ')',
                            'stalk' : 'rgba(100,127,164,' +  self.opacity + ')'}
    

    def adjust_log2copyRatio(self):
        '''
        '''
        self.cnv_data['plot_copyRatio'] = self.cnv_data['log2'].copy()
        self.cnv_data.loc[(self.cnv_data['plot_copyRatio'] >= 3), 'plot_copyRatio'] = 3
        self.cnv_data.loc[(self.cnv_data['plot_copyRatio'] <= -3), 'plot_copyRatio'] = -3

    
    def make_color_sv(self, row, type, chrom=False):
        '''
        Make text for an SV breakpoint value.
        '''
        if chrom:
            return self.chrom_color_dict[row[1].chr1]
        colors = {'++' : '#6F2DBD',
                    '--' : '#B298DC',
                    '+-' : '#B9FAF8',
                    '-+' : '#7CAE7A'}
        annotations =  {result.split('=')[0]: result.split('=')[-1] for result in row[1]['info'].split(';')}
        pair_strand = row[1].strand1 + row[1].strand2
        return colors[pair_strand]

#  ======================
#  Draft plot objects
#  ======================


def pos_to_circos(log2copyRatio, log2copyRatio_range,
                  feat_range, amplification=False, line_width=0.01):
    '''
    Convert log2copyRatio to circos coordinates
    '''
    span = feat_range[1] - feat_range[0] - line_width
    log2copyRatio_span = abs(log2copyRatio_range[1] - log2copyRatio_range[0])
    log2copyRatio_frac = abs(log2copyRatio) / log2copyRatio_span
    if amplification:
        arc_start = feat_range[0] + (log2copyRatio_frac * span)
    else:
        arc_start = feat_range[1] - (log2copyRatio_frac * span)
    arc_end = arc_start + line_width
    return [arc_start, arc_end]


def make_layout(title, plot_size, upper=1.2, lower=-1.2):
    '''
    Make circos diagram layout
    '''
    axis = {'showline' : False, # hide axis line, grid, ticklabels and  title
            'zeroline' : False,
            'showgrid' : False,
            'range' : (lower, upper),
            'showticklabels' : False,
            'title' : '',
            'fixedrange': True}
    return go.Layout(title=title,
                     xaxis=axis,
                     yaxis=axis,
                     height=plot_size,
                     width=plot_size,
                     paper_bgcolor='rgba(255,255,255,1)',
                     plot_bgcolor='rgba(255,255,255,1)',
#                     scaleanchor = "x",
#                     domain = [0, 0.45],
                     showlegend=False,
                     autosize=True,
                     margin={'t' : 25,
                     'b' : 25,
                     'l' : 25,
                     'r' : 25},
                     hovermode='closest',
                     shapes=[]# to this list one appends below the dicts defining the ribbon,
                     #respectively the ideogram shapes
                     )



def make_text_sv(row, type):
    '''
        Make text for an SV breakpoint value.
    '''
    annotations =  {result.split('=')[0]: result.split('=')[-1] for result in row[1]['info'].split(';')}
    annotation = {'type' : type,
                    'pair strand' : row[1].strand1 + row[1].strand2}
    if 'COSMIC' in annotations:
        annotation['COSMIC'] = 'True'
    if 'DisruptL' in annotations:
        annotation['disrupted'] = annotations['DisruptL'].split(',')
        annotation['disrupted'] += annotations['DisruptR'].split(',')
    if 'Cancer_census' in annotations:
        annotation['CGC'] = annotations['Cancer_census'].split(',')
    return make_text(annotation)


def make_breakpoint(data, color,
                    layout, ideo,
                    type,
                    width=0.25,
                    opacity=0.7,
                    arc_start=1.0,
                    arc_end=1.1,
                    clockwise=False):
    '''
        Plot transparent connector and endpoints for breakpoints.
    '''
    ideograms=[]
    arc_range = pos_to_circos(50,
                              log2copyRatio_range=[0, 100],
                              feat_range=[arc_start, arc_end])
    bp_start = pos_to_circos(20,
                           log2copyRatio_range=[0, 100],
                           feat_range=[arc_start, arc_end])
    bp_end = pos_to_circos(80,
                           log2copyRatio_range=[0, 100],
                           feat_range=[arc_start, arc_end])
    for row in data.iterrows():
        start = ideo.adjust_for_gap(row[1].start1, row[1].chr1)
        end = ideo.adjust_for_gap(row[1].start2, row[1].chr2)
        if clockwise:
            r = loc_on_unit_circle([start], ideo.genome_length, clockwise=clockwise)
            l = loc_on_unit_circle([end], ideo.genome_length, clockwise=clockwise)
        else:
            l = loc_on_unit_circle([start], ideo.genome_length, clockwise=clockwise)
            r = loc_on_unit_circle([end], ideo.genome_length, clockwise=clockwise)
        text = make_text_sv(row, type=type)
        line_start = arc_start + (arc_start - arc_end)
#        print([l, r])
#        print([l[0], r[0]])
        ideo_rib, layout = make_cnv([[l[0], r[0]]],
                                    [alpha(color, opacity)],
                                    layout,
                                    name='Breakpoints',
                                    text=text,
                                    width=0.25,
                                    arc_start=arc_range[0],
                                    arc_end=arc_range[1])
        ideograms += ideo_rib
        ideo_rib, layout = make_cnv([[l[0], l[0] + 0.002]],
                                    [color],
                                    layout,
                                    name='Breakpoints',
                                    text=text,
                                    width=0.25,
                                    arc_start=bp_start[0],
                                    arc_end=bp_end[0])
        ideograms += ideo_rib
        ideo_rib, layout = make_cnv([[r[0], r[0] + 0.002]],
                                    [color],
                                    layout,
                                    name='Breakpoints',
                                    text=text,
                                    width=0.25,
                                    arc_start=bp_start[0],
                                    arc_end=bp_end[0])
        ideograms += ideo_rib
    return ideograms, layout




def make_cnv(ideo_intervals, colors,
             layout, name,
             chroms=False, text=False, width=0.25,
             arc_start=1.0,
             arc_end=1.1,
             clockwise=False):
    '''
        Make an arc on the ideogram for a type of variant.
    '''
    if clockwise:
        ideo_intervals = flip_intervals(ideo_intervals, 2 * np.pi)
    ideograms=[]
    for k in range(len(ideo_intervals)):
        if chroms:
            color = colors[chroms[k]]
        else:
            color = colors[k]
        z = make_ideogram_arc(arc_end, ideo_intervals[k])
        zi = make_ideogram_arc(arc_start, ideo_intervals[k])
        m = len(z)
        n = len(zi)
        ideograms.append(go.Scatter(x=z.real,
                                    y=z.imag,
                                    mode = 'lines',
                                    legendgroup=name,
                                    line ={'color' : color,
                                    'shape' : 'spline',
                                    'width' : width},
                                    name=name,
                                    text=text,
                                    hoverinfo='text'
                                    )
                         )

        path='M '
        for s in range(m):
            path+=str(z.real[s])+', '+str(z.imag[s])+' L '

        Zi=np.array(zi.tolist()[::-1])

        for s in range(m):
            path+=str(Zi.real[s])+', '+str(Zi.imag[s])+' L '
        path+=str(z.real[0])+' ,'+str(z.imag[0])
        layout['shapes'] += (make_ideo_shape(path, line_color=color,
                                             fill_color=color),)
    return ideograms, layout


def flip_clock(positions, genome_length):
    '''
        Make values run cockwise around the circle
    '''
    positions = genome_length - positions
    positions = positions + (genome_length/4)
    return positions


def flip_intervals(intervals, genome_length):
    '''
        Flip position and flip start and end to run
        counter clockwise.
    '''
    clockwise_intervals = []
    for interval in intervals:
        interval = flip_clock(np.array(interval), genome_length)
        clockwise_intervals.append([interval[1], interval[0]])
    return clockwise_intervals


def loc_on_unit_circle(positions, genome_length, clockwise=False):
    '''
    Get position on the circle from a point along the genome
    Takes cumulative position.
    '''
    if clockwise:
        positions = flip_clock(positions, genome_length)
    segment_fract = positions / genome_length
    len_on_unit_circ =  2 * np.pi * segment_fract
    return len_on_unit_circ


def alpha(genome_color, opacity):
    '''
    Change the alpha of a color
    '''
    assert genome_color.startswith('#'), 'Cannot add opacity to non-hex color'
    genome_color = list(np.array(webcolors.hex_to_rgb(genome_color))/255.0)
    genome_color = ','.join([str(i) for i in genome_color])
    return 'rgba(' + genome_color + ',' + str(opacity) + ')'


def make_text(dictionary):
    '''
    Generic fomatting of hover text.
    '''
    text = ''
    for key in dictionary.keys():
        if isinstance(dictionary[key], list):
            n = 3
            reduced = [value for value in dictionary[key] if not value == '']
            chunked_list = [reduced[i:i + n] for i in range(0, len(reduced), n)]
            if len(chunked_list) == 0:
                value = False
            value = '</br>'.join([str(','.join(result)) for result in chunked_list]) + '</br>'
        else:
            value = str(dictionary[key]) + '</br>'
        if value :
            text += '<b>' + str(key) + ': </b>' + value + '</br>'
    return text


def make_ring(ideo_intervals, genome_colors,
              layout,
              genome_length,
              chroms=False, width=10,
              opacity=False,
              arc_start=1.0,
              arc_end=1.1,
              hover=True,
              karyotype=False,
              clockwise=False):
    '''
    text = chroms[k]+'<br>'+'{}'.format(genome_colors[chroms[k]]),
    '''
    if clockwise:
        ideo_intervals = flip_intervals(ideo_intervals, 2 * np.pi)
    ideograms=[]
    last = len(ideo_intervals)
    for k in range(len(ideo_intervals)):
        if chroms:
            color = genome_colors[chroms[k]]
        else:
            color = genome_colors[k]
        if opacity:
            color = alpha(color, opacity)
        if not karyotype and k == (last - 1):
            color = '#FFFFFF'
        z = make_ideogram_arc(arc_end, ideo_intervals[k])
        zi = make_ideogram_arc(arc_start, ideo_intervals[k])
        m = len(z)
        n = len(zi)
        if hover:
            ideograms.append(go.Scatter(x=z.real,
                                        y=z.imag,
                                        mode = 'lines',
                                        legendgroup='CHROMS',
                                        line ={'color' : color,
                                        'shape' : 'spline',
                                        'width' : width},
                                        text = chroms[k],
                                        hoverinfo = 'text'
                                        )
                             )
        else:
            ideograms.append(go.Scatter(x=z.real,
                                        y=z.imag,
                                        mode = 'lines',
                                        hoverinfo="skip",
                                        legendgroup='CIRCOS',
                                        line ={'color' : color,
                                        'shape' : 'spline',
                                        'width' : width},
                                        )
                             )
        path='M '
        for s in range(m):
            path+=str(z.real[s])+', '+str(z.imag[s])+' L '

        Zi=np.array(zi.tolist()[::-1])

        for s in range(m):
            path+=str(Zi.real[s])+', '+str(Zi.imag[s])+' L '
        path += str(z.real[0])+' ,'+str(z.imag[0])
        layout['shapes'] += (make_ideo_shape(path, line_color=color,
                                             fill_color=color),)
    return ideograms, layout


#  ======================
#  Draft plot objects
#  ======================
