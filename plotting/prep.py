import numpy as np
import pysam
import pandas as pd
import itertools
import shlex
from collections import defaultdict
#import upsetplot




#  =================================
#  consequences to class (MAF-like) Processing
#  =================================

def set_frame_shift(type):
    '''
        Set the variant classification based on whether the variant is
        an insertion or a deletion.
    '''
    if type == 'DEL':
        variant_classification = 'Frame_Shift_Del'
    elif type == 'INS':
        variant_classification = 'Frame_Shift_Ins'
    else:
        variant_classification = False
    return variant_classification


def set_protein_altering(type, ref, alt):
    '''
        Set the variant classification based on whether the variant is
        an insertion or a deletion.
    '''
    inframe = False
    if abs(len(ref) - len(alt)) % 3 == 0:
        inframe = True
    if inframe:
        if type == 'DEL':
            variant_classification = 'In_Frame_Del'
        elif type == 'INS':
            variant_classification = 'In_Frame_Ins'
        else:
            variant_classification = False
    else:
        if type == 'DEL':
            variant_classification = 'Frame_Shift_Del'
        elif type == 'INS':
            variant_classification = 'Frame_Shift_Ins'
        else:
            variant_classification = False
    return variant_classification


def get_variant_classification(consequences, type, ref, alt):
    '''
        Convert VEP consequences to MAF variant_classification.
    '''
    consequences_to_class = {'intergenic_variant' : 'Silent',
                                'upstream_gene_variant' : 'Silent',
                                '5_prime_UTR_variant' : 'Silent',
                                'splice_acceptor_variant' : 'Splice_Site',
                                'splice_donor_variant' : 'Splice_Site',
                                'splice_region_variant' : 'Splice_Site',
                                'missense_variant' : 'Missense_Mutation',
                                'synonymous_variant' : 'Silent',
                                'frameshift_variant' : set_frame_shift(type),
                                'protein_altering_variant' : set_protein_altering(type, ref, alt),
                                'inframe_insertion' : 'In_Frame_Ins',
                                'inframe_deletion' : 'In_Frame_Del',
                                'stop_gained' : 'Nonsense_Mutation',
                                'stop_retained_variant' : 'Silent',
                                'stop_lost' : 'Nonstop_Mutation',
                                'intron_variant' : 'Silent',
                                '3_prime_UTR_variant' : 'Silent',
                                'downstream_gene_variant' : 'Silent',
                                'initiator_codon_variant' : 'Translation_Start_Site',
                                'regulatory_region_variant' : 'Silent',
                                'TF_binding_site_variant' : 'Silent',
                                'mature_miRNA_variant' : 'RNA',
                                'regulatory_region_ablation' : 'Silent',
                                'regulatory_region_amplification' : 'Silent',
                                'TFBS_ablation' : 'Silent',
                                'TFBS_amplification' : 'Silent',
                                'non_coding_transcript_variant' : 'Silent',
                                'NMD_transcript_variant' : 'Silent',
                                'incomplete_terminal_codon_variant' : 'Silent',
                                'non_coding_transcript_exon_variant' : 'RNA',
                                'transcript_ablation' : 'Splice_Site',
                                'transcript_amplification' : 'Silent',
                                'feature_elongation' : False,
                                'feature_truncation' : False,
                                'start_lost' : 'Translation_Start_Site',
                                'start_retained_variant' : 'Silent',
                                'coding_sequence_variant' : 'Missense_Mutation'
                            }
    variant_classifications = [consequences_to_class[consequences] for consequences in consequences.split('&') if consequences_to_class[consequences]]
    return ','.join(set(variant_classifications))


#  =================================
#  Generic SV Breakpoint Processing
#  =================================

class Breakpoint(object):
    """A Breakpoint is essentially a chromosomal coordinate with an
       orientation."""
    # MODIFY THIS TO CHANGE WITH GENOME
    def __init__(self, chrom, pos, strand, running_lengths, chroms):
        self.chrom = str(chrom)
        earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
        self.pos_original = int(pos)
        self.pos = int(pos) + earlier_bases[self.chrom]
        self.strand = strand

    def orientation(self):
        """Orientation, as determined by strand."""
        return {'+': 'T', '-': 'H'}.get(self.strand)

    def pos_scaled(self):
        """Position in Mb."""
        return self.pos / 1e6

    def __repr__(self):
        return "%s:%s(%s)" % (self.chrom,
                              str(self.pos_original),
                              self.orientation())

    # Allows "=="
    def __eq__(self, other):
        return self.__dict__ == other.__dict__
    # Allows set() to determine equality.
    def __hash__(self):
            return hash(self.__repr__())


class Fusion(object):
    """A Fusion is a pair of breakpoints."""
    def __init__(self, first_bp, second_bp):
        ordered = sorted([first_bp, second_bp],
                         key = lambda x: x.pos)
        self.bp1 = ordered[0]
        self.bp2 = ordered[1]
        # self.reads = reads  # Not used
        # self.gap = gap      # Not used

    def orientations(self):
        """Fusion type in TH/HT/HH/TT form."""
        return self.bp1.orientation() + self.bp2.orientation()

    def type(self):
        """
            Fusion type in D/TD/HH/TT form.
            Return Translocation if Chromosomes
            don't match.
            D, deletion-type
            TD, tandem duplication-type
            HH, head-to-head inverted
            TT, tail-to-tail inverted
        """
        if self.bp1.chrom != self.bp2.chrom:
            return "translocation"
        return {"TH": "deletion",
                "HT": "duplication",
                "HH": "head_to_head",
                "TT": "tail_to_tail"}.get(self.orientations())

    def __repr__(self):
        # Ugly!
        return self.bp1.__repr__() + "--->" + self.bp2.__repr__()

    # Allows "=="
    def __eq__(self, other):
        return self.__dict__ == other.__dict__
    # Allows set() to determine equality.
    def __hash__(self):
            return hash(self.__repr__())

#  ================================
#  Getting Fusions and Breakpoints
#  from files. Key interfaces.
#  ================================




def fusion_from_row(row, running_lengths, chroms):
    """Defines the interface between rows of
       the data[frame], and Breakpoint/Fusion objects."""
    bp1 = Breakpoint(row['chr1'], row['start1'],
                     row['strand1'],
                     running_lengths=running_lengths,
                     chroms=chroms)
    bp2 = Breakpoint(row['chr2'], row['start2'],
                     row['strand2'],
                     running_lengths=running_lengths,
                     chroms=chroms)
    return Fusion(bp1, bp2)


def fusions(fusion_data, running_lengths, chroms):
    """Returns a list of Fusions from a Pandas dataframe of
       fusions, possibly restricting attention to one chromosome."""

    if fusion_data.empty:
        return []
    fusion_series = fusion_data.apply(lambda row: fusion_from_row(row, running_lengths, chroms), axis = 1)
    return list(fusion_series)

def breakpoints(fusion_data, running_lengths, chroms):
    """Returns a list of Breakpoints from a Pandas dataframe
       of fusions."""

    return [bp for fusion in fusions(fusion_data, running_lengths, chroms)
               for bp in (fusion.bp1, fusion.bp2)]
#  ================================
#  Read in Breakpoints and fusions
#  ================================


def read_sv(sv_bedpe):
    '''
        Return a datframe of breakpoints.
        '''
    with open(sv_bedpe) as sv:
        for line in sv:
            if line.startswith('#') and not line.startswith('#INFO:'):
                columns = line.split()
                columns[0] = columns[0].replace('#', '')
    sv_data = pd.read_csv(sv_bedpe, delim_whitespace=True,
                          comment='#', names=columns, dtype={'chr1' : str, 'chr2' : str})
    return sv_data


def read_fusions(sv_bedpe):
    '''
    Return a datframe of breakpoints.
    '''
    data = read_sv(sv_bedpe)
    if data.empty:
        return pd.DataFrame({"chr1" : [], "start1" : [], "strand1" : [],
                            "chr2" : [], "start2" : [], "strand2" : []})
    sv_data = data[["chr1", "start1", "strand1", "chr2", "start2", "strand2"]]
    #    Should remove following 2 lines now that chr1 and 2 dtype is set
    sv_data.loc[:,'chr1'] = sv_data.chr1.astype(str, copy=True)
    sv_data.loc[:,'chr2'] = sv_data.chr2.astype(str, copy=True)
    sv_data = sv_data[(~sv_data.chr1.isin(['Y', 'chrY']))].copy() # remove y to match other plots
    sv_data = sv_data[(~sv_data.chr2.isin(['Y', 'chrY']))].copy() # remove y to match other plots
    return sv_data


def get_fusions(sv_bedpe, running_lengths, chroms):
    """Get the fusions from a file."""
    types = []
    chrom1s = []
    chrom2s = []
    bp1s = []
    bp2s = []
    centers = []
    diameters = []
    fusion_strings = []
    for fusion in fusions(read_fusions(sv_bedpe),
                          running_lengths, chroms):
        types.append(fusion.type())
        bp1s.append(fusion.bp1.pos)
        bp2s.append(fusion.bp2.pos)
        chrom1s.append(fusion.bp1.chrom)
        chrom2s.append(fusion.bp2.chrom)
        diameter = np.absolute(fusion.bp2.pos - fusion.bp1.pos)
        diameters.append(diameter)
        centers.append(fusion.bp1.pos + (diameter/2))
        fusion_strings.append(str(fusion))
    fusion_data = pd.DataFrame({'bp1' : bp1s,
                                'bp2' : bp2s,
                                'chrom1' : chrom1s,
                                'chrom2' : chrom2s,
                                'center' : centers,
                                'diameter' : diameters,
                                'fusion' : fusion_strings,
                                'fusion_type' : types,
                               })
    fusion_data['y'] = 0
    fusion_data['y_circ'] = 0.1
    return fusion_data

#  =======================
#  Copy number results ?
#  =======================


def cumul_x_cn(x, chrom, running_lengths, chroms):
    """
    Get the position of the event along
    the chromosome arranged end-to-end
    in order. (NOT NEEDED?)
    """
    earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
    return x + earlier_bases[chrom]


def get_x_cn(filename, chroms):
    """Get the copy number info for a given chromosome from a file. (NOT NEEDED?)"""
    # Rewritten for .bed files
    fields = ["chrom", "start", "end", "name", "CN"]
    df = pd.read_csv(filename,
                     sep = '\t',
                     names = fields)
    df['cumul_start'] = [cumul_x_cn(df.loc[idx, 'start'], df.loc[idx, 'chrom'], running_lengths=running_lengths, chroms=chroms) for idx in range(len(df))]
    x = df['cumul_start']
    depth = df['CN']
    return x, depth

#  =======================
#  HLA plot
#  =======================

def prep_hla(hla_file):
    '''
        Pre tables for Optytype
    '''
    hla_data = pd.read_csv(hla_file, sep='\t')
    As = hla_data[['A1', 'A2']].values.tolist()[0]
    Bs = hla_data[['B1', 'B2']].values.tolist()[0]
    Cs = hla_data[['C1', 'C2']].values.tolist()[0]
    hla_data_table = pd.DataFrame({'HLA-A': As, 'HLA-B': Bs, 'HLA-C': Cs})
    return hla_data_table


def prep_kourami(kourami_file):
    '''
        Get Alleles for kourami table
    '''
    data = pd.read_csv(kourami_file,
                       delim_whitespace=True, header=None,
                       names=['allele', 'num_BasesMatched', 'identity',
                              'assembled_allele_length', 'matched_allele_length',
                              'bottleneck_weights_1', 'bottleneck_weights_2',
                              'bottleneck_weights_3'])
    As = [allele for allele in data.allele.tolist() if allele.startswith('A*')]
    Bs = [allele for allele in data.allele.tolist() if allele.startswith('B*')]
    Cs = [allele for allele in data.allele.tolist() if allele.startswith('C*')]
    dqas = [allele for allele in data.allele.tolist() if allele.startswith('DQA1*')]
    dqbs = [allele for allele in data.allele.tolist() if allele.startswith('DQB1*')]
    drbs = [allele for allele in data.allele.tolist() if allele.startswith('DRB1*')]
    for pair in [As, Bs, Cs, dqas, dqbs, drbs]:
        if len(pair) == 1:
            pair.append('')
        if len(pair) == 0:
            pair.append('')
            pair.append('')
    kourami_data_table = pd.DataFrame({'HLA-A': As, 'HLA-B': Bs, 'HLA-C': Cs,
                                      'DQA1' : dqas, 'DQB1' : dqbs, 'DRB1' : drbs},
                                      columns=['HLA-A', 'HLA-B', 'HLA-C',
                                               'DQA1', 'DQB1', 'DRB1'])
    return kourami_data_table

#  =======================
#  Mantis table data
#  =======================


def prep_mantis(mantis, normal):
    '''
        Prep tables for mantis. Use final mantis file with adjusted threshold.
        (Where the threshold is adjusted for
        projects without matched normals from
        0.4 to 0.62)
    '''
    mantis_data = pd.read_csv(mantis, sep='\t')
    if mantis_data.empty:
        mantis_data = pd.DataFrame({'MSI Status' : ['Unknown'], 
            'MSI Score' : [''], 
            'Threshold' : [0.4]})
    else:
        mantis_data = pd.DataFrame(mantis_data.iloc[0])
        mantis_data = mantis_data.T
        mantis_data.columns = ['MSI Status', 'MSI Score', 'Threshold']
    return mantis_data


#  =======================
#  DeconstructSig table data
#  =======================


def prep_signatures(signatures):
    '''
    Pre tables for mutSig table
    '''
    signatures_data = pd.read_csv(signatures, sep='\t')
    signatures_data = signatures_data.loc[:, (signatures_data != 0).any(axis=0)]
    signatures_data = signatures_data.round(2).transpose()
    signatures_data = signatures_data.reset_index()
    signatures_data['index'] = signatures_data['index'].str.replace('Signature.','')
    signatures_data.columns = ['Signature','Contribution']
    return signatures_data.sort_values(by=signatures_data.columns[1], ascending=False)


#  =======================
#  DeconstructSig plot
#  =======================

def prep_sig(tri_nuc_file, reconstructed, diff_txt):
    '''
        Pre tables for mutSig plot
    '''
    tri_nuc = pd.read_csv(tri_nuc_file, sep='\t')
    tri_nuc.index = [str(x) for x in tri_nuc.index]
    reconstructed_data = pd.read_csv(reconstructed, sep='\t')
    mp_v_reconstructed_mp = pd.read_csv(diff_txt, sep='\t')
    return tri_nuc, reconstructed_data, mp_v_reconstructed_mp

#  =======================
#  B-allele frequency (BAF) results
#  =======================

def test_af(af, threshold=0.01):
    '''
        test that the AF is less than 1%
    '''
    if af == '':
        return True
    elif float(af) < threshold:
        return True
    return False


def get_af(af):
    '''
        return the greatest value recorded for AF.
        '''
    afs = [sing_af for sing_af in af.split('&') if not sing_af in ['', '.']]
    if len(afs) == 0:
        return ''
    try:
        return max([float(sing_af) for sing_af in afs])
    except ValueError:
        print([afs])
        print([af])
        sys.exit(1)


def filter_baf_for_cgc(record, csq_dicts, cgc_dicts):
    '''
        Returns true if they PASS the QC filters (only PASS variants are sent to be filtered):
        'HIGH' or 'MODERATE' impact and
        AF_1000G < 1% and
        GnomadGenomes < 1%  and
        GnomadExomes < 1% and
        in CGC (tier 1)
        
        For mouse sample test if PASSING and in Tier 1
    '''
    for i, alt in enumerate(record.alts):
        impact = csq_dicts[i]['IMPACT']
        if 'AF_1000G' in csq_dicts.keys():
            AF_1000G = get_af(csq_dicts[i]['AF_1000G'])
            GnomadGenomes_AF = get_af(csq_dicts[i]['GnomadGenomes_AF'])
            GnomadExomes_AF = get_af(csq_dicts[i]['GnomadExomes_AF'])
            tier = cgc_dicts[i]['Tier']
            if impact in ['HIGH', 'MODERATE'] and \
                test_af(AF_1000G) and \
                test_af(GnomadGenomes_AF) and \
                test_af(GnomadExomes_AF) and \
                tier in ['1']:
                return True
        else:
            tier = cgc_dicts[i]['Tier']
            if impact in ['HIGH', 'MODERATE'] and \
                    tier in ['1']:
                return True
    return False


def get_baf(baf_data, chrom, pos):
    '''
        Lookup the BAF by variant.
    '''
    baf_sub = baf_data[((baf_data.CHR == chrom)
                        & (baf_data.POS == pos))].copy()
    if baf_sub.empty:
        return 'MISSING'
    return baf_sub.BAF.values.tolist()[0]


def read_cgc_baf(baf_data, hc_vcf, chroms, running_lengths, organism, cosmic_census_file=False):
    '''
        Find the BAF for variants that are rare. Excludes variants that don't pass filters
    '''
    if hc_vcf == 'NA':
        return None
    variants = VCF(hc_vcf,
                   cosmic_census_file=cosmic_census_file)
    # make some lists...
    genes, HGVSps, impacts, variant_effects = ([] for i in range(4))
    positions, vcf_chroms, bafs = ([] for i in range(3))
    cosmics, cosmic_counts, sifts = ([] for i in range(3))
    fathmm_somatics, fathmm_classs, fathmm_preds, polyphens = ([] for i in range(4))
    normal_vafs, call_types = ([] for i in range(2))
    color_substitutions, substitutions, fathmms = ([] for i in range(3))
    for record in variants.bcf_in.fetch():
        if organism == 'Human':
            var_filter = record.filter.keys()[0]
        else:
            if len(record.filter.keys()) == 0:
                var_filter = 'PASS'
            else:
                var_filter = 'FAIL'
        if var_filter == 'PASS':
            variants.set_cgc_dicts(record)
            cgc_dicts = variants.cgc_dicts
            csq_dicts = get_csqs(record, variants.csq_columns, vcf_backup=variants.vcf_backup)
            normal_vaf = get_normal_vaf(record)
            for i, alt in enumerate(record.alts):
                if filter_baf_for_cgc(record, csq_dicts, cgc_dicts):
                    call_type = get_type(record)
                    na_substitution = complement_sub(str(record.ref) + '>' + str(alt))
                    color_substitution = color_sub(na_substitution)
                    gene = csq_dicts[i]['SYMBOL']
                    HGVSp = csq_dicts[i]['HGVSp']
                    impact = csq_dicts[i]['IMPACT']
                    effect = csq_dicts[i]['Consequence']
                    if 'CosmicCoding' in csq_dicts[i]:
                        cosmic = csq_dicts[i]['CosmicCoding']
                        #if gene != '':
                        #    gene_link = 'https://www.genecards.org/cgi-bin/carddisp.pl?gene=' + gene
                        #else:
                        #    gene_link = 'https://www.genecards.org'
                        #if cosmic != '':
                        #    link = 'https://cancer.sanger.ac.uk/cosmic/mutation/overview?id=' + cosmic.replace('COSM', '')
                        #else:
                        #    link = 'https://cancer.sanger.ac.uk/cosmic'
                        cosmic_count = csq_dicts[i]['CosmicCoding_CNT']
                    else:
                        cosmic = ''
                        cosmic_count = ''
                    baf = get_baf(baf_data, record.chrom, record.pos)
                    if 'PolyPhen' in csq_dicts[i]:
                        polyphen = csq_dicts[i]['PolyPhen']
                    else:
                        polyphen = ''
                    if 'FATHMM_SOMATIC' in csq_dicts[i]:
                        fathmm_somatic = csq_dicts[i]['FATHMM_SOMATIC']
                        fathmm = csq_dicts[i]['FATHMM']
                        fathmm_class = fathmm.split('(')[0]
                        try:
                            fathmm_pred = float(fathmm_somatic.split('(')[-1].split(')')[0])
                        except ValueError:
                            fathmm_pred = 1000
                    else:
                        fathmm_somatic = ''
                        fathmm = ''
                        fathmm_class = ''
                        fathmm_pred = ''
                    sift = csq_dicts[i]['SIFT']
                    # appending...
                    normal_vafs.append(normal_vaf)
                    genes.append(gene)
                    call_types.append(call_type)
                    HGVSps.append(HGVSp.split(':')[-1])
                    impacts.append(impact)
                    variant_effects.append(effect)
                    positions.append(record.pos)
                    vcf_chroms.append(record.chrom)
                    #gene_links.append(gene_link)
                    bafs.append(baf)
                    cosmics.append(cosmic)
                    cosmic_counts.append(cosmic_count)
                    #links.append(link)
                    sifts.append(sift)
                    fathmm_somatics.append(fathmm_somatic)
                    fathmms.append(fathmm)
                    fathmm_classs.append(fathmm_class)
                    fathmm_preds.append(fathmm_pred)
                    polyphens.append(polyphen)
                    substitutions.append(na_substitution)
                    color_substitutions.append(color_substitution)
    data = pd.DataFrame({'baf' : bafs,
                'normal_vaf' : normal_vafs,
                'variant_effect' : variant_effects,
                'chrom' : vcf_chroms,
                'vcf_chrom' : vcf_chroms,
                'position' : positions,
                'gene' : genes,
                'call_type' : call_types,
                #'gene_link' : gene_links,
                #'link' : links,
                'impact' : impacts,
                'cosmic_count' : cosmic_counts,
                'cosmic' : cosmics,
                'HGVSp' : HGVSps,
                'sift' : sifts,
                'fathmm_somatic' : fathmm_somatics,
                'fathmm' : fathmms,
                'fathmm_class' : fathmm_classs,
                'fathmm_pred' : fathmm_preds,
                'polyphen' : polyphens,
                'substitution' : substitutions,
                'color_substitution' : color_substitutions})
    pd.set_option('display.max_columns', 500)
    if data.empty:
        return None
    data['coordinates'] = data.apply(lambda row: '{}:{}'.format(row.chrom,
                                                                row.position), axis=1)
    earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
    data['cumulative_position'] = data.apply(lambda row: row.position + earlier_bases[str(row.chrom)], axis=1)
    return data


def get_normal_vaf(record):
    '''
        Calculate VAF from the AD and DP
    '''
    samples = record.samples.keys()
    assert len(samples) == 1, 'ERROR: Haplotypecaller VCF must have only one normal sample for the tumor normal somatic pipeline.'
    sample_name = samples[0]
    if 'DP' in record.samples[sample_name].keys() and 'AD' in record.samples[sample_name].keys():
        alt_ad = record.samples[sample_name]['AD'][1]
        dp = record.samples[sample_name]['DP']
        if dp == 0:
            return 0
        return alt_ad/dp * 100
    else:
        return np.nan


def read_baf(baf_file):
    '''
    Read in BAF of in the normal and the tumor sample.
    '''
    baf_data = pd.read_csv(baf_file,
                           sep='\t',
                           dtype={'CHR' : str}
                          )
    return baf_data


def get_titan_baf(row):
    '''
    Calculate B-Allele frequency from the origina Titan files. Where
    non-reference (Nref) allele is sum of other bases that is not matching the ref.
    '''
    if (row.NRefCount + row.RefCount) > 0:
        baf = row.NRefCount / (row.NRefCount + row.RefCount) * 100
        return baf
    return 0


def prep_baf_by_position(baf_data, chroms, running_lengths):
    '''
    Calculate B-Allele frequency relative to the original B-allele frequency.
    Also adds postion along the all-chromosome x-axis.
    '''
    baf_data = baf_data[(baf_data.CHR.isin(chroms))].copy() # remove non-canonical chroms
    baf_data = baf_data[(~baf_data.CHR.isin(['Y', 'chrY']))].copy() # remove y to match other plots
    baf_data['BAF'] = baf_data.apply(lambda row: row.BAF * 100, axis=1)
    earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
    baf_data['cumulative_position'] = baf_data.apply(lambda row: row.POS + earlier_bases[str(row.CHR)], axis=1)
    return baf_data


def prep_annotated_cnv(cnv_file, chroms, running_lengths, organism, cosmic_census_file):
    '''
        Prep CNV data for CNV plot. WARNING: uses TYPE to determine amplification and deletion.
    '''
    if cnv_file == 'NA':
        cnv_data = False
        return cnv_data
    with open(cnv_file) as cnv:
        for line in cnv:
            if line.startswith('#'):
                header = line.rstrip().replace('#', '')
    names = header.split('\t')
    cnv_data = pd.read_csv(cnv_file, sep='\t', comment='#',
                       names=names, dtype={'chr' : str})
    cnv_data = cnv_data[(~cnv_data.chr.isin(['Y', 'chrY', 'M', 'chrM']))].copy() # remove y to match other plots
    cnv_data['ys'] = [[log2, log2] for log2 in cnv_data['log2']]
    earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
    if cnv_data.empty:
        cnv_data = cnv_data.assign(cumulative_start_pos=None, cumulative_end_pos=None,
                                   xs=None, kind=None, Cancer_census=None,
                                   DisruptL=None, DisruptR=None)
    else:
        cnvs = CNV_SV(organism=organism,
                      cosmic_census_file=cosmic_census_file)
        cnv_data['cumulative_start_pos'] = cnv_data.apply(lambda row: row.start + earlier_bases[str(row.chr)], axis=1)
        cnv_data['cumulative_end_pos'] = cnv_data.apply(lambda row: row.end + earlier_bases[str(row.chr)], axis=1)
        cnv_data['xs'] = cnv_data.apply(lambda row: [row.cumulative_start_pos, row.cumulative_end_pos], axis=1)
        cnv_data['kind'] = 'neutral'
        #cnv_data.loc[(cnv_data['log2'] > 0.2 ),
        #          'kind'] = 'Amplification'
        #cnv_data.loc[(cnv_data['log2'] < -0.235),
        #          'kind'] = 'Deletion'
        cnv_data.loc[cnv_data['type'] == 'DUP', 'kind'] = 'Amplification'
        cnv_data.loc[cnv_data['type'] == 'DEL', 'kind'] = 'Deletion'
        cnv_data['Cancer_census'] = cnv_data.apply(lambda row: cnvs.get_genes(row), axis=1)
        cnv_data['Cancer_census_tier1'] = cnv_data.apply(lambda row: cnvs.get_tier(row, 'Tier1'), axis=1)
        cnv_data['Cancer_census_tier2'] = cnv_data.apply(lambda row: cnvs.get_tier(row, 'Tier2'), axis=1)
    return cnv_data



#  =======================
#  Generic BED processing
#  =======================


def get_features(bed_file):
    '''
    Returns coordinates for features in a bed file
    '''
    data = pd.read_csv(bed_file, sep='\t', header=None)
    bed_data = data.rename(index=str, columns={0: 'chrom', 1 : 'start', 2 : 'end'})
    return bed_data


def genomic_cumsum(bed_data, chroms, running_lengths):
    '''
    Takes bed coordinates in a DataFrame and returns
    DataFrame with running genomic position.
    '''
    earlier_bases = {chrom : running_lengths[i] for i, chrom in enumerate(chroms)}
    last_chrom = chroms[0]
    prior_bases = 0
    cumulative_starts = []
    cumulative_ends = []
    for index, row in bed_data.iterrows():
        if row['chrom'] != last_chrom:
            prior_bases = earlier_bases[row['chrom']]
            last_chrom = row['chrom']
        cumulative_starts.append(prior_bases + row['start'])
        cumulative_ends.append(prior_bases + row['end'])
    bed_data['cumulative_start'] = cumulative_starts
    bed_data['cumulative_end'] = cumulative_ends
    return bed_data

#  =======================
#  Generic VCF processing
#  =======================


def describe_genome(union_annotated_vaf, chroms=False):
    bcf_in = read_vcf(union_annotated_vaf)
    if not chroms:
        chroms = ['chr1','chr2',
         'chr3','chr4','chr5',
         'chr6','chr7','chr8',
         'chr9','chr10','chr11',
         'chr12','chr13','chr14',
         'chr15','chr16','chr17',
         'chr18','chr19','chr20',
         'chr21','chr22', 'chrX']
    lengths = [bcf_in.header.contigs[chrom].length for chrom in chroms]
    running_lengths = [0] + list(np.cumsum(lengths))
    return lengths, running_lengths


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


def get_distance(data, chroms, running_lengths):
    '''Assumes sorted VCF. Returns dustance to last call of the same type
    '''
    earlier_bases = {chrom : running_lengths[i] for i, chrom in enumerate(chroms)}
    last_indel_chrom = chroms[0]
    last_indel_pos = 0
    last_snv_chrom = chroms[0]
    last_snv_pos = 0
    distances = []
    cumulative_positions = []
    prior_snv_bases = earlier_bases[chroms[0]]
    chrom_snv_index = 0
    prior_indel_bases = earlier_bases[chroms[0]]
    chrom_indel_index = 0
    last_mnv_chrom = chroms[0]
    last_mnv_pos = 0
    prior_mnv_bases = earlier_bases[chroms[0]]
    chrom_mnv_index = 0
    for index, row in data.iterrows():
        if row['uniq_call']:
            if row['call_type'] in ['SNV']:
                if row['vcf_chrom'] != last_snv_chrom:
                    prior_snv_bases = earlier_bases[row['vcf_chrom']]
                    last_snv_chrom = row['vcf_chrom']
                    last_snv_pos = 0
                    chrom_snv_index += 1
                distance = row['position'] - last_snv_pos
                last_snv_pos = row['position']
                prior_snv_bases += distance
            elif row['call_type'] in ['MNV']:
                if row['vcf_chrom'] != last_mnv_chrom:
                    prior_mnv_bases = earlier_bases[row['vcf_chrom']]
                    last_mnv_chrom = row['vcf_chrom']
                    last_mnv_pos = 0
                    chrom_mnv_index += 1
                distance = row['position'] - last_mnv_pos
                last_mnv_pos = row['position']
                prior_mnv_bases += distance
            elif row['call_type'] in ['DEL', 'INS']:
                if row['vcf_chrom'] != last_indel_chrom:
                    prior_indel_bases = earlier_bases[row['vcf_chrom']]
                    last_indel_chrom = row['vcf_chrom']
                    last_indel_pos = 0
                distance = row['position'] - last_indel_pos
                last_indel_pos = row['position']
                prior_indel_bases += distance
            else:
                distance = np.nan
            cumulative_positions.append(earlier_bases[row['vcf_chrom']] + row['position'])
            last_distance = distance
        else:
            distance = last_distance
            cumulative_positions.append(cumulative_positions[-1])
        distances.append(distance)
    return distances, cumulative_positions


#  =======================
#  Ingest VCF
#  =======================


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


def find_header(vcf_file):
    '''
        Get VCF header line numbers (because pandas can't skip
        based on > 1 character words. ## is a comment in VCF but
        # can occur in the VCF INFO fields.
    '''
    try:
        with open(vcf_file) as vcf:
            for i, line in enumerate(vcf):
                if line.startswith('#'):
                    last = i
    except UnicodeDecodeError:
        with open(vcf_file, encoding='latin-1') as vcf:
            for i, line in enumerate(vcf):
                if line.startswith('#'):
                    last = i
    return last + 1


def load_utf_backup(vcf_file, germ=False):
    '''
        Load searchable VCF for lines that are not ASCII.
    '''
    last = find_header(vcf_file)
    if germ:
        header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal']
    else:
        header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal', 'tumor']
    try:
        data = pd.read_csv(vcf_file, skiprows=last, sep='\t',
                           names=header, encoding = 'utf8', dtype = {'chrom' : str})
    except UnicodeDecodeError:
        data = pd.read_csv(vcf_file, skiprows=last, sep='\t',
                           names=header, encoding = 'latin-1', dtype = {'chrom' : str})
    return data


def get_type(record):
    '''
        Fill in the type field.
    '''
    if len(record.ref) == 1 and len(record.alts[0]) == 1:
        type = 'SNV'
    elif len(record.alts) > 1:
        type = 'MULTI'
    elif len(record.ref) == 1 and len(record.alts[0]) > 1 and record.ref[0] == record.alts[0][0]:
        type = 'INS'
    elif len(record.ref) > 1 and len(record.alts[0]) == 1 and record.ref[0] == record.alts[0][0]:
        type = 'DEL'
    elif len(record.ref) > 1 \
        and len(record.ref) == len(record.alts[0]):
        type = 'MNV'
    else:
        type = 'COMPLEX'
    return type


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
        '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def get_max_af(csq_dicts, Gnomad_afs):
    '''
    '''
    max_GnomadEx_af = max([csq_dicts[af] for af in Gnomad_afs])
    maxes = [csq_dicts[af] for af in Gnomad_afs if csq_dicts[af] == max_GnomadEx_af]
    max_af = [af for af in Gnomad_afs if csq_dicts[af] == max_GnomadEx_af]
    if len(maxes) > 1:
        return 'ambiguous'
    elif len(maxes) == 1:
        return max_af[0]
    else:
        return 'ambiguous'


def get_metadata(union_annotated_vaf, pipeline_version, platform, library):
    bcf_in = read_vcf(union_annotated_vaf)
    for record in bcf_in.header.records:
        if record.key == 'VEP':
            vep_array = shlex.split(str(record)[2:])
            for i in range(0,len(vep_array)):
                vep_array[i] = vep_array[i].split('=')
            vep_dict = dict(vep_array)
            keys = list(vep_dict.keys()) + ['NYGC somatic pipeline','library']
            values = list(vep_dict.values()) + [pipeline_version, library]
            if platform:
                keys = keys + ['platform']
                values = values + [platform]
            df = pd.DataFrame({'Resource':keys, 'Version':values}, columns=['Resource','Version'])
            return df.loc[df['Resource'] != 'cache']


def make_tool_table(tables):
    df = pd.concat(tables)
    return df.loc[df['Version'] != False].applymap(lambda x: x.replace("'", ""))


class CNV_SV():
    '''
        Get CGC annotations from CNV or SV bed file.
    '''
    def __init__(self, organism,
                 cosmic_census_file=False):
        '''
            Set sample-wide values.
        '''
        if organism in ['Human']:
            self.cgc = True
        else:
            self.cgc = False
        if cosmic_census_file:
            self.cosmic_census = pd.read_csv(cosmic_census_file, dtype={'Tier': str})
    
    def get_genes(self, row, field='Cancer_census', other_fields=['Contained', 'DisruptR', 'DisruptL']):
        '''
            Retrieve from inconsistantly annotated fields.
            For bar separated list in CNV and SV files
        '''
        if field == 'Cancer_census' and not self.cgc:
            # lookup for mouse
            genes = []
            for field in other_fields:
                # test because sometimes SV is missing DisruptL and/or DisruptR.
                # SV is always missing Contained but those are handled in the SV calls by setting other_fields
                if field + '=' in row['info']:
                    genes += row['info'].split(field + '=')[1].split(';')[0].split(',')
            return genes
        else:
            if field in row['info']:
                return row['info'].split(field + '=')[1].split(';')[0].split(',')
        return []

    def get_tier(self, row, tier='Tier1', other_fields=['Contained', 'DisruptR', 'DisruptL']):
        '''
            Retrieve from inconsistantly annotated fields.
            For bar separated list in CNV and SV files.
            Can also lookup Tier from ortholog CGC list for mouse.
        '''
        tier_map = {'Tier1' : '1', 'Tier2' : '2'}
        if self.cgc:
            if 'Cancer_census' in row['info']:
                if any(['|' in possible for possible in row.Cancer_census]):
                    tier_dict = defaultdict(list)
                    for hit in row.Cancer_census:
                        tier_dict[hit.split('|')[1]].append(hit.split('|')[0])
                    if tier in tier_dict:
                        return ', '.join(tier_dict[tier])
        else:
            # lookup for mouse
            if 'Cancer_census' in row:
                genes = row.Cancer_census
            else:
                genes = self.get_genes(row, field='Cancer_census')
            tier_dict = {'1' : [], '2' : []}
            for gene in set(genes):
                if gene in self.cosmic_census['Gene Symbol'].values:
                    current_tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                                       'Tier'].values[0]
                    tier_dict[current_tier].append(gene)
            return ', '.join(tier_dict[tier_map[tier]])
        return ''

    def get_sv_cgc(self, row):
        '''
            Grab rows with CGC genes that are Tier1 (for old BED files any GCG
            gene will be accepted). Only take if CGC in disrupted.
        '''
        if self.cgc:
            try:
                if 'DisruptL' in row:
                    disrupted = row.DisruptL + row.DisruptR
                    if any(['|' in possible for possible in row.Cancer_census]):
                        if any(['Tier1' in possible for possible in row.Cancer_census]):
                            genes = [hit.split('|')[0] for hit in row.Cancer_census if hit.split('|')[1] == 'Tier1']
                            if bool(set(genes) & set(disrupted)):
                                return True
            except AttributeError:
                pass
        else:
            if 'DisruptL' in row:
                disrupted = row.DisruptL + row.DisruptR
            for gene in disrupted:
                if gene in self.cosmic_census['Gene Symbol'].values:
                    tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                                  'Tier'].values[0]
                    if tier == '1':
                        return True
        return False


class CGC():
    '''
        Get GCG annotation from VCF or from lookup table made from orthologs
        to human CGC genes
    '''
    def __init__(self, bcf_in=False,
                 csq_columns=False,
                 cosmic_census_file=False,
                 vcf_backup=False):
        '''
            Set sample-wide values.
        '''
        if 'CancerGeneCensus' in bcf_in.header.info:
            source='CancerGeneCensus'
            cgc_columns = self.bcf_in.header.info[source].description.split('Format: ')[-1].lstrip().split('|') # grab the definitions
        else:
            cgc_columns = False
        if cosmic_census_file:
            self.cosmic_census = pd.read_csv(cosmic_census_file, dtype={'Tier': str})
        self.cgc_columns = cgc_columns
        self.csq_columns = csq_columns
        self.vcf_backup = vcf_backup


    def set_annotation(self, i, record):
        '''
            Get annotations from VCF INFO for human.
            Get CGC annotation from lookup in CGC ortholog list for
            mouse.
        '''
        if self.cgc_columns:
            self.cgc_dicts = get_csqs(record, self.cgc_columns,
                                      source='CancerGeneCensus',
                                      vcf_backup=self.vcf_backup)
            self.tier = self.cgc_dicts[i]['Tier']
        else:
            csq_dicts = get_csqs(record, self.csq_columns,
                                 vcf_backup=self.vcf_backup)
            gene = csq_dicts[i]['SYMBOL']
            self.tier = ''
            if gene in self.cosmic_census['Gene Symbol'].values:
                self.tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                                   'Tier'].values[0]

    def set_cgc_dicts(self, record):
        if self.cgc_columns:
            self.cgc_dicts = get_csqs(record, self.cgc_columns, source='CancerGeneCensus',
                                      vcf_backup=self.vcf_backup)
        else:
            self.cgc_dicts = {i : {'Tier' : ''} for i, alt in enumerate(record.alts)}
            for i, alt in enumerate(record.alts):
                self.set_annotation(i, record)
                self.cgc_dicts[i]['Tier'] = self.tier

    def lookup_role_in_cancer(self, gene):
        '''
            Check if gene is listed as a oncogene or supressor (TSG)
        '''
        self.tsg = 0
        self.oncogene = 0
        self.fusion = 0
        if gene in self.cosmic_census['Gene Symbol'].values:
            self.tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                               'Tier'].values[0]
            role = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                               'Role in Cancer'].values[0]
            try:
                roles = [role.strip() for role in role.split(',')]
            except AttributeError:
                roles = []
            if 'TSG' in roles:
                self.tsg = 1
            if 'fusion' in roles:
                self.fusion = 1
            if 'oncogene' in roles:
                self.oncogene = 1


class VCF(CGC):
    
    def __init__(self, union_annotated_vaf,
                 cosmic_census_file=False):
        '''
            Load VCF and backup
        '''
        self.cosmic_census_file = cosmic_census_file
        self.vcf_backup = load_utf_backup(union_annotated_vaf)
        self.bcf_in = read_vcf(union_annotated_vaf)
        self.set_csq_columns()
        super().__init__(bcf_in=self.bcf_in,
                         csq_columns=self.csq_columns,
                         cosmic_census_file=self.cosmic_census_file,
                         vcf_backup=self.vcf_backup)

    def set_csq_columns(self, source='CSQ'):
        '''
            get column names from the bar
            separated CSQ VEP annotation
            results. CSQ are Consequence
            annotations from Ensembl VEP.
            '''
        if source == 'CSQ':
            self.csq_columns = self.bcf_in.header.info[source].description.split()[-1].split('|') # grab the definitions
        else:
            self.csq_columns = self.bcf_in.header.info[source].description.split('Format: ')[-1].lstrip().split('|') # grab the definitions


def get_vaf(union_annotated_vaf, chroms, running_lengths, cosmic_census_file=False):
    '''
    Calculates VAF from VCF UAC results.
    gnomAD_AMR    gnomAD Latino population
    gnomAD_ASJ    gnomAD Ashkenazi Jewish population
    gnomAD_EAS    gnomAD East Asian population
    gnomAD_FIN    gnomAD Finnish population
    gnomAD_NFE    gnomAD non-Finnish European population
    gnomAD_OTH    gnomAD other population
    gnomAD_SAS    gnomAD South Asian population
    '''
    transitions = [set(['A', 'G']),
                   set(['C', 'T'])]
    vafs = []
    normal_vafs = []
    tools = []
    fracts = []
    callers_aggree = []
    supporters_aggree = []
    variant_effects = []
    callers = []
    supporters = []
    call_types = []
    uniq_calls = [] # True if this row represents a value that should be reported only once per variant and this column is the representative column for the value
    vcf_chroms = []
    positions = []
    substitutions = []
    color_substitutions = []
    genes = []
    nearests = []
    tiers = []
    polyphens = []
    cosmics = []
    #gene_links = []
    #links = []
    coordinateses = []
    cosmic_counts = []
    hallmarks = []
    max_GnomadEx_afs = []
    max_GnomadGe_afs = []
    GnomadEx_afs_values = []
    GnomadGe_afs_values = []
    impacts = []
    clin_sigs = []
    sifts = []
    fathmm_somatics = []
    fathmm_classes = []
    fathmm_preds = []
    HighConfidences = []
    var_filters = []
    HGVSps = []
    variants = VCF(union_annotated_vaf,
                   cosmic_census_file=cosmic_census_file)
    for record in variants.bcf_in.fetch():
        variants.set_cgc_dicts(record)
        cgc_dicts = variants.cgc_dicts
        var_filter = record.filter.keys()[0] # 'PASS', 'SUPPORT' are passing values
        csq_dicts = get_csqs(record, variants.csq_columns, vcf_backup=variants.vcf_backup)
        for i, alt in enumerate(record.alts):
            if 'called_by' in record.info:
                current_tools = tuple(record.info['called_by'])
            else:
                current_tools = ()
            HighConfidence = record.info['HighConfidence']
            call_type = record.info['TYPE']
            effect = csq_dicts[i]['Consequence']
            gene = csq_dicts[i]['SYMBOL']
            nearest = csq_dicts[i]['NEAREST']
            impact = csq_dicts[i]['IMPACT']
            clin_sig = csq_dicts[i]['CLIN_SIG']
            sift = csq_dicts[i]['SIFT']
            HGVSp = csq_dicts[i]['HGVSp']
            if 'FATHMM_SOMATIC' in csq_dicts[i]:
                fathmm_somatic = csq_dicts[i]['FATHMM_SOMATIC']
                fathmm_class = fathmm_somatic.split('(')[0]
                try:
                    fathmm_pred = float(fathmm_somatic.split('(')[-1].split(')')[0])
                except ValueError:
                    fathmm_pred = 1000
            else:
                fathmm_somatic = ''
                fathmm_class = ''
                fathmm_pred = ''
            tier = cgc_dicts[i]['Tier']
            if 'PolyPhen' in csq_dicts[i]:
                polyphen = csq_dicts[i]['PolyPhen']
            else:
                polyphen = ''
            if 'CosmicCoding' in csq_dicts[i]:
                cosmic = csq_dicts[i]['CosmicCoding']
                #if gene != '':
                #    gene_link = 'https://www.genecards.org/cgi-bin/carddisp.pl?gene=' + gene
                #else:
                #    gene_link = 'https://www.genecards.org'
                #if cosmic != '':
                #    link = 'https://cancer.sanger.ac.uk/cosmic/mutation/overview?id=' + cosmic.replace('COSM', '')
                #else:
                #    link = 'https://cancer.sanger.ac.uk/cosmic'
                cosmic_count = csq_dicts[i]['CosmicCoding_CNT']
            else:
                cosmic = ''
                cosmic_count = ''
            if 'Hallmark' in cgc_dicts.keys():
                hallmark = cgc_dicts[i]['Hallmark']
            else:
                hallmark = ''
            GnomadEx_afs = ['GnomadExomes_AF_AFR', 'GnomadExomes_AF_AMR',
                            'GnomadExomes_AF_ASJ', 'GnomadExomes_AF_EAS',
                            'GnomadExomes_AF_FIN', 'GnomadExomes_AF_NFE',
                            'GnomadExomes_AF_OTH']
            GnomadGe_afs = ['GnomadGenomes_AF_AFR', 'GnomadGenomes_AF_AMR',
                            'GnomadGenomes_AF_ASJ', 'GnomadGenomes_AF_EAS',
                            'GnomadGenomes_AF_FIN', 'GnomadGenomes_AF_NFE',
                            'GnomadGenomes_AF_OTH']
            if 'GnomadExomes_AF' in csq_dicts[i]:
                max_GnomadEx_af = get_max_af(csq_dicts[i], GnomadEx_afs)
                max_GnomadGe_af = get_max_af(csq_dicts[i], GnomadGe_afs)
                GnomadEx_af = csq_dicts[i]['GnomadExomes_AF']
                GnomadGe_af = csq_dicts[i]['GnomadGenomes_AF']
            else:
                max_GnomadEx_af = ''
                max_GnomadGe_af = ''
                GnomadEx_af = ''
                GnomadGe_af = ''
            if 'AD' in record.samples[variants.bcf_in.header.samples[1]].keys() \
                    and 'AD' in record.samples[variants.bcf_in.header.samples[0]].keys():
                t_alt_count = int(record.samples[variants.bcf_in.header.samples[1]]['AD'][1])
                t_ref_count = int(record.samples[variants.bcf_in.header.samples[1]]['AD'][0])
                n_alt_count = int(record.samples[variants.bcf_in.header.samples[0]]['AD'][1])
                n_ref_count = int(record.samples[variants.bcf_in.header.samples[0]]['AD'][0])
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
            count = len(current_tools)
            support_count = 0
            if 'supported_by' in record.info:
                support_count = len(record.info['supported_by'])
            na_substitution = complement_sub(str(record.ref) + '>' + str(alt))
            color_substitution = color_sub(na_substitution)
            coordinates = '{}:{}'.format(record.chrom,
                                         record.pos)
            for num, tool in enumerate(current_tools):
                if num == 0:
                    uniq_calls.append(True)
                else:
                    uniq_calls.append(False)
                genes.append(gene)
                nearests.append(nearest)
                tiers.append(tier)
                polyphens.append(polyphen)
                cosmics.append(cosmic)
                #links.append(link)
                #gene_links.append(gene_link)
                cosmic_counts.append(cosmic_count)
                hallmarks.append(hallmark)
                impacts.append(impact)
                clin_sigs.append(clin_sig)
                sifts.append(sift)
                coordinateses.append(coordinates)
                HGVSps.append(HGVSp.split(':')[-1])
                fathmm_somatics.append(fathmm_somatic)
                fathmm_classes.append(fathmm_class)
                fathmm_preds.append(fathmm_pred)
                HighConfidences.append(HighConfidence)
                max_GnomadEx_afs.append(max_GnomadEx_af)
                max_GnomadGe_afs.append(max_GnomadGe_af)
                GnomadEx_afs_values.append(GnomadEx_af)
                GnomadGe_afs_values.append(GnomadGe_af)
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
                fracts.append(1 / float(count))
                variant_effects.append(effect)
                call_types.append(call_type)
                positions.append(record.pos)
                vcf_chroms.append(record.chrom)
                substitutions.append(na_substitution)
                color_substitutions.append(color_substitution)
                var_filters.append(var_filter)
    data = pd.DataFrame({'tool' : tools,
                        'vaf' : vafs,
                        'normal_vaf' : normal_vafs,
                        'callers_agree' : callers_aggree,
                        'supporters_aggree' : supporters_aggree,
                        'supporters' : supporters,
                        'callers' : callers,
                        'fraction' : fracts,
                        'variant_effect' : variant_effects,
                        'uniq_call' : uniq_calls,
                        'vcf_chrom' : vcf_chroms,
                        'position' : positions,
                        'call_type' : call_types,
                        'substitution' : substitutions,
                        'color_substitution' : color_substitutions,
                        'max_GnomadEx_af' : max_GnomadEx_afs,
                        'max_GnomadGe_af' : max_GnomadGe_afs,
                        'GnomadEx_af' : GnomadEx_afs_values,
                        'GnomadGe_af' : GnomadGe_afs_values,
                        'gene' : genes,
                        'nearest' : nearests,
                        'tier' : tiers,
                        'polyphen' : polyphens,
                        'cosmic' : cosmics,
                        #'link' : links,
                        #'gene_link' : gene_links,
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
                        'coordinates' : coordinateses
                        })
    distances, cumulative_positions = get_distance(data, chroms, running_lengths)
    data['distance_to_last'] = distances
    data['cumulative_position'] = cumulative_positions
    tools_list = data.tool.unique()
    return data, tools_list


def find_severe(row):
    '''
        Find deleterious mutations.
    '''
    for sig in row.clin_sig.split('&'):
        if sig in ['pathogenic', 'likely_pathogenic']:
            return True
    if row.impact == 'HIGH':
        return True
    elif row.sift == 'deleterious':
        return True
    elif row.fathmm_class == 'CANCER':
        return True
    return False


def filter_for_severe(data):
    '''
        Filter for variants or genes annotated as potentially
        deleterious based on the estimated clinical significance
        of regulatory or protein effects. Only works on uniq lines in the
        dataframe (skips lines repeated once for each caller that agrees on a call).
    '''
    data_severe = data[data.apply(lambda row: find_severe(row), axis = 1)].copy()
    data_severe = data_severe[(data_severe.uniq_call == True)].copy()
    return data_severe


def filter_for_cgc(data):
    '''
        Filter for variants or genes in the cancer gene census.
        Only works on uniq lines in the data frame (skips lines repeated once for each
        caller that agrees on a call).
        Takes only Tier 1 and only variants with HIGH or MODERATE impact.
    '''
    data = data[data.apply(lambda row: row.impact in ['HIGH', 'MODERATE'], axis = 1)].copy()
    data_cgc = data[data.apply(lambda row: row.tier in ['1'], axis = 1)].copy()
    #data_cgc = data_cgc[data_cgc.apply(lambda row: (row.gene == row.nearest) and (row.gene != ''), axis = 1)].copy()
    data_cgc = data_cgc[(data_cgc.uniq_call == True)].copy()
    return data_cgc


def filter_low_confidence(data):
    '''
        Filter for variants not supported by many callers.
    '''
    high_confidence_data = data[(data.HighConfidence == True)].copy()
    return high_confidence_data


def filter_non_pass(data):
    '''
        Filter for variants not supported by many callers.
        '''
    pass_data = data[(data.var_filter.isin(['PASS', 'SUPPORT']))].copy()
    return pass_data


def filter_non_support(data):
    '''
        Filter for variants not supported by many callers.
        '''
    support_data = data[(data.supporters_aggree > 0)].copy()
    return support_data


def filter_supported(data):
    '''
        Filter for variants not supported by many callers.
        '''
    unsupport_data = data[(data.supporters_aggree == 0)].copy()
    return unsupport_data


#  =======================
#  Process Dataframe
#  =======================


def get_upset(data, bad_callers=['manta', 'strelka2_SNVs', 'svaba'],
              sv=False):
    '''
        Find counts for all combinations of callers (except bad callers).
        Only works on uniq lines in the data frame (skips lines repeated once for each
        caller that agrees on a call).
    '''
    if sv:
        if not data.empty:
            data['relevant_callers'] = data.apply(lambda row: tuple(sorted(row.tools.split(','))),axis=1)
            upset_data = pd.DataFrame(data.relevant_callers.value_counts())
        else:
            upset_data = pd.DataFrame({'counts' : [],
                                      'relevant_callers' : [],
                                      'caller_description' : [],
                                      'agree_count' : []
                                      })
            return upset_data
    else:
        data_uniq = data[(data.uniq_call == True)].copy()
        data_uniq['relevant_callers'] = [tuple(sorted([caller for caller in callers if not caller in bad_callers])) for callers in data_uniq.callers]
        upset_data = pd.DataFrame(data_uniq.relevant_callers.value_counts())
    upset_data['counts'] = upset_data.relevant_callers.copy()
    upset_data['relevant_callers'] = upset_data.index
    if not upset_data.empty:
        upset_data['caller_description'] = upset_data.apply(lambda row: ','.join(row.relevant_callers), axis=1)
        upset_data['agree_count'] = upset_data.apply(lambda row: len(row.relevant_callers), axis=1)
        upset_data = upset_data.sort_values(by=['agree_count', 'counts'], ascending=[False, False]).copy()
    else:
        upset_data = upset_data.assign(caller_description=None, agree_count=None)
    return upset_data


def check_caller(row, tool):
    if tool in row.relevant_callers:
        return True
    return False


def get_side_data(upset_data):
    tools = set([tool for tools in upset_data.relevant_callers for tool in tools])
    counts = []
    for tool in tools:
        upset_data_tool = upset_data[upset_data.apply(lambda row: check_caller(row, tool), axis=1)]
        counts.append(sum(upset_data_tool.counts))
    side_data = pd.DataFrame({'tool' : list(tools),
                             'counts' : counts})
    return side_data


def refine_side_data(side_data, data,
                     bad_callers=['manta', 'strelka2_SNVs', 'svaba']):
    '''
        Get counts for 'All somatic' (passing) and 'high confidence'.
    '''
    side_data['counts_bottom'] = 0
    side_data['counts_pass_filter'] = side_data['counts'].copy() # set upper bar
    pass_data = filter_non_pass(data)
    high_confidence_data = filter_low_confidence(data)
    upset_data_pass = get_upset(pass_data,
                                bad_callers=bad_callers)
    side_data_pass = get_side_data(upset_data_pass)
    upset_data_high_confidence = get_upset(high_confidence_data,
                                bad_callers=bad_callers)
    side_data_high_confidence = get_side_data(upset_data_high_confidence)
    side_data['counts_high_confidence'] = side_data_high_confidence.counts.copy()
    side_data['counts_all_somatic_bottom'] = side_data_high_confidence.counts.copy()
    side_data['counts_all_somatic'] = side_data_pass.counts.copy()
    side_data.fillna(0, inplace=True)
    return side_data


def refine_upset(upset_data, data,
                 bad_callers=['manta', 'strelka2_SNVs', 'svaba']):
    '''
        Find counts for all combinations of callers (except bad callers).
        Only works on uniq lines in the data frame (skips lines repeated once for each
        caller that agrees on a call).
    '''
    upset_data['counts_bottom'] = 0
    upset_data['counts_pass_filter'] = upset_data['counts'].copy() # set upper bar
    pass_data = filter_non_pass(data)
    high_confidence_data = filter_low_confidence(data)
    upset_data_pass = get_upset(pass_data,
                                bad_callers=bad_callers)
    upset_data_high_confidence = get_upset(high_confidence_data,
                                           bad_callers=bad_callers)
    upset_data['counts_high_confidence'] = upset_data_high_confidence.counts.copy()
    upset_data['counts_all_somatic_bottom'] = upset_data_high_confidence.counts.copy()
    upset_data['counts_all_somatic'] = upset_data_pass.counts.copy()
    upset_data.fillna(0, inplace=True)
    return upset_data


def refine_upset_sv(upset_data, sv_data_high,
                    bad_callers=[]):
    '''
        Find counts for all combinations of callers (except bad callers).
        Only works on uniq lines in the data frame (skips lines repeated once for each
        caller that agrees on a call).
        '''
    upset_data['counts_high_confidence_bottom'] = 0
    upset_data['counts_all_somatic'] = upset_data['counts'].copy() # set upper bar
    upset_data_high_confidence = get_upset(sv_data_high,
                                           bad_callers=bad_callers,
                                           sv=True)
    upset_data['counts_high_confidence'] = upset_data_high_confidence.counts.copy()
    upset_data['counts_all_somatic_bottom'] = upset_data_high_confidence.counts.copy()
    upset_data['counts_all_somatic'] = upset_data.counts.copy()
    upset_data.fillna(0, inplace=True)
    return upset_data


def wrap_row(values, n=3):
    '''
        wraps row every three items in a comma
        separated list.
    '''
#    values = value.split(',')
    triplets = [values[i * n:(i + 1) * n] for i in range((len(values) + n - 1) // n )]
    wrapped = ','.join([','.join(tri) for tri in triplets])
    return wrapped


def clean_sv_table(sv_data, organism, cosmic_census_file):
    '''
        Filter for Tier1 in one GCG gene if DisruptL or DisruptR cross a tier1 gene
    '''
    if not sv_data.empty:
        svs = CNV_SV(organism=organism,
                     cosmic_census_file=cosmic_census_file)
        sv_data['Cancer_census'] = sv_data.apply(lambda row: svs.get_genes(row, other_fields=['DisruptR', 'DisruptL']), axis=1)
        sv_data['DisruptL'] = sv_data.apply(lambda row: svs.get_genes(row, field='DisruptL'), axis=1)
        sv_data['DisruptR'] = sv_data.apply(lambda row: svs.get_genes(row, field='DisruptR'), axis=1)
        sv_data['qualify'] = sv_data.apply(lambda row: svs.get_sv_cgc(row), axis=1)
        sv_data = sv_data[(sv_data.qualify)].copy()
        if not sv_data.empty:
            sv_data['pos1'] = sv_data.apply(lambda row: '{}:{}-{}'.format(row.chr1,
                                                                          row.start1,
                                                                          row.end1), axis=1)
            sv_data['pos2'] = sv_data.apply(lambda row: '{}:{}-{}'.format(row.chr2,
                                                                          row.start2,
                                                                          row.end2), axis=1)
        else:
            sv_data = sv_data.assign(pos1=None, pos2=None,
                                     type=None, DisruptL=None, DisruptR=None)
    else:
        sv_data = sv_data.assign(pos1=None, pos2=None,
                                 type=None, DisruptL=None, DisruptR=None)
    if not sv_data.empty:
        sv_data['DisruptL'] = sv_data.apply(lambda row: ' '.join(row.DisruptL), axis=1)
        sv_data['DisruptR'] = sv_data.apply(lambda row: ' '.join(row.DisruptR), axis=1)
        sv_table_data = sv_data[['pos1', 'pos2', 'type', 'DisruptL', 'DisruptR']].copy()
        sv_table_data.columns = ['Coordinates1', 'Coordinates2', 'Type', 'DisruptL', 'DisruptR']
    else:
        sv_table_data = pd.DataFrame({'Coordinates1' : [], 'Coordinates2' : [],
                                     'Type' : [], 'DisruptL' : [], 'DisruptR' : []})
    return sv_table_data


def clean_cnv_table(cnv_data, kind='Amplification'):
    '''
        Filter for Tier1 in one GCG gene.
    '''
    if not cnv_data.empty:
        cnv_data = cnv_data[(cnv_data.kind == kind)].copy()
        if not cnv_data.empty:
            cnv_data['log2_abs'] = cnv_data.apply(lambda row: abs(row['log2']), axis=1)
            cnv_data = cnv_data.sort_values(by=['log2_abs'], ascending=[False])
            cnv_data['log2'] = cnv_data.apply(lambda row: round(row.log2, 2), axis=1)
            #temp: only show rows with genes.
            cnv_data['genes_tier1'] = cnv_data.apply(lambda row: row.Cancer_census_tier1, axis=1)
            cnv_data['genes_tier2'] = cnv_data.apply(lambda row: row.Cancer_census_tier2, axis=1)
            cnv_data['size_kb'] = cnv_data.apply(lambda row: round(((row.end - row.start) / 1000), 2), axis=1)
            cnv_data['coordinates'] = cnv_data.apply(lambda row: '{}:{}-{}'.format(row.chr,
                                                                                   row.start,
                                                                                   row.end),
                                                     axis=1)
            cnv_data = cnv_data[(cnv_data.astype(str).genes_tier1 != '')].copy()
        else:
            cnv_data = cnv_data.assign(genes_tier1=None, genes_tier2=None,
                                       size_kb=None, coordinates=None)
    else:
        cnv_data = cnv_data.assign(genes_tier1=None, genes_tier2=None,
                                   size_kb=None, coordinates=None)
    cols = ['coordinates', 'size_kb', 'log2', 'genes_tier1', 'genes_tier2', 'cytoband']
    #cols = ['coordinates', 'size_kb', 'log2', 'genes_tier1', 'cytoband']
    cnv_data = cnv_data[cols].copy()
    cnv_data.columns = ['Coordinates', 'Size (Kb)', 'Log2', 'Tier1 CGC', 'Tier2 CGC', 'Cytoband']
    return cnv_data


def clean_hgvs(AAMutation):
    '''
        Replace URI-escaped characters and
    '''
    return AAMutation.replace('%3D', '=')


def shorten_AA(AAMutation, clean=True):
    '''
        Lengthen to the three letter AA code
    '''
    AA_dict = {'Cys': 'C', 'Asp': 'D', 'Ser': 'S', 'Gln': 'Q', 'Lys': 'K',
            'Ile': 'I', 'Pro': 'P', 'Thr': 'T', 'Phe': 'F', 'Asn': 'N',
            'Gly': 'G', 'His': 'H', 'Leu': 'L', 'Arg': 'R', 'Trp': 'W',
            'Ala': 'A', 'Val':'V', 'Glu': 'E', 'Tyr': 'Y', 'Met': 'M',
            'Ter' : '*'}
    short_mutation = []
    skip_until = -1
    for i, char in enumerate(AAMutation):
        if i > skip_until:
            if AAMutation[i:i + 3] in AA_dict:
                short_mutation += AA_dict[AAMutation[i:i + 3]]
                skip_until = i + 2
            else:
                short_mutation += char
    if clean:
        clean_hgvs(AAMutation)
    return ''.join(short_mutation)


def get_rank(count):
    '''
        Convert to rank for table.
    '''
    if count == '':
        return 0
    else:
        return int(count)


def clean_var_table(data_cgc, impact='HIGH', germ=False):
    '''
        Prep data for CGC tables in report.
    '''
    if not data_cgc.empty:
        data_cgc['coordinates'] = data_cgc.apply(lambda row: '{}:{}'.format(row.vcf_chrom,
                                                                            row.position), axis=1)
    data_cgc.loc[(data_cgc.fathmm_pred == 1000), 'fathmm_pred'] = '' # clean fake value used for sort
    if germ:
        data_cgc.loc[(data_cgc.baf == 'MISSING'), 'baf'] = np.nan # leave baf blank for non het SNPs
        order = ['sift_rank', 'baf', 'cosmic_rank']
    else:
        order = ['sift_rank', 'vaf', 'cosmic_rank']
    if impact:
        data_cgc = data_cgc[(data_cgc.impact == impact)].copy()
    if impact == 'HIGH':
        if germ:
            cols = ['gene', 'HGVSp_short', 'coordinates', 'variant_effect',
                    'cosmic', 'cosmic_count', 'normal_vaf', 'baf']
        else:
            cols = ['gene', 'HGVSp_short', 'coordinates', 'variant_effect',
                    'cosmic', 'cosmic_count', 'vaf']
    else:
        if germ:
            cols = ['gene', 'HGVSp_short', 'coordinates', 'variant_effect',
                    'cosmic', 'cosmic_count', 'normal_vaf', 'polyphen', 'fathmm_somatic',
                    'sift']
        else:
            cols = ['gene', 'HGVSp_short', 'coordinates', 'variant_effect',
                    'cosmic', 'cosmic_count', 'vaf', 'polyphen', 'fathmm_somatic',
                    'sift']
    if not data_cgc.empty:
        data_cgc['HGVSp_short'] = data_cgc.apply(lambda row : shorten_AA(row.HGVSp, clean=True), axis=1)
        i = 0 # lookup cosmic variant to find matching AA change
        data_cgc['cosmic'] = data_cgc.apply(lambda row : row.cosmic.split('&')[i], axis=1).copy()
        data_cgc['cosmic_count'] = data_cgc.apply(lambda row : row.cosmic_count.split('&')[i], axis=1).copy()
#        data_cgc['variant_effect'] = data_cgc.apply(lambda row : get_variant_classification(row.variant_effect,
#                                                                                            row.call_type,
#                                                                                            row.substitution.split('>')[0],
#                                                                                            row.substitution.split('>')[-1]),
#                                                    axis=1).copy()
        # Create the dictionary that defines the order for sorting
        data_cgc['cosmic_rank'] = data_cgc.apply(lambda row : get_rank(row.cosmic_count), axis=1).copy()
        sift_order = ['deleterious', 'deleterious_low_confidence', 'tolerated', 'tolerated_low_confidence']
        sort_index = dict(zip(sift_order, range(len(sift_order))))
        data_cgc['sift_rank'] = data_cgc['sift'].map(sort_index)
        fathmm_order = ['CANCER', 'PASSENGER/OTHER']
        fathmm_sort_index = dict(zip(fathmm_order, range(len(fathmm_order))))
        data_cgc['fathmm_rank'] = data_cgc['fathmm_class'].map(fathmm_sort_index)
        data_cgc = data_cgc.sort_values(by=order,
                                        ascending=[True, False, False]).copy()
    else:
        data_cgc = data_cgc.assign(coordinates=None,
                                   variant_effect=None,
                                   cosmic_rank=None,
                                   HGVSp_short=None,
                                   sift_rank=None,
                                   fathmm_class=None,
                                   fathmm_rank=None)
    data_cgc = data_cgc[cols].copy()
    if germ:
        final_names = ['Gene', 'Protein change', 'Coordinates', 'Variant classification',
                       'CosmicID', 'Cosmic count', 'Normal_VAF', 'PolyPhen', 'FATHMM SOMATIC',
                       'SIFT']
    else:
        final_names = ['Gene', 'Protein change', 'Coordinates', 'Variant classification',
                       'CosmicID', 'Cosmic count', 'VAF', 'PolyPhen', 'FATHMM SOMATIC',
                       'SIFT']
    data_cgc.columns = final_names[0:len(data_cgc.columns)]
    return data_cgc


def summarize_calling_light(data, sv=False, sv_high=False):
    '''
        Find counts for all combinations of callers (except bad callers).
        Only works on uniq lines in the data frame (skips lines repeated once for each
        caller that agrees on a call).
    '''
    if sv:
        table_all = pd.DataFrame({'counts' : [data.type.count(), sv_high.type.count()],
                                  'call_type' :['All somatic', 'High confidence']},
                                 columns=['call_type', 'counts'])
    else:
        data_uniq = data[(data.uniq_call == True)].copy()
        table_all = pd.DataFrame({'counts' : [data_uniq.call_type.count(),
                                              data_uniq[(data_uniq.HighConfidence)].call_type.count()],
                                 'call_type' :['All somatic', 'High confidence']},
                                 columns=['call_type', 'counts'])
    return table_all


def summarize_calling(data, sv=False, sv_high=False):
    '''
        Find counts for all combinations of callers (except bad callers).
        Only works on uniq lines in the data frame (skips lines repeated once for each
        caller that agrees on a call).
    '''
    if sv:
        table_data = pd.DataFrame(data.type.value_counts())
        table_data = table_data.rename(index=str, columns={"type": "call_type"}).copy()
        table_data['counts'] = table_data.call_type.copy()
        table_data['call_type'] = table_data.index
        high_conf_table_data = pd.DataFrame(sv_high.type.value_counts())
        high_conf_table_data = high_conf_table_data.rename(index=str,
                                                          columns={"type": "call_type"}).copy()
        high_conf_table_data['counts'] = high_conf_table_data.call_type.copy()
        high_conf_table_data['call_type'] = high_conf_table_data.index
        high_conf_table_data['call_type'] = 'High confidence ' + high_conf_table_data['call_type']
    else:
        data_uniq = data[(data.uniq_call == True)].copy()
        table_data = pd.DataFrame(data_uniq.call_type.value_counts())
        table_data['counts'] = table_data.call_type.copy()
        table_data['call_type'] = table_data.index
        high_conf_table_data = pd.DataFrame(data_uniq[(data_uniq.HighConfidence)].call_type.value_counts())
        high_conf_table_data['counts'] = high_conf_table_data.call_type.copy()
        high_conf_table_data['call_type'] = high_conf_table_data.index
        high_conf_table_data['call_type'] = 'High confidence ' + high_conf_table_data['call_type']
    high_conf_table_data.index = high_conf_table_data['call_type']
    table_all = pd.concat([table_data, high_conf_table_data])
    return table_all


def prep_cov_by_chrom_exome(exome_cov):
    '''
        Calc normalized coverage for Exome projects.
    '''
    data = pd.read_csv(exome_cov, sep='\t')
    data['chrom'] = data.apply(lambda row: row.Target.split(':')[0], axis=1)
    average_coverage = data.average_coverage.mean()
    data['normalized_coverage'] = data.apply(lambda row: row.average_coverage / average_coverage, axis=1)
    return data


def prep_cov_by_chrom_wgs(wgs_cov):
    '''
        Load normalized coverage for WGS projects from Binest output.
    '''
    if wgs_cov == 'NA':
        return pd.DataFrame({'normalized_coverage' : [], 'chrom' : []})
    data = pd.read_csv(wgs_cov, sep='\t', dtype={'CHROM' : str})
    data.rename(columns={'NORMALIZED_SIZE' : 'normalized_coverage', 'CHROM' : 'chrom'}, inplace=True)
    return data


def get_joint_call_percent(data, tools_list):
    '''
    Return a percent of the calls which were joint calls at each VAF
    '''
    vaf = []
    percent_joint = []
    tools = []
    for i, tool in enumerate(tools_list):
        vaf += [percent + 1 for percent in list(range(100))]
        percent_joint_tool = [0 for percent in list(range(100))]
        tools += [tool for percent in list(range(100))]
        tool_data = data[(data.tool == tool)].copy()
    
        if len(tool_data.vaf) > 1:
            total = len(tool_data.vaf)
            for percent in list(range(100)):
                tool_data_per = len(tool_data.vaf[(percent < tool_data.vaf) & (tool_data.vaf <= percent + 1)])
                tool_data_joint_per = len(tool_data.vaf[(percent < tool_data.vaf) & (tool_data.vaf <= percent + 1) & (tool_data.callers_agree > 1)])
                if tool_data_per == 0:
                    percent_joint_tool[percent] = 0
                else:
                    percent_joint_tool[percent] = (tool_data_joint_per / float(tool_data_per)) * 100
        percent_joint += percent_joint_tool

    joint_counts = {'vaf' : vaf,
                   'percent_joint' : percent_joint,
                   'tool' : tools}
    joint_counts_data = pd.DataFrame(joint_counts)
    return joint_counts_data


