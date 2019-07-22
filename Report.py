#!/usr/bin/env python2.7
#
#   USAGE:
#   DESCRIPTION:
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
import os
import sys
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
bin_dir = os.path.abspath(parent_dir + '/bin')
sys.path.append(bin_dir)
util_dir = os.path.abspath(parent_dir + '/util')
sys.path.append(util_dir)
import argparse
import logging as log
import pipe
import re
import Colorer
import json
import pandas as pd
import datetime
import getpass
##########################################################################
##############                    Functions                   ############
##########################################################################


def resolve(file, info, fast=True, override_resolve=False):
    '''
        Locate file if possible. Skip if this runs as part of an
        entire pipeline (then default filename should work)
    '''
    if info.resolve or override_resolve:
        file = info.resolve_input_path([file], fast=fast)
        if not file:
            return 'NA'
        return file[0]
    return file


def get_dir(info, pair_name, invert=False):
    '''
        Get sample dir if pipeline started earlier and
        VCFs are in the current output directory. Alternately,
        get the VCFs from the current input directory.
    '''
    tumor = info.pair_info[pair_name].tumor
    normal = info.pair_info[pair_name].normal
    if not invert:
        if not info.resolve:
            sample_dir = info.pair_info[pair_name].sample_dir_in[0]
            normal_dir_in = info.sample_info[normal].sample_dir_in[0]
            tumor_dir_in = info.sample_info[tumor].sample_dir_in[0]
        else:
            sample_dir = info.pair_info[pair_name].sample_dir[0]
            normal_dir_in = info.sample_info[normal].sample_dir[0]
            tumor_dir_in = info.sample_info[tumor].sample_dir[0]
    else:
        if info.resolve:
            sample_dir = info.pair_info[pair_name].sample_dir_in[0]
            normal_dir_in = info.sample_info[normal].sample_dir_in[0]
            tumor_dir_in = info.sample_info[tumor].sample_dir_in[0]
        else:
            sample_dir = info.pair_info[pair_name].sample_dir[0]
            normal_dir_in = info.sample_info[normal].sample_dir[0]
            tumor_dir_in = info.sample_info[tumor].sample_dir[0]
    return sample_dir, tumor_dir_in, normal_dir_in


def reconcile(dict_a, dict_b):
    '''
        Grab files in alt input directories if they exist there.
        Only runs on highly convoluted projects with a high mix of
        ER and kancero run steps and directories.
    '''
    new_dict = {}
    for key in dict_a.keys():
        try:
            alt = dict_a[key][0]
        except (KeyError, TypeError):
            alt = 'NA'
        try:
            alt_b = dict_b[key][0]
        except (KeyError, TypeError):
            alt_b = 'NA'
        if dict_a[key] == 'NA' or alt == 'NA':
            if dict_b[key] != 'NA' or alt_b != 'NA':
                new_dict[key] = dict_b[key]
            else:
                new_dict[key] = dict_a[key]
        else:
            new_dict[key] = dict_a[key]
    return new_dict



def get_version(step_name, info, json_templates_file='config/PipelineSNV_beta.json'):
    '''
    Return the caller software version
    '''
    step_templates = pipe.read_template(info.parent_dir, json_templates_file)
    version = step_templates[step_name]['version']
    libraries = step_templates[step_name]['libraries']
    if info.library in libraries:
        return version
    return False


def make_manifest(info, pair_name, sample_dir_in,
                  tumor_dir_in, normal_dir_in):
    '''
        Write manifest for reports script.
    '''
    report_info = {}
    # ========================
    # General info
    # ========================
    report_info['project'] = info.project
    report_info['project_name'] = info.project_name
    report_info['library'] = info.library
    report_info['sample_id'] = pair_name
    report_info['organism'] = info.genome_templates[info.reference]['organism']
    report_info['severe'] = info.severe
    tumor = info.pair_info[pair_name].tumor
    normal = info.pair_info[pair_name].normal
    report_info['tumor'] = tumor
    report_info['normal'] = normal
    # ========================
    # Tool info
    # ========================
    # Alignment
    align_names = ['BWA', 'ShortAlignMark', 'GATK', 'Novosort']
    align_tools = ['align_bwa_mem', 'short_align_mark', 'fixmate', 'novosort_mark_dup']
    align_versions = [get_version(step_name, info, json_templates_file='config/preprocess_beta.json') for step_name in align_tools]
    report_info['align_refs'] = {'Tool' : align_names,
                'Version' : align_versions}
    # Calling
    calling_names = ['Strelka2', 'Lancet', 'Manta', 'Facets',
                     'Excavator2', 'Svaba', 'Svaba', 'Mutect2', 'Mutect2',
                     'Mantis', 'Mantis', 'Lumpy', 'SVtyper', 'Bicseq2',
                     'OptiType', 'Kourami', 'HaplotypeCaller']
    calling_tools = ['strelka2', 'lancet_exome', 'manta_wgs', 'facets_exome',
                     'excavator2_target', 'svaba_wgs', 'svaba_exome',
                     'mutect2_wgs', 'mutect2_exome', 'mantis_wgs', 'mantis_exome', 'lumpy_wgs',
                     'svtyper', 'bicseq2_wgs', 'optitype',
                     'kourami', 'haplotypecaller']
    calling_versions = [get_version(step_name, info, json_templates_file='config/PipelineSNV_beta.json') for step_name in calling_tools]
    report_info['calling_refs'] = {'Tool' : calling_names,
                    'Version' : calling_versions}
    # Annotation
    annot_names = ['VEP']
    annot_tools = ['vep']
    annot_versions = [get_version(step_name, info, json_templates_file='config/Post_process.json') for step_name in annot_tools]
    report_info['annot_refs'] = {'Tool' : annot_names,
                'Version' : annot_versions}
    report_info['VEP_version'] = info.genome_templates[info.reference]['annotation']['VEP_version']
    report_info['pipeline_version'] = info.pipeline_version
    report_info['platform'] = 'platform'
    if info.analyst == 'False':
        analysts = pipe.read_template(info.parent_dir,
                                      'config/analysts.json')
        info.analyst = getpass.getuser()
        try:
            info.analyst = analysts[analyst]['name']
        except KeyError:
            log.error('Unknown analyst. Pleas use --analyst flag')
            sys.exit(0)
    report_info['analyst'] = info.analyst
    # ========================
    # VCF files
    # ========================
    original_json_templates_file = info.json_templates_file
    info.json_templates_file = 'config/Pipeline_plus.json'
    pipe.sample_dir_in = list(sample_dir_in)
    report_info['reports_out_dir'] = info.out_dir + '/compbio/Reports'
    report_info['chroms'] = info.chroms
    report_info['out_dir'] = info.out_dir + '/compbio/Reports/tmp/' + pair_name + '/'
    union_annotated_vaf = [pipe.sample_dir_in[0] + '/' +
                           pair_name + '.snv.indel.supplemental.v' +
                           info.pipeline_version + '.annotated.vcf']
    union_annotated_vaf = resolve(union_annotated_vaf[0], info)
    if union_annotated_vaf == 'NA':
        union_annotated_vaf = [pipe.sample_dir_in[0] + '/annotated/' +
                               pair_name + '.snv.indel.supplemental.v' +
                               info.pipeline_version + '.annotated.vcf']
        union_annotated_vaf = resolve(union_annotated_vaf[0], info)
    if union_annotated_vaf == 'NA':
        log.error('Missing union_annotated_vaf ' + union_annotated_vaf)
    report_info['union_annotated_vaf'] = [union_annotated_vaf]
    # MAF
    maf = [pipe.sample_dir_in[0] + '/' +
           pair_name + '.snv.indel.final.v' +
           info.pipeline_version + '.annotated.maf']
    maf = resolve(maf[0], info)
    if maf == 'NA':
        maf = [pipe.sample_dir_in[0] + '/annotated/' +
               pair_name + '.snv.indel.final.v' +
               info.pipeline_version + '.annotated.maf']
        maf = resolve(maf[0], info)
    if maf == 'NA':
        log.error('Missing maf ' + maf)
    report_info['maf'] = [maf]
    # Mutational Sigs
    tool = 'deconstructsig'
    deconstructsig_version = info.get_software_version('deconstructsig',
                                                       json_templates_file='config/Post_process.json')
    if info.port or info.resolve_decon:
        tool_v = 'deconstructsig'
    else:
        tool_v = 'deconstructsig_' + deconstructsig_version
    # Switch this section to handle non-prexisting deconstructsig
    tool_dir = pipe.sample_dir_in[0] + '/' + tool_v + '/'
    if info.resolve_decon:
        signatures = resolve(tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.txt', info, fast=False, override_resolve=True)
        tri_nuc_file = resolve(tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.trinucleotidecounts.txt', info, fast=False, override_resolve=True)
        reconstructed = resolve(tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.reconstructed.txt', info, fast=False, override_resolve=True)
        diff_txt = resolve(tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.diff.txt', info, fast=False, override_resolve=True)
    else:
        signatures = tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.txt'
        tri_nuc_file = tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.trinucleotidecounts.txt'
        reconstructed = tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.reconstructed.txt'
        diff_txt = tool_dir + '/' + report_info['tumor'] + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.diff.txt'
    report_info['tri_nuc_file'] = [tri_nuc_file]
    report_info['reconstructed'] = [reconstructed]
    report_info['diff_txt'] = [diff_txt]
    report_info['signatures'] = [signatures]
    # Mantis
    tool = 'mantis'
    mantis_version = info.get_software_version('mantis_wgs',
                                               json_templates_file='config/PipelineSNV_beta.json')
    if info.port or info.resolve:
        tool_v = 'mantis'
    else:
        tool_v = 'mantis_' + mantis_version
    if info.library == 'WGS':
        library = info.library
    elif info.library == 'Exome':
        library = 'WXS'
    mantis_file = pipe.sample_dir_in[0] + '/' + tool_v + '/' + pair_name + '.' + tool + '.v' + mantis_version + '.'  + library + '.txt.status'
    mantis_file = resolve(mantis_file, info)
    # try old output name
    if mantis_file == 'NA':
        mantis_file = pipe.sample_dir_in[0] + '/' + tool_v + '/' + pair_name + '.' + tool + '.v' + mantis_version + '.'  + library + '-targeted.txt.status'
        mantis_file = resolve(mantis_file, info)
    report_info['mantis'] = [mantis_file]
    tool = 'optitype'
    optitype_version = info.get_software_version('optitype',
                                                 json_templates_file='config/PipelineSNV_beta.json')
    if info.port or info.resolve:
        tool_v = 'optitype'
    else:
        tool_v = 'optitype_' + optitype_version
    hla_file = normal_dir_in + '/analysis/' + tool_v + '/' + normal + '_' + tool + '.v' + optitype_version + '_result.tsv'
    hla_file = resolve(hla_file, info)
    # get old HLA filename
    if hla_file == 'NA':
        hla_file = pipe.sample_dir_in[0] + '/' + tool_v + '/' + pair_name + '_' + tool + '.v' + optitype_version + '_result.tsv'
        hla_file = resolve(hla_file, info)
    report_info['hla_file'] = [hla_file]
    # kourami
    tool = 'kourami'
    kourami_version = info.get_software_version('kourami',
                                                 json_templates_file='config/PipelineSNV_beta.json')
    if info.port or info.resolve:
        tool_v = tool
    else:
        tool_v = tool + '_' + kourami_version
    kourami_file = pipe.sample_dir_in[0] + '/' + tool_v + '/' + normal + '.result'
    kourami_file = resolve(kourami_file, info)
    report_info['kourami_file'] = [kourami_file]
    tool = 'haplotypecaller'
    haplotypecaller_version = info.get_software_version('haplotypecaller')
    haplotypecaller_dir = [normal_dir_in + '/variants/']
    if normal in ['NA12878']:
        baf_txt = 'NA' # placeholder file for tumor-only projects
    else:
        tool_v = 'baf'
#        baf_txt = haplotypecaller_dir[0] + '/' + normal + '.' + tool + '.v' + haplotypecaller_version + '.baf.txt'
#        if info.resolve_baf:
#            baf_txt = resolve(baf_txt, info)
#            if baf_txt == 'NA':
        baf_txt = pipe.sample_dir_in[0] + '/' + tool_v + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.baf.txt' # BAF file
        if info.resolve_baf:
            baf_txt = resolve(baf_txt, info, override_resolve=True) # resolve old files
    report_info['baf_file'] = [baf_txt]
    hc_vcf = haplotypecaller_dir[0] + '/' + normal + '.recalibrated.haplotypeCalls.norm.annotated.vcf'
    if info.resolve_hc:
        hc_vcf = resolve(hc_vcf, info, override_resolve=True) # resolve old files
    report_info['hc_vcf'] = [hc_vcf]
    if info.library == 'WGS':
        sv_bedpe = [pipe.sample_dir_in[0] + '/SVAnnotation/' +
                    pair_name + '.sv.annotated.v' + info.pipeline_version +
                    '.somatic.supplemental.bedpe']
        sv_bedpe = resolve(sv_bedpe[0], info)
        report_info['sv_bedpe'] = [sv_bedpe]
        sv_bedpe_high = [pipe.sample_dir_in[0] + '/SVAnnotation/' +
                         pair_name + '.sv.annotated.v' + info.pipeline_version +
                         '.somatic.high_confidence.supplemental.bedpe']
        sv_bedpe_high = resolve(sv_bedpe_high[0], info)
        report_info['sv_bedpe_high'] = [sv_bedpe_high]
    cnv_file = [pipe.sample_dir_in[0] + '/SVAnnotation/CNV/' +
                pair_name + '.cnv.annotated.v' + info.pipeline_version +
                '.supplemental.bed']
    cnv_file = resolve(cnv_file[0], info)
    report_info['cnv_file'] = [cnv_file]
    exome_cov_n = normal_dir_in + '/qc/' + normal + '.DepthOfCoverage.sample_interval_summary'
    exome_cov_n = resolve(exome_cov_n, info, override_resolve=True) # resolve pre-existing QC files
    report_info['exome_cov_n'] = [exome_cov_n]
    exome_cov_t = tumor_dir_in + '/qc/' + tumor + '.DepthOfCoverage.sample_interval_summary'
    exome_cov_t = resolve(exome_cov_t, info, override_resolve=True) # resolve pre-existing QC files
    report_info['exome_cov_t'] = [exome_cov_t]
    report_info['karyotype'] = [info.genome_templates[info.reference]['karyotype']]
    info.json_templates_file = original_json_templates_file
    return report_info


def write_report_config(report_info, create_reports_json):
    '''
        Write JSON file with sample name and location for report writing.
    '''
    with open(create_reports_json[0], 'w') as outfile:
        json.dump(report_info, outfile, indent=4)
    return True


#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def create_project_level(info, pipeline_steps):
    '''
        Make array jobs for project-level reports.
    '''
    tool = 'project_reports'
    type = 'project_reports'
    pipe.reference = info.reference
    pipe.parent = [info.parent_dir]
    pipe.pipeline_version = info.pipeline_version
    pipe.input_vcfs  = []
    pipe.input_files = []
    step_names = []
    reports_out_dir = info.out_dir + '/compbio/Reports'
    # ========================
    # Make working directory
    # ========================
    reports_tmp_dir = reports_out_dir + '/tmp/' + info.project_name + '/'
    if not os.path.isdir(reports_tmp_dir):
        os.makedirs(reports_tmp_dir, 0770)
    pipe.reports_tmp_dir = [reports_tmp_dir]
    # ========================
    # Make file manifests
    # ========================
    pipe.create_reports_json = [reports_tmp_dir + '/project_report_v'  + pipe.pipeline_version
                                + '.json']
    report_info = {
        'out_dir' : info.out_dir + '/compbio/Reports/tmp/' + info.project_name + '/',
        'sample_metadata' : False,
        'project' : info.project,
        'project_name' : info.project_name,
        'library' : info.library,
        'sample_ids' : {}}
    for pair_name in set(info.pair_names):
        sample_dir, tumor_dir, normal_dir = get_dir(info, pair_name)
        report_info['sample_ids'][pair_name] = make_manifest(info, pair_name, sample_dir, tumor_dir, normal_dir)
        sample_dir_in_invert, tumor_dir_in_invert, normal_dir_in_invert = get_dir(info, pair_name, invert=True)
        report_info_alt = make_manifest(info, pair_name, sample_dir_in_invert, tumor_dir_in_invert, normal_dir_in_invert)
        report_info['sample_ids'][pair_name] = reconcile(report_info['sample_ids'][pair_name], report_info_alt)
        pipe.input_vcfs.append(report_info['sample_ids'][pair_name]['union_annotated_vaf'][0])
        pipe.input_files.append(report_info['sample_ids'][pair_name]['maf'][0])
        pipe.input_files.append(report_info['sample_ids'][pair_name]['signatures'][0])
    write_report_config(report_info, pipe.create_reports_json)
    pipe.report_project = parent_dir + '/plotting/report_project.py'
    pipe.report_md_external = [reports_tmp_dir + '/' + info.project_name + '.v6.final.report.md']
    pipe.report_md_internal = [reports_tmp_dir + '/' + info.project_name + '.v6.supplemental.report.md']
    pipe.report_html_internal = [reports_out_dir + '/' + info.project_name + '.v6.supplemental.report.html']
    pipe.report_html_external = [reports_out_dir + '/' + info.project_name + '.v6.final.report.html']
    # ========================
    # Make sample reports
    # ========================
    step_names.append('project_report_md_external')
    if info.library == 'WGS':
        pipe.nav = 'nav_wgs'
    elif info.library == 'Exome':
        pipe.nav = 'nav_exome'
    pipe.toc_sidebarL = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/toc-sidebar.html']
    pipe.pandoc_toc_sidebar_dir = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/']
    # external
    pipe.report_md = list(pipe.report_md_external)
    pipe.report_html = list(pipe.report_html_external)
    pipe.header_file = [reports_tmp_dir + '/' + info.project_name + '.v6.report_header.txt']
    step_names.append('report_html')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      info=info)
    # plot internal
#    step_names = ['project_report_md_internal']
#    step_names.append('report_html')
#    pipe.header_file = [reports_tmp_dir + '/' + info.project_name + '.v6.supplemental.report_header.txt']
#    pipe.report_md = list(pipe.report_md_internal)
#    pipe.report_html = list(pipe.report_html_internal)
#    pipeline_steps += pipe.make_chain(step_names=step_names,
#                                      new_script_file=False,
#                                      info=info)
    return pipeline_steps, 1


def create_reports(info, pipeline_steps, sample):
    '''
        Make array jobs for create_reports.
    '''
    pair_name = sample
    tool = 'create_reports'
    type = 'create_reports'
    pipe.reference = info.reference
    pipe.parent = [info.parent_dir]
    pipe.pipeline_version = info.pipeline_version
    step_names = []
    reports_out_dir = info.out_dir + '/compbio/Reports'
    # ========================
    # Make working directory
    # ========================
    reports_tmp_dir = reports_out_dir + '/tmp/' + pair_name + '/'
    if not os.path.isdir(reports_tmp_dir):
        os.makedirs(reports_tmp_dir, 0770)
    pipe.reports_tmp_dir = [reports_tmp_dir]
    # ========================
    # Make file manifests
    # ========================
    pipe.create_reports_json = [reports_tmp_dir + '/' + pair_name
                                + '_v'  + pipe.pipeline_version
                                + '.json']
    sample_dir, tumor_dir, normal_dir = get_dir(info, pair_name)
    report_info = make_manifest(info, pair_name, sample_dir, tumor_dir, normal_dir)
    sample_dir_in_invert, tumor_dir_in_invert, normal_dir_in_invert = get_dir(info, pair_name, invert=True)
    report_info_alt = make_manifest(info, pair_name, sample_dir_in_invert, tumor_dir_in_invert, normal_dir_in_invert)
    report_info = reconcile(report_info, report_info_alt)
    write_report_config(report_info, pipe.create_reports_json)
    # ========================
    # Organize input
    # ========================
    pipe.union_annotated_vaf = report_info['union_annotated_vaf']
    normal = info.pair_info[pair_name].normal
    pipe.trinuc = report_info['tri_nuc_file']
    pipe.reconstructed = report_info['reconstructed']
    pipe.diff = report_info['diff_txt']
    pipe.baf = report_info['baf_file']
    if info.library == 'WGS':
        pipe.sv_bedpe = report_info['sv_bedpe']
        pipe.sv_bedpe_high = report_info['sv_bedpe_high']
    pipe.cnv_file = report_info['cnv_file']
    pipe.karyotype = report_info['karyotype']
    pipe.report_md = [reports_tmp_dir + '/' + pair_name + '.v6.final.report.md']
    pipe.report_md_internal = [reports_tmp_dir + '/' + pair_name + '.v6.supplemental.report.md']
    # ========================
    # Make sample reports
    # ========================
    step_names.append('report_md_internal')
    step_names.append('report_md_internal_exome')
    step_names.append('report_md_external')
    step_names.append('report_md_external_exome')
    pipe.prep_vcf = parent_dir + '/plotting/prep_vcf.py'
    pipe.circos = [reports_out_dir + '/' + pair_name + '.v6.circos.high-conf.html']
    pipe.report_html_internal = [reports_out_dir + '/' + pair_name + '.v6.supplemental.report.html']
    pipe.report_html = [reports_out_dir + '/' + pair_name + '.v6.final.report.html']
    pipe.evidence_in_normal_high = [reports_tmp_dir  + '/' + 'evidence_in_normal_high'  + '.html']
    pipe.cnv = [reports_tmp_dir  + '/' + 'cnv'  + '.html']
    pipe.evidence_in_normal = [reports_tmp_dir  + '/' + 'evidence_in_normal'  + '.html']
    pipe.snv_density = [reports_tmp_dir  + '/' + 'snv_density'  + '.html']
    pipe.vaf_position = [reports_tmp_dir  + '/' + 'vaf_position'  + '.html']
    pipe.caller_agreement = [reports_tmp_dir  + '/' + 'caller_agreement'  + '.html']
    pipe.cnv_position = [reports_tmp_dir  + '/' + 'cnv_position'  + '.html']
    pipe.baf_position = [reports_tmp_dir  + '/' + 'baf_position'  + '.html']
    pipe.upset_sv_var = [reports_tmp_dir  + '/' + 'upset_sv_var'  + '.html']
    pipe.upset_small_var = [reports_tmp_dir  + '/' + 'upset_small_var'  + '.html']
    pipe.upset_large_var = [reports_tmp_dir  + '/' + 'upset_large_var'  + '.html']
    pipe.sv_position = [reports_tmp_dir  + '/' + 'sv_position'  + '.html']
    pipe.variants_all_plots = [reports_tmp_dir  + '/' + 'variants_all_plots'  + '.html']
    pipe.legend = [reports_tmp_dir  + '/' + 'legend'  + '.html']
    # plot internal
    step_names.append('report_html')
    if info.library == 'WGS':
        pipe.nav = 'nav_wgs'
    elif info.library == 'Exome':
        pipe.nav = 'nav_exome'
    pipe.header_file = [reports_tmp_dir + '/' + pair_name + '.v6.report_header.txt']
    pipe.toc_sidebarL = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/toc-sidebar.html']
    pipe.pandoc_toc_sidebar_dir = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    # plot internal
    step_names = ['report_html']
    pipe.header_file = [reports_tmp_dir + '/' + pair_name + '.v6.supplemental.report_header.txt']
    pipe.report_md = list(pipe.report_md_internal)
    pipe.report_html = list(pipe.report_html_internal)
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=False,
                                      info=info)
    return pipeline_steps, len(set(info.pair_names))


def run_reports(info):
    '''
        Function to run test workflow for Reports from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    prior_run_segements = [pipeline_step.step_name for pipeline_step in pipeline_steps if pipeline_step.job_id != '']
    # ========================
    # Check for partial runs of some pipeline steps
    # ========================
    if 'germ_vep' in prior_run_segements or \
            'germ_vep_mouse' in prior_run_segements:
        info.resolve_hc = False
    else:
        info.resolve_hc = True
    if 'vep_mouse' in prior_run_segements or \
            'vep' in prior_run_segements:
        info.resolve = False
    else:
        info.resolve = True
    if 'deconstructsig' in prior_run_segements:
        info.resolve_decon = False
    else:
        info.resolve_decon = True
    if 'calc_baf' in prior_run_segements:
        info.resolve_baf = False
    else:
        info.resolve_baf = True
    prior_segements = ['strelka2', 'lancet', 'lancet_post', 'manta', 'facets', 'excavator2',
                       'lancet_wgs', 'lancet_post_wgs', 'svaba,mutect2', 'mutect2_post',
                       'mantis', 'lumpy', 'svtyper', 'lumpy_post', 'svtyper_filter',
                       'bicseq2', 'optitype', 'kourami', 'annotate', 'annotate_sv_cnv',
                       'deliver', 'deconstructsig', 'baf', 'haplotypecaller', 'haplotypecaller_post', 'annotate_hap']
    for pair_name in set(info.pair_names):
        info.pipe_name = 'create_reports'
        info.cores = 1
        info.h_vmem = '24G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_reports',
                                             filenamer=create_reports,
                                             prior_segements=prior_segements,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)

    info.pipe_name = 'create_project_level'
    info.cores = 1
    info.h_vmem = '24G'
    prior_segements.append('create_reports')
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_project_level',
                                         filenamer=create_project_level,
                                         prior_segements=prior_segements,
                                         pipeline_steps=pipeline_steps)
    info.pipeline_steps = pipeline_steps
    return info



def main():
    '''
        Script to run test workflow for Report.
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
