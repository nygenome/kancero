import logging as log
import pipe
import Post_process
import os
import Report
import pandas as pd
import logging as log
import smtplib
import getpass
import sys
from email.mime.multipart import MIMEMultipart
from email.mime.text import MIMEText

def get_reports(info, pair_name):
    final_report = lookup(info=info, path_from_pair_dir='/' + pair_name + '.v' + info.pipeline_version + '.final.report.html')
    return final_report

def lookup(info, path_from_pair_dir, steps=['report_html']):
    '''Search first in the current project dir and then in the input project dir for
        a file'''
    file = Report.resolve(info,
                          older_dir=info.out_dir + '/compbio/Reports',
                          newer_dir=info.project + '/compbio/Reports',
                          path=path_from_pair_dir,
                          steps=steps)
    return file

def get_deliverables(info, pair_name):
    '''
        Copy files to main directory.
    '''
    #  =================
    #  Copy files
    #  =================
    sample_dir = list(info.pair_info[pair_name].sample_dir)
    sample_dir_in = list(info.pair_info[pair_name].sample_dir_in)
    tumor_final_bam = info.pair_info[pair_name].tumor_final_bam[0]
    normal_final_bam = info.pair_info[pair_name].normal_final_bam[0]
    normal = info.pair_info[pair_name].normal
    tumor_final_bai = tumor_final_bam + '.bai'
    normal_final_bai = normal_final_bam + '.bai'
    bams = [tumor_final_bam, normal_final_bam, tumor_final_bai, normal_final_bai]
    if info.library == 'WGS':
        manta_vcf = [info.results.final_vcfs['manta'][''][pair_name]] # should be manta filtered for delivery
        bicseq2_txt = [info.results.final_vcfs['bicseq2'][''][pair_name]]
        bicseq2_png = [bicseq2_txt[0].replace('.txt', '.png')]
        lumpy_vcf = [info.results.final_vcfs['lumpy'][''][pair_name]]
        svaba_sv_vcf = [info.results.final_vcfs['svaba']['sv'][pair_name]]
    if info.library == 'Exome' and \
            info.genome_templates[info.reference]['organism'] == 'Human':
        facets_txt = [info.results.final_vcfs['facets']['cnv'][pair_name]]
        facets_png = [facets_txt[0].replace('.txt', '.png')]
    lancet_vcf = [info.results.final_vcfs['lancet'][''][pair_name]]
    strelka2_indel_vcf = [info.results.final_vcfs['strelka2']['indel'][pair_name]]
    strelka2_snv_vcf = [info.results.final_vcfs['strelka2']['snv'][pair_name]]
    mutect2_vcf = [info.results.final_vcfs['mutect2'][''][pair_name]]
    svaba_indel_vcf = [info.results.final_vcfs['svaba']['indel'][pair_name]]
    final_vcf = [sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.vcf']
    final_txt = [sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.txt']
    organism = info.genome_templates[info.reference]['organism']
    final_maf = [sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.maf']
    supplemental_vcf = [sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.supplemental.v' + info.pipeline_version + '.annotated.vcf']
    cnv_files = Post_process.CNV_files(info, pair_name)
    if info.library == 'WGS':
        deliverables = manta_vcf + bicseq2_txt + \
                            lumpy_vcf + svaba_sv_vcf + \
                            lancet_vcf + strelka2_indel_vcf + \
                            strelka2_snv_vcf + mutect2_vcf + \
                            svaba_indel_vcf
        cnv_deliverables = [cnv_files.cnv_bed, cnv_files.sv_final_bed_pe,
                            cnv_files.sv_somatic_final_bed_pe, cnv_files.sv_somatic_high_final_bed_pe,
                            cnv_files.sv_somatic_supp_bed_pe, cnv_files.sv_supp_bed_pe, cnv_files.cnv_bed_supp]
    if info.library == 'Exome':
        deliverables = facets_txt + \
                            lancet_vcf + strelka2_indel_vcf + \
                            strelka2_snv_vcf + mutect2_vcf + \
                            svaba_indel_vcf
        cnv_deliverables = [cnv_files.cnv_bed, cnv_files.cnv_bed_supp]
    if organism in ['Human']:
        deliverables += final_vcf + \
                                final_txt + \
                                final_maf + \
                                supplemental_vcf
    else:
        deliverables += final_vcf + \
                                final_txt + \
                                supplemental_vcf
    deliverables_copy = []
    for file in deliverables:
        non_compbio_sample_dir = sample_dir[0].replace('groups/compbio', 'groups/COMPBIO').replace('/compbio', '').replace('/COMPBIO', '/compbio')
        non_compbio_sample_dir_in = sample_dir_in[0].replace('groups/compbio', 'groups/COMPBIO').replace('/compbio', '').replace('/COMPBIO', '/compbio')
        path_after_sample = file.replace(sample_dir[0], '').replace(sample_dir_in[0], '')
        path_after_sample = path_after_sample.replace(non_compbio_sample_dir, '').replace(non_compbio_sample_dir_in, '')
        if len(path_after_sample.replace('//', '/').split('/')) > 2:
            path_after_sample = '/'.join(path_after_sample.replace('//', '/').split('/')[2:]) # skip the directory
        found_file = info.resolve_input_path([sample_dir_in[0] + '/' + path_after_sample], fast=True) #try input dir path
        if not found_file:
            found_file = info.resolve_input_path([sample_dir[0] + '/' + path_after_sample], fast=True)
            if not found_file:
                found_file = info.resolve_input_path([sample_dir[0] + '/' + path_after_sample], fast=True)
                if not found_file:
                    found_file = 'NA'
        if not found_file == 'NA':
            found_file = found_file[0]
        deliverables_copy.append(found_file)
    # add files outside of pair directory
    if not normal in ['NA12878', 'C57BL-6J-TruSeqPCRfree-Mouse']:
        haplotypecaller_dir = info.sample_info[normal].sample_dir_in[0] + '/variants/'
        if info.genome_templates[info.reference]['organism'] == 'Mouse':
            vcf_annotated = haplotypecaller_dir + '/' + normal + '.haplotypeCalls.norm.annotated.vcf'
        elif info.genome_templates[info.reference]['organism'] == 'Human':
            vcf_annotated = haplotypecaller_dir + '/' + normal + '.recalibrated.haplotypeCalls.norm.annotated.vcf'
        found_file = info.resolve_input_path([vcf_annotated], fast=True)
        if not found_file:
            found_file = 'NA'
        deliverables_copy.append(found_file[0])
    report = [get_reports(info, pair_name)]
    pair_names = [pair_name] * (len(deliverables_copy) + len(cnv_deliverables) + len(report) + len(bams))
    return deliverables_copy, cnv_deliverables, report, bams, pair_names

def summarize_files(info, all_files, all_pair_names):
    '''Compose and send email'''
    data = pd.DataFrame({'pair_name': all_pair_names, 'file' : all_files})
    pair_name = list(set(info.pair_names))[0]
    single_setdata = data[data.pair_name == pair_name].file.tolist()
    sample_dir = list(info.pair_info[pair_name].sample_dir)
    tumor = info.pair_info[pair_name].tumor
    normal = info.pair_info[pair_name].normal
    sample_dir_in = list(info.pair_info[pair_name].sample_dir_in)
    file_abbrv = [file.replace(info.project, '').replace(info.out_dir, '') for file in single_setdata]
    for project_dir in info.alternate_project_dirs:
        file_abbrv = [file.replace(project_dir, '') for file in file_abbrv]
    file_abbrv = [file.replace(normal, '*') for file in file_abbrv]
    file_abbrv = [file.replace(tumor, '*') for file in file_abbrv]
    return sorted(list(set(file_abbrv)))

def check_email():
    log.info('Above there is a preview of the delivery email you are about to send. Are you ok with it?')
    while True:
        sys.stdout.write('Do you want to send it? [y/n] ')
        choice = raw_input().lower()
        if 'y' == choice or 'Y' == choice:
            return(True)
            break
        elif 'n' == choice or 'N' == choice:
            return(False)
        else:
            sys.stdout.write('Please answer yes or no.\n\n')

def send_email(email_body, header, to_list, from_address):
    # Send mail
    server = smtplib.SMTP('localhost')
    msg = MIMEMultipart('alternative')
    msg['Subject'] = header
    msg['From'] = from_address
    msg['To'] = ', '.join(to_list)
    msg.attach(MIMEText(email_body, 'plain'))
    for email_address in to_list:
        assert server.verify(email_address)[0] < 550, 'NYGC Delivery user email is invalid'
    assert server.verify(from_address)[0] < 550, 'Current user email is invalid'
    server.sendmail(from_address, to_list, msg.as_string())
    server.quit()
    log.info('Done!\n A delivery request has been sent to ' + ', '.join(to_list))


def send_delivery_email(info, all_files, all_pair_names, manifest_file, test=False):
    '''Compose and send email'''
    summary = summarize_files(info, all_files, all_pair_names)
    lines = []
    lines.append('##########################################################')
    lines.append('# This message has been automatically generated by kancero.')
    lines.append('# Please deliver files for ' + info.project_name)
    lines.append('# Customer: ' + info.customer_name)
    lines.append('# Project: ' + info.project_name)
    lines.append('# Delivery manifest: ' + manifest_file)
    lines.append('# Tumor samples :')
    tumors = set([info.pair_info[pair_name].tumor for pair_name in set(info.pair_names)])
    normals = set([info.pair_info[pair_name].normal for pair_name in set(info.pair_names)])
    lines += tumors
    lines.append('# Normal samples :')
    lines += normals
    lines.append('# Project Manager: ' + info.project_manager)
    lines.append('# Please deliver the following documents:')
    lines += summary
    if info.fastq:
        lines.append('# Please also deliver FASTQ files')
    email_body = '\n'.join(lines)
    header = 'Delivery request for: ' + info.project_name
    print(email_body)
    if check_email():
        if not test:
            delivery_help_email = 'delivery-help@nygenome.org'
        else:
            delivery_help_email = 'jshelton@nygenome.org'
            info.project_manager_email = 'jshelton@nygenome.org' # remove after testing
        whoiam = getpass.getuser()
        my_email_address = whoiam + '@nygenome.org'
        send_email(email_body, header,
                   to_list=[delivery_help_email,
                            info.project_manager_email,
                            my_email_address],
                   from_address=my_email_address)


def delivery_email(info, pipeline_steps, test=False):
    '''
    Compose email for file delivery
    '''
    pair_names_list = list(set(info.pair_names))
    all_pair_names = [pair_names_list[0]] # filler pair name
    all_files = [lookup(info=info, path_from_pair_dir='/' + info.project_name + '.v' + info.pipeline_version + '.final.report.html')]
    for pair_name in pair_names_list:
        deliverables_copy, cnv_deliverables, reports, bams, pair_names = get_deliverables(info, pair_name)
        assert [os.path.isfile(file) for file in deliverables_copy], 'Missing deliverables'
        assert [os.path.isfile(file) for file in cnv_deliverables], 'Missing cnv_deliverables'
        assert [os.path.isfile(file) for file in reports], 'Missing reports'
        assert [os.path.isfile(file) for file in bams], 'Missing BAMs'
        all_files += deliverables_copy
        all_files += cnv_deliverables
        all_files += reports
        all_files += bams
        all_pair_names += pair_names
    manifest_dir = info.out_dir + '/compbio/delivery/'
    if not os.path.isdir(manifest_dir):
        os.makedirs(manifest_dir, 0770)
    manifest_file = manifest_dir + 'delivery_manifest.csv'
    with open(manifest_file, 'w') as manifest:
        manifest.write(('\n').join(all_files) + '\n')
    send_delivery_email(info, all_files, all_pair_names, manifest_file, test=test)
    return pipeline_steps, len(info.pair_names)



def run_pipeline(info):
    '''
        Function to run test workflow for caller VCF merging from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    info.prior_run_segments = [pipeline_step.step_name for pipeline_step in pipeline_steps if pipeline_step.job_id != '']
    info.tools_to_prep = ['strelka2_indel', 'strelka2_snv',
                          'mutect2', 'svaba_indel',
                          'lancet', 'manta']
    info.all_vcf_compressed = {}
    info.all_vcf_compressed_indices = {}
    Post_process.prep_vcfs(info)
    if 'merge_callers' in info.run_steps and 'prep' not in info.run_steps:
        info.results.get_compressed()
    # step drafts email to send an email to delivery (only after manual review of project)
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='delivery_email',
                                         filenamer=delivery_email,
                                         prior_segments=[],
                                         pipeline_steps=pipeline_steps)
    return info
