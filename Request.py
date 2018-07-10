#!/usr/bin/env python2.7
# DESCRIPTION: Request cancer analysis in EastRiver.
#usage: Request.py [-h] --project PROJECT [--repository REPOSITORY]
#    [--run_sv_cnv] [--run_snv_indel]
#    [--interval_list INTERVAL_LIST]
#    [--interval_padding INTERVAL_PADDING]
#    [--read_length READ_LENGTH] [--TN_file TN_FILE]
#    [--data_type {WGS,Exome,Panel,Guess}]

#####################################
# Version 0.4 (2016-06-18)
# Kanika Arora (karora@nygenome.org)
# New York Genome Center
#####################################

import argparse
import os
import sys
import smtplib
import getpass
from datetime import datetime

production_email_address = "production-help@nygenome.org"
#production_email_address = "karora@nygenome.org"
#production_email_address = "jshelton@nygenome.org"
request_baseline = 'PipelineRequest/'

class ArgumentParser(argparse.ArgumentParser):
    '''
        Add standardized prefix to errors.
    '''
    def error(self, message):
        self.print_help(sys.stderr)
        self.exit(2, '\n%s: ERROR: %s\n\n' % (self.prog, message))

def get_TN_file(args, project_dir):
    '''
        Get T/N file path from a user-specified or default file.
    '''
    if 'TN_file' not in args or args.TN_file is None:
        TN_file = os.path.join(project_dir, 'compbio/metadata', 'tumor_normal_pairs.txt')
    else:
        TN_file = args.TN_file
    if not os.path.isfile(TN_file):
        print 'ERROR: Tumor-normal pairing file {0} cannot be found.'.format(TN_file)
        sys.exit(1)
    return(TN_file)

def save_email_in_request_document_dir(project_dir, project_name, email, snv=True, sv=False):
    '''
        Create a hardcopy of sent email.
    '''
    if snv is True and sv is False:
        prefix = "snv_indel_"
    elif sv is True and snv is False:
        prefix = "sv_cnv_"
    elif sv is True and snv is True:
        prefix = "snv_indel_sv_cnv_"

    REQUEST_EMAILS_DIR = os.path.join(project_dir, request_baseline)
    if not os.path.isdir(REQUEST_EMAILS_DIR):
        os.system("mkdir -p " + REQUEST_EMAILS_DIR)
        os.system("chmod -f 770 " + REQUEST_EMAILS_DIR)
        

    date_time = datetime.now()
    date_time_str = date_time.strftime('%Y_%m_%d_%H_%M')
    request_email_filename = REQUEST_EMAILS_DIR + '/' + prefix + project_name + "_pipeline-request_" + date_time_str + ".txt"
    pipeline_email_txt = open(request_email_filename, 'w')
    pipeline_email_txt.write(email)
    pipeline_email_txt.close()
    print("The email content has been saved in: " + request_email_filename)

def display_and_accept_email(EMAIL_TO_BE_SENT):
    '''
        Verify email draft.
    '''

    print("\n\n----------------------------------------------------------")
    print("---------------------EMAIL PREVIEW------------------------")
    print("----------------------------------------------------------")
    print(EMAIL_TO_BE_SENT)
    print("\n\n\nAbove there is a preview of the delivery email you are about to send. Are you ok with it?")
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

def send_request_email(project_name, subject, body, cc=[]):

    global production_email_address

    whoiam = getpass.getuser()
    my_email_address = whoiam + "@nygenome.org"
    cc.append(my_email_address)

    SERVER = "localhost"
    FROM = my_email_address
    TO = [production_email_address] + cc
    SUBJECT = subject
    TEXT = body

    message = """From: %s\nTo: %s\nSubject: %s\n%s
    """ % (FROM, ", ".join(TO), SUBJECT, TEXT)

    server = smtplib.SMTP(SERVER)
    server.sendmail(FROM, TO, message)
    server.quit()
    print("Done!\n A pipeline request for " + project_name + " has been sent to " + production_email_address)

def create_email_subject_body(project_dir, TN_file, run_snv_indel=True, run_sv_cnv=True, interval_list="", interval_padding=50, read_length=151,data_type="WGS"):
    project_dir = os.path.normpath(project_dir)
    PROJECT_NAME = os.path.basename(project_dir)
    if PROJECT_NAME.startswith('Project_'):
        PROJECT_NAME = PROJECT_NAME[8:]
    if data_type == "WGS":
        sv_cnv = "SV/CNV"
        snv_indel = "SNV/indel (v5B)"
    else:
        sv_cnv = "CNV (Excavator/Titan)"
        snv_indel = "SNV/indel Exome (v5B)"
    if run_sv_cnv is True and run_snv_indel is True:
        subject="Somatic {1} and {2} on {0}".format(PROJECT_NAME, snv_indel, sv_cnv)
        body="Please kick off somatic {1} pipeline and {2} pipeline on {0}".format(project_dir, snv_indel, sv_cnv)
    elif run_sv_cnv is True:
        subject="Somatic {1} on {0}".format(PROJECT_NAME, sv_cnv)
        body="Please kick off somatic {1} pipeline on {0}".format(project_dir, sv_cnv)
    elif run_snv_indel is True:
        subject="Somatic {1} on {0}".format(PROJECT_NAME, snv_indel)
        body="Please kick off somatic {1} pipeline on {0}".format(project_dir, snv_indel)
    else:
        print "No pipeline selected. Exiting"
        sys.exit(1)
    body+="\nTumor-normal pairing information is in {0}".format(TN_file)
    if data_type == "Exome":
        if interval_list == "":
            print "ERROR: Interval list not provided. Exiting"
            sys.exit(1)
        body+="\nInterval list is: "+interval_list
        if run_snv_indel is True:
            body+="\nInterval padding: {0}".format(interval_padding)
    if run_sv_cnv is True:
        body+="\nRead length: {0}".format(read_length)
        body+="\nInitial ploidy: 2"
    return(subject, body)


def compose_and_send(project, TN_file,
                     run_snv_indel,
                     run_sv_cnv,
                     interval_list,
                     interval_padding,
                     read_length,
                     library):
    '''
        compose and send request for run.
    '''
    ##################
    ## Write email  ##
    ##################
    (SUBJECT,EMAIL) = create_email_subject_body(project, TN_file,
                                                run_snv_indel=run_snv_indel,
                                                run_sv_cnv=run_sv_cnv,
                                                interval_list=interval_list,
                                                interval_padding=interval_padding,
                                                read_length=read_length,
                                                data_type=library)
    if_email_accepted = display_and_accept_email(EMAIL)
    ##################
    # Confirm email  #
    ##################
    if not if_email_accepted:
        print("\nThe email has NOT been sent")
        sys.exit(1)
    ##################
    ##  Send email  ##
    ##################
    project_dir = os.path.normpath(project)
    PROJECT_NAME = os.path.basename(project)
    send_request_email(PROJECT_NAME, SUBJECT, EMAIL, cc=[])
    save_email_in_request_document_dir(project, PROJECT_NAME, EMAIL,
                                       snv=run_snv_indel, sv=run_sv_cnv)

                                    
def main():
    '''
        Run requests from the command line.
    '''
    ##################################
    #           Get arguments        #
    ##################################
    parser = ArgumentParser(prog='Request.py',description='Request cancer analysis in EastRiver.',epilog='')
    parser.add_argument('--project', help='Project directory.', required=True)
    parser.add_argument('--repository', help='Code repository ', action='store',default=os.path.abspath(os.path.join(os.path.dirname(__file__))))
    parser.add_argument('--run_sv_cnv', help='Request SV/CNV pipeline.', action='store_true', default=False)
    parser.add_argument('--run_snv_indel', help='Request SNV/Indel pipeline.', action='store_true',default=False)
    parser.add_argument('--interval_list', help="Interval list for Exome projects.", default="")
    parser.add_argument('--interval_padding', help="Interval padding.", default=50, type=int)
    parser.add_argument('--read_length', help="Read length. Default 151 for WGS and 125 for Exome.", type=int)
    parser.add_argument('--TN_file', help="Custom Tumor Normal pairs file path (if not <Project_dir>/compbio/metadata/tumor_normal_pairs.txt).",type=str)
    parser.add_argument('--data_type', help="Specify whether the data is WGS, Exome or Panel. If not provided, the script guesses from the project name.", default='Guess', choices=['WGS','Exome','Panel','Guess'])
    args = parser.parse_args()
    ##################
    ## Project type ##
    ##################
    if 'data_type' in args and args.data_type is not "Guess":
        data_type=args.data_type
    elif "WGS" in args.project:
        data_type = 'WGS'
    elif "Exome" in args.project or "WXS" in args.project:
        data_type = 'Exome'
    elif 'Panel' in args.project or 'Targeted' in args.project:
        data_type = 'Panel'
    else:
        print "ERROR: Cannot guess project type. Please specify."
        sys.exit(-1)
    ##################
    ## Read length ###
    ##################
    if 'read_length' in args and args.read_length is not None and args.read_length>0:
        read_length=args.read_length
    elif data_type == "WGS":
        read_length=151
    else:
        read_length=125
        if args.interval_list == "":
            print "ERROR: Interval list not provided or doesn't exist. Cannot run."
            sys.exit(-1)
    ##################
    # T/N pairs file #
    ##################
    TN_file = get_TN_file(args, args.project)
    ##################
    ## Write email  ##
    ##################
    (SUBJECT,EMAIL) = create_email_subject_body(args.project, TN_file, run_snv_indel=args.run_snv_indel, run_sv_cnv=args.run_sv_cnv, interval_list = args.interval_list, interval_padding=args.interval_padding, read_length=read_length, data_type=data_type)
    if_email_accepted = display_and_accept_email(EMAIL)
    ##################
    # Confirm email  #
    ##################
    if not if_email_accepted:
        print("\nThe email has NOT been sent")
        sys.exit(1)
    ##################
    ##  Send email  ##
    ##################
    project_dir=args.project
    project_dir = os.path.normpath(project_dir)
    PROJECT_NAME = os.path.basename(project_dir)
    send_request_email(PROJECT_NAME, SUBJECT, EMAIL, cc=[])
    save_email_in_request_document_dir(project_dir, PROJECT_NAME, EMAIL, snv=args.run_snv_indel, sv=args.run_sv_cnv)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

