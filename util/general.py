#!/usr/bin/env python2.7
from __future__ import print_function
##########################################################################
#	USAGE: import general
#   DESCRIPTION: Functions for common tasks (e.g. opening files with
#   exception handling built in)
##################### COPYRIGHT ################################################
# New York Genome Center
# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
#
# Version 1.1 
#
###################### /COPYRIGHT ###############################################
#   Created by Jennifer M Shelton
##########################################################################
import sys
import os
import logging as log
import errno


def size_variants(args):
    '''
        Function to determine if anaylses requested are small (SNV and/or INDEL)
        ,large (SV and/or CNV) or both.
    '''
    if 'SV' not in args['analyses'] and 'CNV' not in args['analyses']:
        variant_size = 'small'
    elif 'SNV' not in args['analyses'] and 'INDEL' not in args['analyses']:
        variant_size = 'large'
    else:
        variant_size = 'both'
    return(variant_size)


def get_flags(args,argv,store_true_flags = set()):
    '''
        Makes a dictionary to link flags to their default python variable name.
        This gets around flags that contain mixes of dashes and underscores. 
        Note: Only use the raw args for script that take commands from the 
        commandline without an interactive portion.
    '''
    import re
    convert_to_command = {}
    commandline_flags = set([ re.sub('--','',commandline_flag) for commandline_flag in argv if re.match('--.*',commandline_flag)])
    for flag in args:
        for commandline_flag in commandline_flags:
            if re.sub('-', '_', commandline_flag) == flag:
                convert_to_command[flag] = commandline_flag
    return(convert_to_command)


def reconstruct_commandline(args,argv,program,kancero=False,store_true_flags=set()):
    '''
        Uses the args dictionary to construct long version os commandline call
        for records.
    '''
    import re
    command = []
    command.append(program)
    convert_to_command = get_flags(args,argv,store_true_flags)
    command_sets = dict((flag , [ flag, '--' + convert_to_command.get(flag,flag), args[flag] ]) for flag in args )
#    command_sets = { flag : [ flag, '--' + convert_to_command.get(flag,flag), args[flag] ] for flag in args } # dictionary comprehension fails pytest??
    ###################
    # for kancero only
    ###################
    if kancero:
        parent_parser_keys  = set(['repository', 'project', 'force', 'pipeline','other_projects','colorized','driverless','recordless']) # # match with kancero store_true_flags valiable
        for flag,converted_flag,value in command_sets.values():
            if flag in parent_parser_keys:
                #########################
                # Print flags
                #########################
                if converted_flag in store_true_flags: # store_true flags
                    if value:
                        command.append(converted_flag)
                        del command_sets[flag]
                elif value or value == False : # standard flags
                    if isinstance(value, (list, tuple, set)):
                        command.append(converted_flag + ' ' + ' '.join([str(val) for val in value]))
                    else:
                        command.append(converted_flag + ' ' + str(value) )
                    del command_sets[flag]
        ######################
        # kancero subparsers
        ######################
        for flag,converted_flag,value in command_sets.values():
            if re.match('.*_menu',flag):
                sub_parser = re.sub('_menu','',flag)
                sub_command = args[flag]
                command.append(sub_parser + ' ' + sub_command )
                del command_sets[flag]
    ###################
    # general flags
    ###################
    for flag,converted_flag,value in command_sets.values():
        #########################
        # Print flags
        #########################
        if converted_flag in store_true_flags: # store_true flags
            if value:
                command.append(converted_flag)
        elif value or value == False : # standard flags
            if isinstance(value, (list, tuple, set)):
                if isinstance(value[0], (list, tuple, set)):
                    for i in xrange(len(value)):
                        if len(value[i]) > 0:
                            command.append(converted_flag + ' ' + ' '.join(value[i]) )
                else:
                    command.append(converted_flag + ' ' + ' '.join(value) )
            else:
                command.append(converted_flag + ' ' + str(value) )
    return(' \\\n'.join(command) + '\n')


def git_log(program):
    '''
        Function returns the most recent git commit and tag.
    '''
    import subprocess
    potential_git_repo = os.path.abspath(os.path.dirname(program))
    while True:
        if not os.path.isdir(potential_git_repo):
            log.error(')No parent directories of the program contain a .git directory :' + program )
            sys.exit(1)
        if os.path.isdir(potential_git_repo + '/.git'):
            break
        else:
            potential_git_repo += '/..'
    git_dir = potential_git_repo + '/.git'
    work_tree_dir = potential_git_repo + '/.git'
    commit = subprocess.check_output(['git', '--git-dir=' + git_dir,
                                      '--work-tree=' + work_tree_dir,
                                      'log', '-1' ])
    tag = subprocess.check_output(['git', '--git-dir=' + git_dir,
                                   '--work-tree=' + work_tree_dir,
                                   'describe', '--abbrev=0', '--tags' ])
    uniq_tag = subprocess.check_output(['git', '--git-dir=' + git_dir,
                                        '--work-tree=' + work_tree_dir,
                                        'describe', '--tags' ])
    branch = subprocess.check_output(['git', '--git-dir=' + git_dir,
                                      '--work-tree=' + work_tree_dir,
                                      'branch' ])
    return(commit, tag, uniq_tag, branch)


def write_log(git_log, dir):
    '''
        Write a timestamped log file to the project's directory.
    '''
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%dT%H:%M:%S")
    log_dir = dir + '/compbio/logs'
    mk_out_sub_directory(log_dir)
    with open(log_dir + '/' + time_stamp + '_command.log','w') as logs:
        logs.write(git_log)
    os.chmod(log_dir + '/' + time_stamp + '_command.log', 0660)
    return(True)

def print_no_newline(to_print):
    '''
        Print a statement without a new line in either python 2.7+ or python 3.3+
        '''
    print(to_print , end='')
def convert_to_full(path):
    '''
        Returns absolute path from a relative path.
    '''
    full_path = os.path.expanduser(path) # only works on '~'
    full_path2 = os.path.abspath(full_path) # works on path relative to the
    # current working directory
    return(full_path2)


def open_file(file_name):
    '''
        Returns opened (for reading) file object or kills program and relays 
        error from running the open function as a log message. If error is of
        unexpected type returns content of the error message but attempts
        to keep runnning.
    '''
    full_path2=convert_to_full(file_name)
    if sys.version_info > (3, 0): # For python3.3+ ...
        try:
            input = open(full_path2, 'r')
        except IOError as e:
            log.error('"%(e)s"' % locals()) # Print Input/output error
            sys.exit(1) # Kill program
        except:
            log.error('caught: %s' % sys.exc_info()[0]) # Print general error
    else: # For python2.7+ convert all newlines to standard \n to be safe
        try:
            input = open(full_path2, 'rU')
        except IOError as e:
            log.error('"%(e)s"' % locals()) # Print Input/output error
            sys.exit(1) # Kill program
        except:
            log.error('caught: %s' % sys.exc_info()[0]) # Print general error
    return(input)


def open_write_file(file_name):
    '''
        Returns opened (for writing) file object or kills program and relays
        error from running the open function as a message. If error is of
        unexpected type returns content of the error message but attempts
        to keep runnning.
    '''
    full_path2=convert_to_full(file_name)
    try:
        output = open(full_path2, 'w')
    except IOError as e:
        log.error('"%(e)s"' % locals()) # Print Input/output error
        sys.exit(1) # Kill program
    except:
        log.error('caught: %s' % sys.exc_info()[0]) # Print general error
    return(output)


def parse_filename(file_name):
    '''
        Returns path (with no trailing slash), basename and extension for filenames.
    '''
    full_path2=convert_to_full(file_name)
    (path_and_basename,ext)=os.path.splitext(full_path2) # ext begins with
    # the last '.'
    path=os.path.dirname(path_and_basename) # has no trailing slash
    basename=os.path.basename(path_and_basename)
    return(path,basename,ext)


def path_check(path):
    '''
        Throw fatal error if path doesn't exist, otherwise return the boolean value True.
    '''
    full_path = convert_to_full(path)
    if not (os.path.exists(full_path)):
        log.error('Error %(full_path)s does not exist, exiting.' % locals())
        sys.exit(0)
    else:
        return(True)


def mk_out_sub_directory(path,warn=False):
    '''
        Create directory (run after testing the existence of the 
        parent directory). Block only warns if output directory 
        already exists. Returns the boolean value True or False.
    '''
    path = convert_to_full(path)
    try:
        os.makedirs(path, 0770)
        return(True)
    except OSError as e:
        if warn:
            log.warning('%(e)s' % locals())
        if e.errno == errno.EEXIST:
            return(True)
        else:
            return(False)
    except:
        log.error('caught: %s' % sys.exc_info()[0]) # Print general error
        pass
        return(False)

###########################################
# Unit tests : git_log
###########################################
## PASS:
#commit,tag,uniq_tag = git_log('/gpfs/commons/home/jshelton/pipelines/somatic/kancero')
#sys.stdout.write('\n'.join([commit,tag,uniq_tag]))
## FAIL:
#commit,tag,uniq_tag = git_log('/gpfs/commons/home/jshelton/blat')
#sys.stdout.write('\n'.join([commit,tag,uniq_tag]))
