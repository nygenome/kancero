#!/usr/bin/env python2.7
#	USAGE: import Class
#   DESCRIPTION: Classes for ckancero analysis. For more details see help(Class).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.2
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import logging as log
from util import general
import re
import getpass
import pipe
##########################################################################
##############                  Kancero Classes               ############
##########################################################################
comment_pattern = re.compile('^#.*\n')
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
###############################
# Standard options
###############################


def get_options(suffix, parent_dir=parent_dir):
    '''
        Get options from a JSON file.
    '''
    options = pipe.read_template(parent_dir, suffix)
    return(options)

all_project_managers = get_options('config/project_managers.json')


class Kancero(object):
    '''
        Creates a persistant record of project analysis metadata.
    '''
    
    
    def __init__(self, project):
        '''
            Creates a persistant record of project analysis metadata.
        '''
        self.TN_file = '' # tumor/normal pairs full file path
        self.project =  project
        self.project_name = self.get_project_name() #project name without Project_
        self.library = '' # data type processed
        self.analyses = [] # All ways project is/will be processed
        self.project_manager = ''# project manager username to get attributes
            #from JSON dictionary?
        self.user = getpass.getuser()
        self.last_modified = ''
        self.about_file = self.get_about_file()
        self.genome = ''
        self.read_length = ''
        self.acceptable_combinations = [['INDEL','SNV'],['CNV','SV'],['SNV'],
                                        ['INDEL'],['SV'],['CNV']]
        # set possible pipelines
        self.pipelines = {'SNV': None, 'INDEL': None,'SV': None,'CNV': None}
        self.scripts = {'SNV': None, 'INDEL': None,'SV': None,'CNV': None}
        self.pipeline_name = ''
        self.sv_cnv_pipeline_name = ''
        self.script_name = ''
        self.sv_cnv_script_name = ''
        self.padding = ''
        self.interval_list = ''
        self.interval_list_file = ''
        self.fastq = ''
        self.rejected = ''
        self.excavator_fastacalls = ''
        self.samples = ''
        self.pdx = False # Remove mouse reads from FASTQ. Use for patient derived xenographs (PDX) projects.
    
    
    def get_about_file(self, out_dir=False):
        '''
            Construct the file name to write persistant record to.
        '''
        self.get_project_name()
        if out_dir:
            self.about_file = out_dir + '/compbio/metadata/' + self.project_name + '_about'
        else:
            self.about_file = self.project + '/compbio/metadata/' + self.project_name + '_about'
        return self.about_file
    
    
    def update_project_managers(self,project_manager):
        '''
            Sanity checks and updates project manager for one project.
        '''
        if pipeline not in all_project_managers:
            log.error('project manager does not match available options: '
                      '{0}'.format(project_manager))
            sys.exit(1)
        else:
            self.project_manager = project_manager
            return project_manager


    def possible_pipelines(self,analyses):
        '''
            List available pipelines for a given library and a combination of 
            analysis types.
        '''
        if sorted(analyses) not in self.acceptable_combinations:
            log.error('analyses, {0} must be either:\n'
                      '{1}'.format(','.join(sorted(analyses)),
                                   '\n'.join([','.join(combos)
                                              for combos in
                                              self.acceptable_combinations])))
            sys.exit(1)
        pipeline_options = set()
        for analysis in analyses:
            pipeline_options.update([pipeline for pipeline in
                                     all_pipelines[analysis].keys() for type in all_pipelines[analysis][pipeline]['type'].split(',') if
                                     type == self.library ])
        return pipeline_options
    
    
    def update_pipelines(self,pipeline,analyses):
        '''
            Sanity checks and updates pipelines for one library.
        '''
        pipelines_valid = '\n'.join(list(self.possible_pipelines(analyses)))
        if pipeline not in self.possible_pipelines(analyses):
            log.error('Error pipeline, {0}, does not match availble options:\n'
                      '{1}\n'.format(pipeline, pipelines_valid))
            sys.exit(1)
        else:
            for analysis in analyses:
                self.pipelines[analysis] = pipeline
                if analysis == 'SNV' or analysis == 'INDEL':
                    self.pipeline_name = pipeline
                if analysis == 'SV' or analysis == 'CNV':
                    self.sv_cnv_pipeline_name = pipeline
            return True


    def possible_scripts(self,analyses,pipeline):
        '''
            List available scripts for a given library and a combination of
            analysis types.
        '''
        if sorted(analyses) not in self.acceptable_combinations:
            log.error('Error analyses, {0} must be either:\n'
                      '{1}'.format(','.join(sorted(analyses)),
                                   '\n'.join([ ','.join(combos)
                                              for combos in
                                              self.acceptable_combinations])))
            sys.exit(1)
        script_options = set()
        for analysis in analyses:
            for script in all_scripts[analysis].keys():
                for matching_pipeline in all_scripts[analysis][script]['pipelines'][self.library].split(','):
                    if matching_pipeline == pipeline:
                        script_options.update([script])
        return script_options
    
    
    def update_scripts(self,script,analyses):
        '''
            Sanity checks and updates scripts for one library.
        '''
        if script not in self.possible_scripts(analyses):
            scripts_valid = '\n'.join(list(self.possible_scripts(analyses)))
            sys.stderr.write('Error script,{0} , does not match availble '
                             'options:\n{1}'.format(script, scripts_valid))
            sys.exit(1)
        else:
            for analysis in analyses:
                self.scripts[self.library][analysis] = script
                if analysis == 'SNV' or analysis == 'INDEL':
                    self.script_name = script
                if analysis == 'SV' or analysis == 'CNV':
                    self.sv_cnv_script_name = script
            return True


    def update_library(self, library):
        '''
            Adds acceptable types to library.
        '''
        if library in ['WGS', 'Exome','RNA','Targeted', 'Methylome']:
            self.library = library
        elif library == None and self.library != '':
            if self.library in ['WGS', 'Exome','RNA','Targeted', 'Methylome']:
                pass
        else:
            print(self.library)
            print(self.about_file)
            log.error('Error --library must be WGS, Exome, RNA (RNA for conpair only) : ' + str(library))
            sys.exit(1)


    def update_analyses(self,analyses):
        '''
            Adds acceptable types to analysis.
        '''
        for analysis in analyses:
            if analysis in ['SNV', 'INDEL', 'SV', 'CNV', 'CONPAIR']:
                self.analyses.append(analysis)
                self.analyses = list(set(self.analyses))
            else:
                log.error('Error analysis type must be SNV, INDEL, SV, CNV, '
                          'CONPAIR.')
                sys.exit(1)


    def get_pairs(self):
        '''
            Gets or updates tumor/normal pair lists. Skips blanks lines
            and comments preceeded by #.
        '''
        with open(self.TN_file) as tn:
            self.pairs = [] # Tumor/Normal samples without the Sample_
            for line in tn:
                if line.rstrip() != '':
                    if not comment_pattern.match(line):
                        pair = re.split('\t', line.rstrip())
                        (tumor,normal) = pair[0],pair[1]
                        self.pairs.append([tumor, normal])
        return self.pairs


    def get_samples(self):
        '''
            Gets or updates tumor/normal samples list. Skips blanks lines
            and comments preceeded by #.
        '''
        with open(self.TN_file) as tn:
            self.samples = [] # Tumor/Normal samples without the Sample_
            for line in tn:
                if line.rstrip() != '':
                    if not comment_pattern.match(line):
                        pair = re.split('\t', line.rstrip())
                        (tumor,normal) = pair[0],pair[1]
                        self.samples.append(tumor)
                        self.samples.append(normal)
        return self.samples


    def get_project_name(self):
        '''
            Get standard project name. (Can be directly overwritten if custom
            value needed.)
        '''
        self.project_name = re.sub(r'/','',str(self.project))
        self.project_name = re.sub(r'.*Project_','',str(self.project_name))
        return(self.project_name)
    
    
    def get_sample_dir(self,sample):
        '''
            Get standard sample dir. (Can be directly overwritten if custom
            value needed.)
            '''
        self.sample_dir =  self.project + '/Sample_' + sample

class Kancero2(Kancero):
    '''
        Creates a persitant record of project analysis metadata 
        for v6+ pipelines.
    '''


    def __init__(self, project):
        Kancero.__init__(self, project)
        self.pipelines = get_options('config/pipelines.json')
        self.out_dir = ''

    def get_about_file(self, out_dir=False):
        '''
            Construct the file name to write persistant record to.
        '''
        self.get_project_name()
        if out_dir:
            self.about_file = out_dir + '/compbio/metadata/' + self.project_name + '_about_beta'
        else:
            self.about_file = self.project + '/compbio/metadata/' + self.project_name + '_about_beta'
        return self.about_file


    def possible_pipelines(self):
        '''
            List available pipelines for a given library and a combination of 
            analysis types.
        '''
        pipeline_options = set()
        self.exclude_pipelines = []
        self.pipelines = {pipeline : self.pipelines[pipeline] for pipeline in self.pipelines.keys() if not pipeline in self.exclude_pipelines}
        pipeline_options.update([pipeline for pipeline in
                                 self.pipelines.keys() for type in self.pipelines[pipeline]['type'] if
                                 type == self.library])
        if len(pipeline_options) > 1:
            log.error('More than one possible pipeline. Kancero got more complex and will have to allow choices for pipelines again: ' + ' '.join(pipeline_options))
            sys.exit(1)
        return list(pipeline_options)[0]


    def update_pipelines(self, pipeline):
        '''
            Sanity checks and updates pipelines for one library.
        '''
        pipelines_valid = '\n'.join(list(self.possible_pipelines()))
        if pipeline not in self.possible_pipelines():
            log.error('Error pipeline, {0}, does not match availble options:\n'
                      '{1}\n'.format(pipeline, pipelines_valid))
            sys.exit(1)
        else:
            self.pipeline_name = pipeline
            return True
