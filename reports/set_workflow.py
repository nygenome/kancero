import pandas as pd
import numpy as np

class Workflow(object):

    
    def __init__(self, name,
                 run_steps):
        '''
            Store workflow based on jobnames.
        '''
        self.name = name
        self.run_steps = run_steps


class Workflows(object):


    def __init__(self, results):
        '''
            Find likely workflow based on jobnames.
        '''
        self.results = results
        self.workflows = [Workflow(name='Contamination',
                                   run_steps=['calculate_contamination'])]
        self.workflows += [Workflow(name='SlideDeck',
                                   run_steps=['slide_deck'])]
        self.workflows += [Workflow(name='Conpair_beta',
                                   run_steps=['pileup', 'conpair', 'summary'])]
        self.workflows += [Workflow(name='Pre_process',
                                    run_steps=['prep_flowcell', 'merge'])]
        self.workflows += [Workflow(name='DNA_qc',
                                    run_steps=['dna_qc',
                                               'calculate_contamination',
                                               'reformat_qc'])]
        self.workflows += [Workflow(name='QC_report',
                                    run_steps=['reformat_qc', 'create_reports'])]
        self.workflows += [Workflow(name='PipelineSNV_beta',
                                    run_steps=['strelka2', 'lancet',  'lancet_post',
                                               'manta', 'facets', 'excavator2',
                                               'lancet_wgs',  'lancet_post_wgs',
                                               'svaba', 'mutect2', 'mutect2_post',
                                               'mantis', 'lumpy', 'svtyper', 'lumpy_post',
                                               'svtyper_filter', 'bicseq2', 'optitype', 'kourami'])]
        self.workflows += [Workflow(name='Post_process',
                                    run_steps=['prep', 'merge_callers', 'merge_chroms',
                                               'annotate', 'deliver'])]
        self.workflows += [Workflow(name='Report',
                                    run_steps=['reformat_qc', 'create_reports'])]
        self.most_common = self.check_results()


    def check_job(self, jobname):
        '''
            Find if a jobname appears in a workflow list of names.
        '''
        matches = [workflow.name for workflow in self.workflows for run_step in workflow.run_steps if run_step in jobname]
        return set(matches)


    def check_results(self):
        '''
            First takes given workflow (if provided).
            Check jobnames and find any workflow that matches the unique jobnames.
            Chooses the workflow with the most matches to a given workflow.
        '''
        workflows = set(self.results.workflow.unique())
        missing = pd.isna(self.results.workflow)
        if all(missing):
            matched_workflows = [self.check_job(jobname) for jobname in set(self.results.jobname)]
            match_series = pd.Series([match for matches in matched_workflows for match in matches])
            most_common = match_series.value_counts(sort=True).index[0]
        else:
            most_common = self.results.workflow.value_counts(sort=True).index[0]
        return most_common

