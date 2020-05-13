from subprocess import Popen, PIPE
import numpy as np
import logging as log
import sys
if sys.version_info[0] < 3:
    from StringIO import StringIO
else:
    from io import StringIO
import pandas as pd
import datetime
import re
import os
import csv
from datetime import datetime, timedelta

pd.set_option('display.max_columns', 500)


class Sacct_data():
    '''
        Retrieve saact raw data from system call.
        Create table of NYGC metrics for plots.
        Also recieves mem efficiency info from slurm.
    '''
    def __init__(self, job_ids_file):
        self.id_data = self.get_job_ids(job_ids_file)
        self.format = 'JobID,JobName,AllocCPUS,State,ExitCode,ReqMem,MaxRSS,MaxVMSize,Reason,Start,End,Elapsed,CPUTime,NCPUS,Submit,TotalCPU'
        self.id_data['metrics'] = self.id_data.apply(lambda row: self.compose_table(row.job_id, row.name), axis=1)
        self.id_data = self.id_data[[not data.empty for data in self.id_data.metrics]]
    
    def compose_table(self, job_id, i):
        '''
            Get job ids for each row and add nygc formatted metrics.
        '''
        raw_metrics = self.query_sacct(job_id,
                                       self.id_data.components.values[i],
                                       self.id_data.workflow.values[i])
        if raw_metrics:
            raw_data = self.load_results(raw_metrics)
            return raw_data
        return pd.DataFrame({})

    def get_job_ids(self, job_ids_file):
        '''
            Grab from file with one id per line. If
            two lines exist the second is the number of components.
            This can be used to calculate core hours for a sample.
            '''
        if not os.path.isfile(job_ids_file): # no file
            sys.exit(0)
        data = pd.read_csv(job_ids_file, header=None)
        if data.dropna().empty: # no data
            sys.exit(0)
        elif data.columns.size == 3:
            columns = ['job_id', 'components', 'workflow']
            data.columns = columns
        elif data.columns.size == 2:
            columns = ['job_id', 'components']
            data.columns = columns
            data['workflow'] = False
        elif data.columns.size == 1:
            columns = ['job_id']
            data.columns = columns
            data['components'] = 1
            data['workflow'] = False
        else:
            log.error('should have between 1 and 3 columns')
            print(data)
            sys.exit(1)
        data['job_id'] = data['job_id'].astype(str)
        return data

    def load_results(self, output):
        '''Make a dataframe from the run log.'''
        data = pd.read_csv(StringIO(output), sep=',')
        return data

    def query_sacct(self, job_id, components,
                        workflow=np.nan):
        '''
            Check results of a run job
        '''
        lines = []
        if any([chr.isalpha() for chr in job_id]):
            # set false JOB ids to strings of random letters
            log.warning('JOBID appears to be from a draft run that was not submitted ' + job_id)
            return False
        results = Popen(['sacct' , '-j', job_id , '--units=G', '--format=' + self.format, '--delimiter=,', '-p'], stdout=PIPE).communicate()
        metrics = results[0].decode()
        if 4 > len(metrics.split('\n')):
            log.warning('No record of job ' + job_id + '. Job may not have started or was killed due to a failed dependency.')
            return False
        return metrics


class Convert():
    '''
        Convert tables of sacct data into a new table with one row per job_id (for batch jobs)
        or one row per job_id/task_id combination for array jobs.
        '''
    def __init__(self, id_data):
        self.id_data = id_data
        self.id_data['metrics_parser'] = self.id_data.apply(lambda row: Job_metrics(row.metrics,
                                                                               row.job_id,
                                                                               row.workflow,
                                                                               row.components), axis=1)
        self.id_data['nygc_data_entry'] = self.id_data.apply(lambda row: row.metrics_parser.nygc_data, axis=1)
        self.nygc_data = pd.concat(self.id_data.nygc_data_entry.tolist())


class Job_metrics():
    '''
        Convert sacct values to nygc metrics for plots.
    '''
    def __init__(self, data, job_id,
                 workflow, components):
        self.data = data
        self.job_id = job_id
        self.get_job_type()
        self.workflow = workflow
        self.components = components
        job_tasks = []
        for data in self.read_blocks():
            self.read_job_block(data)
            job_tasks.append(self.make_dataframe())
        self.nygc_data = pd.concat(job_tasks)
        

    def read_blocks(self):
        '''
            Get either all results for a batch job or results one task ID at a time for array jobs
        '''
        if self.job_type == 'batch':
            self.taskid = np.nan
            yield self.data
        elif self.job_type == 'array':
            for task_id in range(int(len(self.data.index)/3)):
                job_ids = [self.job_id + '_' + str(task_id + 1),
                           self.job_id + '_' + str(task_id + 1) + '.batch',
                           self.job_id + '_' + str(task_id + 1) + '.extern']
                self.taskid = task_id + 1
                yield self.data[self.data.JobID.isin(job_ids)]

    def get_job_type(self):
        if self.data.JobID.values[0] == self.job_id + '_1':
            self.job_type = 'array'
        else:
            self.job_type = 'batch'
    
    def get_mem(self, mem_raw, units=False):
        '''
            Get mem or units.
        '''
        result = re.findall('(\d+[.]*\d+)(\w*)', str(mem_raw).replace('nan', ''))
        if len(result) > 0:
            if units:
                if len(result[0]) > 1:
                    if result[0][1] != '':
                        return result[0][1]
                    else:
                        return 'B'
                else:
                    return 'B'
            else:
                return float(result[0][0])
        elif units:
            return 'B'
        else:
            return 0
    
    def get_mem_g(self, mem_raw):
        '''
            Get mem and units and convert to G.
        '''
        mem = self.get_mem(mem_raw)
        mem_units = self.get_mem(mem_raw, units=True)
        mem_in_g = self.convert_to_GB(mem, mem_units)
        return mem_in_g

    def convert_to_GB(self, mem, mem_units):
        '''
            Convert all units to same scale.
        '''
        if str(mem) == 'nan':
            return 0
        # convert mem per node (e.g. Mn) to units for mem
        mem_units = str(mem_units).replace('nan', 'B')
        mem_units = re.sub('n$', '', mem_units)
        if str(mem_units) == 'B':
            mem = mem / 1024.0 / 1024.0 / 1024.0
            return mem
        elif mem_units == 'K':
            mem = mem / 1024.0 / 1024.0
            return mem
        elif mem_units == 'M':
            mem = mem / 1024.0
            return mem
        elif mem_units == 'G':
            return mem
        else:
            log.error('Unknown units for mem : ' + str(mem) + '|' + str(mem_units) + '|')
            sys.exit(0)

    def get_cpu_eff(self, walltime, ncpus, cputotal):
        ''' Calc CPU efficiency as the CPUTotal used out of the number
            of cores reserved times the runtime (or CPUTime)
            Value is the percent of the core-walltime used.
            Value matches CPU Efficiency from seff.
        '''
        core_walltime = walltime.total_seconds() * float(ncpus)
        if not core_walltime == 0:
            cpu_eff = cputotal.total_seconds() / core_walltime * 100
            return cpu_eff
        else:
            return 0

    def get_mem_eff(self, mem, reqmem):
        ''' Calc memory efficiency as the memory used out of the memory reserved.
            Value matches Memory Efficiency results from seff.
        '''
        if not reqmem == 0:
            mem_eff = mem / reqmem * 100
            return mem_eff
        else:
            return 0

    def get_delta(self, time):
        '''
            Add hours (hh:) to timestamp with only mm:ss.f'''
        if '-' in time and time.count(':') == 2:
            t = datetime.strptime(time, '%d-%H:%M:%S')
            delta = timedelta(days=t.day, hours=t.hour, minutes=t.minute, seconds=t.second)
        elif '.' in time and time.count(':') == 1:
            t = datetime.strptime(time, '%M:%S.%f')
            delta = timedelta(minutes=t.minute, seconds=t.second, microseconds=t.microsecond)
        elif time.count(':') == 2:
            t = datetime.strptime(time, '%H:%M:%S')
            delta = timedelta(hours=t.hour, minutes=t.minute, seconds=t.second)
        return delta

    def read_job_block(self, data):
        '''
            Get values from the two rows for a batch job and the three
            rows for an array job.
        '''
        # When a signal was responsible for a job or step's termination,
        # the signal number will be displayed after the exit code, delineated by a colon(:)
        self.failed = max([int(code.split(':')[1]) for code in data.ExitCode.values])
        self.exit_status = max([int(code.split(':')[0]) for code in data.ExitCode.values])
        if self.exit_status == 0:
            if 'CANCELLED' in data.State.values:
                self.exit_status = 1
        self.jobname = data.JobName.values[0]
        self.ncpus = data.NCPUS.values[0]
        self.maxrss = sum([self.get_mem_g(mem) for mem in data.MaxRSS.values])
        self.maxvmem = sum([self.get_mem_g(mem) for mem in data.MaxVMSize.values])
        self.requested_mem = self.get_mem_g(data.ReqMem.values[0])
        self.mem_eff = self.get_mem_eff(mem=self.maxrss,
                                        reqmem=self.requested_mem)
        self.maxrss_units = 'G'
        self.maxvmem_units = 'G'
        self.cpu_time = self.get_delta(data.CPUTime.values[0]) # Elapsed time * CPU count
        self.cpu_total = self.get_delta(data.TotalCPU.values[0]) # TotalCPU = sum of the SystemCPU and UserCPU time
        self.ru_wallclock = self.get_delta(data.Elapsed.values[0])
        self.sub_time = data.Submit.values[0]
        self.start_time = data.Start.values[0]
        self.end_time = data.End.values[0]
        self.requested_cores = data.AllocCPUS.values[0] # change to cpus
        self.requested_mem_units = 'G'
        self.failed_message = ';'.join([reason for reason in data.Reason.values
                                        if not str(reason) in ['nan', 'None']])


    def make_dataframe(self):
        draft = {'jobname' : [self.jobname],
                    'job_id' : [self.job_id],
                    'taskid' : [self.taskid],
                    'ncpus' : [self.ncpus],
                    'mem_eff' : [self.mem_eff],
                    'maxvmem' : [self.maxvmem],
                    'maxrss' : [self.maxrss],
                    'top_mem' : [self.maxrss],
                    'top_mem_units' : [self.maxrss_units],
                    'mem_type' : ['maxrss'],
                    'maxrss_units' : [self.maxrss_units],
                    'maxvmem_units' : [self.maxvmem_units],
                    'ru_wallclock' : [self.ru_wallclock],
                    'exit_status' : [self.exit_status],
                    'queue_time' : [self.sub_time],
                    'start_time' : [self.start_time],
                    'end_time' : [self.end_time],
                    'requested_cores' : [self.requested_cores],
                    'requested_mem' : [self.requested_mem],
                    'requested_mem_units' : [self.requested_mem_units],
                    'failed_code' : [self.failed],
                    'failed_message' : [self.failed_message],
                    'cpu_time' : [self.cpu_time],
                    'cpu_total' : [self.cpu_total],
                    'workflow' :[self.workflow],
                    'components' : [self.components]}
        data = pd.DataFrame(draft)
        data['cpu_eff'] = data.apply(lambda row: self.get_cpu_eff(walltime=row.ru_wallclock,
                                                                  ncpus=row.ncpus,
                                                                  cputotal=row.cpu_total), axis=1)
        data = data[['jobname'] + [ col for col in data.columns if col != 'jobname' ]]
        return data[(data.end_time != 'Unknown')]



def main():
    '''
        Similar to uge_resource.py but for slurm jobs.
        #job_id='4387225tr34' # fails not submitted
        #    job_id='113794' # batch failed
        #    job_id='113795' # batch passed
        #    job_id='411034' # array failed
        #    job_id='421205' # array passed
        #job_id='11379413794'  # fails running
    '''
    job_ids_file = sys.argv[1]
    job_ids_file_name = os.path.basename(job_ids_file).replace('.txt', '')
    job_ids_dir = os.path.dirname(job_ids_file)
    job_ids_file_prefix = os.path.join(job_ids_dir, job_ids_file_name)
    id_data = Sacct_data(job_ids_file)
    
    if not id_data.id_data.empty:
        results = Convert(id_data.id_data).nygc_data
    else:
        results = pd.DataFrame({'jobname' : [],
                               'job_id' : [],
                               'taskid' : [],
                               'maxvmem' : [],
                               'maxrss' : [],
                               'top_mem' : [],
                               'top_mem_units' : [],
                               'mem_type' : [],
                               'maxrss_units' : [],
                               'maxvmem_units' : [],
                               'ru_wallclock' : [],
                               'exit_status' : [],
                               'queue_time' : [],
                               'start_time' : [],
                               'end_time' : [],
                               'requested_cores' : [],
                               'requested_mem' : [],
                               'requested_mem_units' : [],
                               'failed_code' : [],
                               'failed_message' : [],
                               'cpu_time' : [],
                               'workflow' :[],
                               'components' : []})
    out_job_file = job_ids_file_prefix + '_results.csv'
    results.to_csv(out_job_file, index=False, quoting=csv.QUOTE_NONE, escapechar='\\')



##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()


