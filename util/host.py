from subprocess import Popen, PIPE
import numpy as np
import logging as log
import sys
if sys.version_info[0] < 3:
    from StringIO import StringIO
else:
    from io import StringIO
import pandas as pd


pd.set_option('display.max_columns', 500)

class Host():
    def __init__(self):
        self.host_lines = self.run_sinfo()
        self.host_data = self.load_results()
        if 'pi3*' in self.host_data['PARTITION'].tolist():
            self.host = 'pi3'
        elif 'pe2*' in self.host_data['PARTITION'].tolist():
            self.host = 'pe2'
        else:
            self.host = False

    def run_sinfo(self):
        '''
            Get host_info
        '''
        lines = []
        results = Popen(['sinfo'], stdout=PIPE).communicate()
        host_lines = results[0].decode()
        return host_lines

    def load_results(self):
        '''Make a dataframe from the host info.'''
        data = pd.read_csv(StringIO(self.host_lines), delim_whitespace=True)
        return data





##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    log.error('Run from kancero')


