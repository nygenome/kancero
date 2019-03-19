import sys
import os
import glob
sample=sys.argv[1]
project=sys.argv[2]


dup_logs = glob.glob(project + '/compbio/logs/merge_' + sample + '.o*.1')
dup_recent_file = max(dup_logs, key=os.path.getctime)
assert not os.path.isfile(project + '/Sample_' + sample + '/compbio/qc/'+ sample + '.novosort_dedup.log'), 'Error novosort log exists in compbio qc'
assert not os.path.isfile(project + '/Sample_' + sample + '/qc/'+ sample + '.novosort_dedup.log'), 'Error novosort log exists in East River qc'
assert os.path.isfile(dup_recent_file), 'Failed to find a novosort log'

dup_lines = []
append_lines = False
with open(dup_recent_file) as dup_recent:
    for line in dup_recent:
        if line.startswith('# novosort'):
            dup_lines.append(line)
            append_lines = True
        elif append_lines:
            dup_lines.append(line)
        if 'CPU Time' in line:
            append_lines = False
for line in dup_lines:
    sys.stdout.write(line)
