import os
import sys
import re
import shutil

# python2.7 /gpfs/commons/home/jshelton/stable/pipelines/somatic/util/rename_paths.py /gpfs/commons/home/jshelton/stable/master/pipelines/

# python2.7 /gpfs/commons/home/jshelton/stable/pipelines/somatic/util/rename_paths.py /gpfs/commons/home/jshelton/stable/production/pipelines/
# python2.7 /gpfs/commons/home/jshelton/stable/pipelines/somatic/util/rename_paths.py /gpfs/commons/home/jshelton/pipeline-example

directories_to_update = sys.argv[1:]
parents = [parent for parent in directories_to_update]
generators = [os.walk(dir) for dir in parents]
files_to_add = []
for search_generator in generators:
    for root, subdirs, files in search_generator:
        for base in files:
            file = root + '/' + base
            file_out = file + '_replace'
            changed = False
            with open(file) as f:
                for line in f:
                    if '/data/NYGC/Resources' in line:
                        changed = True
            if changed:
                files_to_add.append(file)
                with open(file_out, 'w') as f_out:
                    with open(file) as f:
                        for line in f:
                            if '/data/NYGC/Resources' in line:
                                line = line.replace('/data/NYGC/Resources',
                                                    '/gpfs/commons/datasets/old-nygc-resources')
                            f_out.write(line)
                shutil.move(file_out, file)
                os.chmod(file, 0755)
print('git add ' + ' '.join(files_to_add))

