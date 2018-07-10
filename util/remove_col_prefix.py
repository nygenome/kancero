# USAGE : python2.7 remove_col_prefix.py file
# DESCRIPTION : remove chr from first column in a space separated file.
# Replaces original file.
from shutil import move
from tempfile import NamedTemporaryFile
import pandas as pd
import sys
import csv

pileup_file = sys.argv[1]

data = pd.read_csv(pileup_file,
                   sep=' ',
                   header=None,
                   dtype=str)

data[data.columns[0]] = data.apply(lambda row: row[data.columns[0]].replace('chr',''), axis=1)

with NamedTemporaryFile(delete=False) as tmp_source:
    data.to_csv(tmp_source.name,
                index=False,
                header=False,
                quoting=csv.QUOTE_NONE,
                sep=' ')
move(tmp_source.name, pileup_file)