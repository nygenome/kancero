#!/usr/bin/env python2.7

#
# Parses the /data/analysis/Customer/Project/metadata/tumor_normal_pairs.txt tab-separated
# file and creates a concordance report 
#
#
# Version 3.0 2016-05-20
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

import imp
import getpass
import optparse
import os
import re
import sys
import glob
from collections import defaultdict


desc = """Parses the /data/analysis/Customer/Project/metadata/tumor_normal_pairs.txt tab-separated file and screates a concordance report."""

parser = optparse.OptionParser(version='%prog version 3.0 20/May/2016', description=desc)
parser.add_option('-P', '--project_dir', help='PROJECT DIRECTORY [mandatory field!]', type="string", action='store')
parser.add_option('-O', '--out_dir', help='OUTPUT DIRECTORY', type="string", action='store')
parser.add_option('-C', '--contamination_files', help='file with contamination_files and pair info for each pair', type="string", action='store')
parser.add_option('-I', '--input_dir', help='INPUT DIRECTORY', action='store')
parser.add_option('-F', '--tumor_normal_file', help='METADATA FILE WITH TAB-SEPARATED T/N PAIRS IN EACH LINE', action='store')
parser.add_option('-R', '--repository', help='REPOSITORY [cwd by default]', type="string", action='store', default=".")
(opts, args) = parser.parse_args()


R = '/data/NYGC/Software/R/R-3.0.2/bin/R'

if not opts.project_dir or not opts.input_dir:
    parser.print_help()
    sys.exit(1)

PROJECT_DIR = opts.project_dir
REPOSITORY = opts.repository
INPUT_DIR = opts.input_dir
out_dir = opts.out_dir

if REPOSITORY is None:
    REPOSITORY = os.getcwd()

TUMOR_NORMAL_FILE = opts.tumor_normal_file

#CancerIO = imp.load_source('/CancerIO', REPOSITORY + '/CancerIO.py')
LatexSlideDeck = imp.load_source('/LatexSlideDeck', REPOSITORY + '/plotting/LatexSlideDeck.py')

if not os.path.isdir(PROJECT_DIR):
    print('ERROR: Project directory {0} cannot be found.'.format(PROJECT_DIR))
    sys.exit(1)
    
if not os.path.isdir(INPUT_DIR):
    print('ERROR: Input directory {0} cannot be found.'.format(INPUT_DIR))
    sys.exit(1)

if not os.path.exists(TUMOR_NORMAL_FILE):
    print('ERROR: Tumor-normal file {0} cannot be found.'.format(TUMOR_NORMAL_FILE))
    sys.exit(1)

if not os.path.exists(R):
    print('ERROR: R not found {0}.'.format(R))
    sys.exit(1)

PROJECT_NAME = re.sub('Project_', '', re.sub('\/$', '', PROJECT_DIR).split('/')[-1])

def generate_contamination_table(TN):
    
    L = []
    with open(opts.contamination_files) as contamination_files_lines:
        for line in contamination_files_lines:
                t, n, contamination_file = line.rstrip().split(',')
                # ========================
                # parse contamination
                # ========================
                f = open(contamination_file)
                line = f.readline()
                n_cont = line.split()[-1]
                line = f.readline()
                t_cont = line.split()[-1]
                L.append([t.replace("_", "\_"),
                          t_cont.replace("%", "\%"),
                          n.replace("_", "\_"),
                          n_cont.replace("%", "\%")])
                f.close()
             
        
    header = ["TUMOR\_ID", "T\_CONT [\%]", "NORMAL\_ID", "N\_CONT [\%]"]
    ncol = 4
    ##width = round(12.0/ncol,1)

    R = '\\vspace{0.5in}\n'
    R += '\\tiny\n'
    R += '\\begin{longtable}{ '
    R += 'p{' + str(3) + 'cm}'
    R += 'p{' + str(1.2) + 'cm} ||'
    R += 'p{' + str(3) + 'cm}'
    R += 'p{' + str(1.2) + 'cm}'


    R += ' }\n'

    R += '\hline \n\n'


    R += '\\textbf{' + header[0] + '} '
    for i in header[1:]:
            R += '& \\textbf{' + i + '} '
    R += '\\\ \n\n'

    R += '\hline \n\n'
    R += '\hline \n\n'

    for line in L:
        R += "{0}  & {1} & {2} & {3}".format(line[0], line[1], line[2], line[3])
        R += '\\\ \n\n'
        R += '\hline \n\n'
        

    R += '\end{longtable}\n\n'
    R += '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n'

    return(R)



f = open(TUMOR_NORMAL_FILE)
TN = []
for line in f:
    if '#'==line[0]:
        continue
    toks = line.strip().split('\t')

    tumor = toks[0]
    normal = toks[1]
    tumor_normal = '{0}--{1}'.format(tumor, normal)
    
    TN.append(tumor_normal)
   
f.close




#
# Make a slide deck
#
Latex = LatexSlideDeck.SlideDeck()

f = open('{0}/Concordance_{1}.tex'.format(out_dir, PROJECT_NAME), 'w')

l = Latex.import_packages()
f.write(l)

# user = getpass.getuser()
# if user == 'akemde':
#    user = 'Anne-Katrin Emde'
# if user == 'avabhyankar':
#    user = 'Avinash Abhyankar'
# elif user == 'egrabowska':
#    user = 'Ewa Grabowska'
# elif user == 'karora':
#    user = 'Kanika Arora'
# elif user == 'kwrzeszczynski':
#    user = 'Kazimierz Wrzeszczynski'
# elif user == 'mshah':
#    user = 'Minita Shah'
# elif user == 'nctoussaint':
#    user = 'Nora Toussaint'
# elif user == 'jshelton':
#    user = 'Jennifer Shelton'
# elif user == 'mjohnson':
#    user = 'Molly Johnson'
# elif user == 'hmgeiger':
#    user = 'Heather Geiger'
# elif user == 'rsanghvi':
#    user = 'Rashesh Sanghvi'
# elif user == 'dlin':
#    user = 'David Lin'

# else:
#    user = 'Temp'

l = Latex.generate_title_slide("Concordance report " + PROJECT_NAME)
f.write(l)

slide_title = "TUMOR-NORMAL CONCORDANCE"
plot_to_add = '{0}/tumor_normal_concordance_matrix.pdf'.format(INPUT_DIR)
l = Latex.generate_slide(slide_title, plot_to_add, height=0.8)
f.write(l)

slide_title = "TUMOR-TUMOR CONCORDANCE"
plot_to_add = '{0}/tumor_tumor_concordance_matrix.pdf'.format(INPUT_DIR)
l = Latex.generate_slide(slide_title, plot_to_add, height=0.8)
f.write(l)

slide_title = "NORMAL-NORMAL CONCORDANCE"
plot_to_add = '{0}/normal_normal_concordance_matrix.pdf'.format(INPUT_DIR)
l = Latex.generate_slide(slide_title, plot_to_add, height=0.8)
f.write(l)

slide_title = "GENOTYPE STATISTICS"
plot_to_add = '{0}/genotype_stats.pdf'.format(INPUT_DIR)
l = Latex.generate_slide(slide_title, plot_to_add, height=0.8)
f.write(l)


f.write('\\begin{frame}[allowframebreaks]\n')
f.write('\\frametitle{{ \centering{{ \Huge{{ Contamination estimates }} }} }}\n\n')
contamination_table = generate_contamination_table(TN)
f.write(contamination_table)    
f.write('\end{frame}\n')
f.write('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n')

    
nu_pages = 1 + (len(TN)-1)/6 
for p in xrange(0, nu_pages-1):
    Plots = []
    for i in xrange (p*6, p*6+6):
        TUMOR, NORMAL = TN[i].split("--")
        plot_to_add = '{0}/SAMPLE_SAMPLE_CONCORDANCE/{1}--{2}_mismatches.pdf'.format(INPUT_DIR, TUMOR, NORMAL)
        if not os.path.exists(plot_to_add):
            print('ERROR: The mismatches pdf: {0} does not exist'.format(plot_to_add))
            sys.exit(10)
        Plots.append(plot_to_add)
            
    
    f.write('\\begin{frame}\n')
    f.write('\\vspace{' + "0.5cm" + '}\n')
    f.write('\\begin{columns}\n')
    f.write('\\column{0.6\\textwidth}\n')
    f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[0]))
    f.write('\\column{0.6\\textwidth}\n')
    f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[1]))
    f.write('\\end{columns}\n')
    
    f.write('\\begin{columns}\n')
    
    f.write('\\column{0.6\\textwidth}\n')
    f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[2]))
    f.write('\\column{0.6\\textwidth}\n')
    f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[3]))
    f.write('\\end{columns}\n')
    f.write('\\begin{columns}\n')
    
    f.write('\\column{0.6\\textwidth}\n')
    f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[4]))
    f.write('\\column{0.6\\textwidth}\n')
    f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[5]))
    f.write('\\end{columns}\n')
    f.write('\end{frame}\n')
    
    f.write('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n')
    
    

    
plots_left = len(TN)%6
if plots_left == 0:
    plots_left = 6
Plots = []
for p in TN[-plots_left:]:
    TUMOR, NORMAL = p.split("--")
    plot_to_add = '{0}/SAMPLE_SAMPLE_CONCORDANCE/{1}--{2}_mismatches.pdf'.format(INPUT_DIR, TUMOR, NORMAL)
    if not os.path.exists(plot_to_add):
        print('ERROR: TThe mismatches pdf: {0} does not exist'.format(plot_to_add))
        sys.exit(10)
    Plots.append(plot_to_add)
    
f.write('\\begin{frame}\n')
for i in xrange(0, plots_left):
    if i%2 == 0:
        f.write('\\begin{columns}\n')
        f.write('\\column{0.6\\textwidth}\n')
        f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[i]))
    else:
        f.write('\\column{0.6\\textwidth}\n')
        f.write('\includegraphics[scale=0.25]{{{0}}} \n'.format(Plots[i]))
        f.write('\\end{columns}\n')
if not plots_left%2 == 0:
    f.write('\\end{columns}\n')
f.write('\end{frame}\n')
f.write('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n')

   


l = Latex.end_document()
f.write(l)
f.close()

print '\n================================================================================'
print 'Running PdfLaTeX'
print '================================================================================\n'

os.system('/usr/bin/pdflatex -output-directory={0} {0}/Concordance_{1}.tex'.format(out_dir, PROJECT_NAME))

#
# Clean up
#
for extension in ['aux', 'log', 'nav', 'out', 'snm', 'toc']:
    if os.path.isfile('{0}/Concordance_{1}.{2}'.format(out_dir, PROJECT_NAME, extension)):
        os.remove('{0}/Concordance_{1}.{2}'.format(out_dir, PROJECT_NAME, extension))

# Change permissions
os.system('chmod -f 660 {0}/*txt'.format(out_dir))
os.system('chmod -f 660 {0}/*pdf'.format(out_dir))
os.system('chmod -f 660 {0}/*tex'.format(out_dir))


print '\n================================================================================'
print 'To open, xpdf {0}/Concordance_{1}.pdf'.format(out_dir, PROJECT_NAME)
print '================================================================================\n'

