#!/usr/bin/env python2.7

import re

class SlideDeck:
    
    def import_packages(self):
        R = '\documentclass[t]{beamer}\n'
        R += '\usepackage{helvet}\n'
        R += '\usepackage{rotating}\n'
        
        R += '%\usepackage{beamerthemesplit}\n'
        R += '%\usetheme{Rochester}\n'
        
        R += '\usepackage[english]{babel}\n'
        R += '\usepackage[utf8]{inputenc}\n'
        
        R += '% AMSLaTeX packages\n'
        R += '\usepackage{amsthm}\n'
        R += '\usepackage{amsmath}\n'
        R += '\usepackage{amsfonts}\n'
        
        R += '\usepackage{color}\n'
        R += '\usepackage{graphicx}\n'
        R += '\usepackage{grffile}\n'
        R += '\usepackage{pdfpages}\n'
        R += '\usepackage{longtable}\n'
        
        R += '\\begin{document}\n'
        R += '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n'
    
        return(R)
    
    def generate_title_slide(self, project_name, user):
        R = '\\begin{frame}\n'
        R += '\\begin{center}\n'
        R += '\includegraphics[width=2in]{/gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/shared/NYGC_square.jpg}\\\\\n'
        R += '\\Large{{{0}}}\\\\\n'.format(re.sub('_', '\_', project_name))
        R += '\\vspace{0.25in}\n'
        R += '\\small ' + user + '\\\\\n'
        R += '\\today\n'
        R += '\\end{center}\n'
        R += '\end{frame}\n'
        
        R += '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n'
        
        return(R)
    
    def generate_slide(self, title, plot, vspace=None, width=1.0, height=1.0):
        R = '\\begin{frame}\n'
        R += '\\frametitle{' + title + ' }\n'
        R += '\\setlength\\fboxsep{0pt}\n'
        R += '\\begin{center}\n'
        if vspace is not None:
            R += '\\vspace{' + vspace + '}\n'
        R += '\includegraphics[width={{{0}}}\\textwidth,height={{{1}}}\\textheight,keepaspectratio]{{{2}}}\n'.format(width, height, plot)
        if vspace is not None:
            R += '\\vspace{' + vspace + '}\n'
        R += '\end{center}\n'
        R += '\end{frame}\n'
        
        R += '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n'
        return(R)
    
    def add_multipage_document(self, doc):
        R = '\\setbeamercolor{background canvas}{bg=} \n'
        R += '\includepdf[pages=-]{{{0}}} \n'.format(doc)
        
        R += '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n'
        return(R)
    
    def generate_table(self, file, title):
        
        f = open(file)
        header = f.readline().rstrip().split("\t")
        ncol = len(header)
        width = round(8.0/ncol,1)
        
        R = '\\vspace{0.5in}\n'
        R += '{{ ' + title + ' }}\n\n'
        R += '\\tiny\n'
        R += '\\begin{longtable}{ '
        for i in xrange(0, ncol):
            R += 'p{' + str(width) + 'cm} '
        R += ' }\n'

        R += '\hline \n\n'
        
        R += '\\textbf{' + header[0] + '} '
        for i in header[1:]:
            R += '& \\textbf{' + i + '} '
        R += '\\\ \n\n'
        
        R += '\hline \n\n'
        R += '\hline \n\n'
    
    
        for line in f:
            line = line.replace("_", "\_")
            line = line.rstrip().split('\t')
            R += line[0]
            for i in line[1:]:
                R += " & " + i
            R += '\\\ \n\n'
            R += '\hline \n\n'
            
        R += '\end{longtable}\n\n'
        R += '%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n'
        
        f.close()
        return(R)
    
    def end_document(self):
        R = '\end{document}\n'
        return(R)

