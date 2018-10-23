#!/usr/bin/env python2.7
################################################################################
#	USAGE: mv_temp.py directory
#   DESCRIPTION: Script to move a temp directory to a new autoincremented location.
#   Created by Jennifer M Shelton
################################################################################
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2017) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import os
import sys
import logging as log
import shutil
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))



#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################

def main():
    '''
        Script to move a temp directory to a new autoincremented location.
    '''
    help = '''mv_temp.py directory
    '''
    assert len(sys.argv) > 1, help
    temp_dir = sys.argv[1]
    if not os.path.isdir(temp_dir):
        pass
    else:
        
        if temp_dir[-1] == '/':
            temp_dir = temp_dir[:-1]
        
        i=1
        new_dir = temp_dir + '_' + str(i)
        while True:
            if not os.path.isdir(new_dir):
                shutil.move(temp_dir, new_dir)
                break
            else:
                i += 1
                new_dir = '_'.join(temp_dir.split('_')[:-1]) + '_' + str(i)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
