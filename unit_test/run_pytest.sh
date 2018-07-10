#!/bin/bash
#	USAGE: bash kancero/unit_test/run_pytest.sh
#   DESCRIPTION: Functions to test script. For more details see help(tool).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0.4
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
unit_test_dir=$( dirname $0 )
cd ${unit_test_dir}
/gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/envs/kancero/bin/pytest