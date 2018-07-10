
change_files_permissions_to_660.sh - The name says it all.

clip_overlap_project.py - Clip the regions where the reads overlap due to short insert
                  size, for all BAMs in a project directory, and create a
                  copy of the project in $PROJECT_DIR_clip/ that's ready for
                  calling. Calls clip_overlap_index_bam.sh.


