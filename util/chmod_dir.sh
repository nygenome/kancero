#!/bin/bash
# USAGE: chmod_file.sh txt
# DESCRIPTION: Changes file permissions if the file is owned by user (to prevent failure due to inability to reupdate existing file
dir=$1

# pause because the cluster may report the job done before writting is finished
#sleep 5

if [[ -z ${dir} ]]; then
    echo "No dir provided to chmod" >&2
    exit 1
elif [[ -e ${dir} ]]; then
    user=$( id -u )
    owner=$( stat -c "%u" ${dir} )
    if [ "$owner" -eq "$user" ]
    then
        chmod 770 ${dir}
    fi
else
    echo "File does not exist : ${dir}" >&2
    exit 1
fi
