#!/bin/bash
# USAGE: chmod_file.sh txt
# DESCRIPTION: Changes file permissions if the file is owned by user (to prevent failure due to inability to reupdate existing file
txt=$1

# pause because the cluster may report the job done before writting is finished
#sleep 5

if [[ -z ${txt} ]]; then
    echo "No file provided to chmod" >&2
    exit 1
elif [[ -e ${txt} ]]; then
    user=$( id -u )
    owner=$( stat -c "%u" ${txt} )
    if [ "$owner" -eq "$user" ]
    then
        chmod 660 ${txt}
    fi
else
    echo "File does not exist : ${txt}" >&2
    exit 1
fi
