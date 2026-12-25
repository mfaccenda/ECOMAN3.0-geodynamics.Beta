#!/bin/bash
# Rename vtp0001.h5 (4 digits) to vtp00001.h5 (5 digits), as read by D-REX_M, VIZTOMO and VIZVISC.
# Use:  ./rename_vtp_files.sh            all the cookbooks
#       ./rename_vtp_files.sh dir1 dir2  other directories
cd_here=$(cd "$(dirname "$0")" && pwd)
if [ $# -eq 0 ]; then set -- "$cd_here"/*/; fi
n=0
for d in "$@"; do
   for f in "$d"/vtp[0-9][0-9][0-9][0-9].h5; do
      [ -e "$f" ] || continue
      new="$(dirname "$f")/vtp0$(basename "$f" | cut -c4-)"
      if [ -e "$new" ]; then echo "skipped, $new exists"; continue; fi
      mv "$f" "$new" && n=$((n+1))
   done
done
echo "$n files renamed"
