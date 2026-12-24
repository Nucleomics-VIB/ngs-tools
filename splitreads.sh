#!/usr/bin/env bash

# add this function to your .bashrc or alike
# split large compressed read files into chunks of fixed size
# suffix is a three digit counter starting with 000
# take compressed input and compress output with pigz
# keeps the read-in-pair suffix in outputs (when the name has one)
# requires pigz installed or modification to use gzip
#
# Stephane Plaisance - VIB-NC Feb-25-2020 v1.0
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1 (#38)
#   - stop with the usage text and exit code 1 when there is no argument
#   - a name with no pair suffix gives s_000.fq.gz, s_001.fq.gz, ...
#   - the split command is an array, not an eval of a string

usage="# splitreads <reads.fastq.gz> <reads per chunk; default 10000000>"
if [ $# -lt 1 ]; then
  printf '\n%s\n' "${usage}"
  exit 1
fi

# threads for pigz (adapt to your needs)
thr=8

input=$1

# extract prefix and read number in pair
# the pair suffix is "_<one character>" before .fastq.gz or .fq.gz
case "${input}" in
  *_?.f*.gz)
    base=$(basename "${input%.f*.gz}")
    pref=$(basename "${input%_?.f*.gz}")
    readn="${base#"${base%%_*}"}"
    ;;
  *)
    # no pair suffix: remove the extension, add no suffix
    pref=$(basename "${input%.f*.gz}")
    readn=""
    ;;
esac

# 10M reads (4 lines each)
binsize=$((${2:-10000000}*4))

# split in bins of ${binsize}
echo "# splitting ${input} in chuncks of $((binsize/4)) reads"

cmd=(split -a 3 -d -l "${binsize}" --numeric-suffixes)
if [ -n "${readn}" ]; then
  cmd+=(--additional-suffix "${readn}")
fi
cmd+=(--filter="pigz -p ${thr} > \$FILE.fq.gz" - "${pref}_")

printf '# zcat %q | ' "${input}"
printf '%q ' "${cmd[@]}"
printf '\n'
zcat "${input}" | "${cmd[@]}"
