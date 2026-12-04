#!/bin/bash

# script name: consensusQualFilter.sh
# compute the % UpperCase nucleotides in consensus
# compare to minimal value provided by user
# output only sequences that have a higher percentage of capital nucleotides
# corresponding to better consensus
# report bad sequences to stderr
#
# Stephane Plaisance (VIB-NC) 2021/12/30; v1.0
# Stephane Plaisance (VIB Nucleomics Core) 2026-12-04; v1.1: count bases in awk, no shell command (#4)
#
# visit our Git: https://github.com/Nucleomics-VIB

# somehow not doing it completely
# see fastaConsensusFilter.pl for OK variant
exit 1

infile=$1
minpc=${2:-100}

bioawk -c fastx -v minpc="${minpc}" 'BEGIN{min=100*minpc}{
# count the upper-case and lower-case bases in awk: no shell command (#4)
s = $seq; UC = gsub(/[ATGCN]/, "", s);
s = $seq; LC = gsub(/[atgcn]/, "", s);
perc = (UC+LC > 0) ? int(10000*UC/(UC+LC)) : 0;
if ( perc >= min )
  print ">"$name"\n"$seq;
else
  print "## low quality sequence ("sprintf("%.2f%%",perc/100)")\n>"$name"\n"$seq > "/dev/stderr";
}' "${infile}"
