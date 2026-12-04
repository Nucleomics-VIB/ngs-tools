#!/usr/bin/env bash
# test_issue4_no_shell.sh
# Checks the fix of issue #4: four scripts no longer put input data into a
# shell command, and they give the same output as the old code.
#   consensusQualFilter.sh, fastq2metrics.awk, fastaSplit.pl, lendist.R
# The expected files in tests/data/issue4_expected/ come from the old code,
# run on pacbio01 on 2026-12-04 (safe input only).
#
# Usage:  bash tests/test_issue4_no_shell.sh
# Needs:  bioawk (on PATH, or BIOAWK=/path/to/bioawk), awk (gawk preferred),
#         perl with BioPerl, Rscript with readr and ggplot2.
# A part whose tool is missing is SKIPPED. The exit code is 1 when a part FAILS.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-04 v1.0
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-04 v1.1: lendist.R needs a file named bioawk (#5)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
data="$here/data"
exp="$data/issue4_expected"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue4_test.XXXXXX")
trap 'rm -rf "$work"' EXIT

pass=0; fail=0; skip=0
ok()   { echo "PASS $1"; pass=$((pass+1)); }
ko()   { echo "FAIL $1"; fail=$((fail+1)); }
sk()   { echo "SKIP $1"; skip=$((skip+1)); }
same() { # name expected actual
  if cmp -s "$2" "$3"; then ok "$1"; else ko "$1"; diff "$2" "$3" | head -5; fi
}
no_pwned() { # name dir: a hostile input creates a file PWNED_* when it runs
  if compgen -G "$2/PWNED*" > /dev/null; then ko "$1: a command from the input ran"
  else ok "$1: no command from the input ran"; fi
}

BIOAWK=${BIOAWK:-$(command -v bioawk || true)}
AWK=${AWK:-$(command -v gawk || command -v awk)}

# 1. consensusQualFilter.sh ------------------------------------------------
if [ -n "$BIOAWK" ]; then
  d="$work/cqf"; mkdir "$d"; cd "$d" || exit 1
  # the script is disabled with 'exit 1'; remove that line in a copy
  sed '/^exit 1$/d' "$repo/consensusQualFilter.sh" > cqf.sh
  binpath="$(dirname "$BIOAWK"):$PATH"
  for pc in 50 90 99 100; do
    PATH="$binpath" bash cqf.sh "$data/issue4_consensus.fa" "$pc" > "out.$pc" 2> "err.$pc"
  done
  PATH="$binpath" bash cqf.sh "$data/issue4_consensus.fa" > out.default 2> err.default
  for pc in 50 90 99 100 default; do
    same "consensusQualFilter min=$pc stdout" "$exp/consensus_$pc.stdout" "out.$pc"
    same "consensusQualFilter min=$pc stderr" "$exp/consensus_$pc.stderr" "err.$pc"
  done
  cp "$data/issue4_hostile.fa" .
  PATH="$binpath" bash cqf.sh issue4_hostile.fa 50 > out.h 2> err.h
  no_pwned "consensusQualFilter hostile FASTA" "$d"
  n=$(cat out.h err.h | grep -c '^>')
  if [ "$n" = 2 ]; then ok "consensusQualFilter hostile FASTA: 2 records out"
  else ko "consensusQualFilter hostile FASTA: $n records out, expected 2"; fi
else
  sk "consensusQualFilter.sh (no bioawk; set BIOAWK=/path/to/bioawk)"
fi

# 2. fastq2metrics.awk -----------------------------------------------------
d="$work/fq2m"; mkdir "$d"; cd "$d" || exit 1
# the file starts with the line 'NOT OK - TO BE CHECKED'; remove it in a copy
sed 1d "$repo/fastq2metrics.awk" > fq2m.awk
"$AWK" -f fq2m.awk "$data/issue4_reads.fastq" > out.tsv 2> err.txt
same "fastq2metrics.awk ($AWK)" "$exp/fastq2metrics.tsv" out.tsv
"$AWK" -f fq2m.awk "$data/issue4_hostile.fastq" > out_h.tsv 2> err_h.txt
same "fastq2metrics.awk hostile quality (\" \` \$ \\ ')" "$exp/fastq2metrics_hostile.tsv" out_h.tsv

# 3. fastaSplit.pl ---------------------------------------------------------
if perl -MBio::SeqIO -e 1 2>/dev/null; then
  d="$work/split"; mkdir "$d"; cd "$d" || exit 1
  # a name that runs a command in the old code (grep in backticks)
  name='in put;touch PWNED_grep;x.fa'
  cp "$data/issue4_split.fa" "$name"
  perl "$repo/fastaSplit.pl" "$name" part 3 > split.stdout 2> split.stderr
  same "fastaSplit.pl stdout" "$exp/split.stdout" split.stdout
  ls part_*.fasta > split_files.txt
  same "fastaSplit.pl output files" "$exp/split_files.txt" split_files.txt
  cat part_*.fasta > split_all.fa
  same "fastaSplit.pl output records" "$exp/split_all.fa" split_all.fa
  no_pwned "fastaSplit.pl hostile file name" "$d"
else
  sk "fastaSplit.pl (no BioPerl)"
fi

# 4. lendist.R -------------------------------------------------------------
if [ -n "$BIOAWK" ] && Rscript -e 'suppressMessages({library(readr); library(ggplot2)})' >/dev/null 2>&1; then
  d="$work/lendist"; mkdir "$d"; cd "$d" || exit 1
  # a bioawk wrapper keeps a copy of the length table that lendist.R reads;
  # lendist.R runs the literal command "bioawk", so the wrapper has that name (#5)
  mkdir wrap
  cat > wrap/bioawk <<EOF
#!/bin/sh
"$BIOAWK" "\$@" | tee -a "$d/len_info.log"
EOF
  chmod 755 wrap/bioawk
  touch marker
  cp "$data/issue4_asmA.fa" "$data/issue4_asmB.fa" .
  BIOAWK="$d/wrap/bioawk" Rscript "$repo/lendist.R" issue4_asmA.fa issue4_asmB.fa > run1.log 2>&1
  same "lendist.R length table" "$exp/len_info.txt" len_info.log
  if [ -s assembly_sizes.pdf ]; then ok "lendist.R wrote assembly_sizes.pdf"
  else ko "lendist.R wrote no assembly_sizes.pdf"; cat run1.log; fi
  rm -f len_info.log assembly_sizes.pdf
  BIOAWK="$d/wrap/bioawk" Rscript "$repo/lendist.R" 'issue4_asm*.fa' > run2.log 2>&1
  same "lendist.R quoted glob" "$exp/len_info.txt" len_info.log
  rm -f len_info.log assembly_sizes.pdf
  cp issue4_asmA.fa 'asm A.fa'
  # shellcheck disable=SC2016  # the $( ) and backticks must stay literal
  cp issue4_asmB.fa 'asm$(touch PWNED_R)`touch PWNED_tick`.fa'
  # shellcheck disable=SC2016
  BIOAWK="$d/wrap/bioawk" Rscript "$repo/lendist.R" 'asm A.fa' 'asm$(touch PWNED_R)`touch PWNED_tick`.fa' > run3.log 2>&1
  no_pwned "lendist.R hostile file names" "$d"
  n=$(wc -l < len_info.log | tr -d ' ')
  if [ "$n" = "$(wc -l < "$exp/len_info.txt" | tr -d ' ')" ] && [ -s assembly_sizes.pdf ]; then
    ok "lendist.R hostile file names: all contigs read, PDF written"
  else ko "lendist.R hostile file names: $n lines"; cat run3.log; fi
  if [ -n "$(find /tmp -maxdepth 1 -name len_info.txt -newer marker 2>/dev/null)" ]; then
    ko "lendist.R wrote /tmp/len_info.txt"
  else ok "lendist.R did not write /tmp/len_info.txt"; fi
  # a BIOAWK file with another name stops with a clear message (#5)
  cp wrap/bioawk wrap/bioawk_other
  if BIOAWK="$d/wrap/bioawk_other" Rscript "$repo/lendist.R" issue4_asmA.fa > run4.log 2>&1; then
    ko "lendist.R BIOAWK with another name: no stop"
  elif grep -q "BIOAWK must be the path of a file named bioawk" run4.log; then
    ok "lendist.R BIOAWK with another name: clear stop"
  else ko "lendist.R BIOAWK with another name: wrong message"; cat run4.log; fi
else
  sk "lendist.R (no bioawk, or no Rscript with readr and ggplot2)"
fi

echo "---"
echo "passed: $pass  failed: $fail  skipped: $skip"
[ "$fail" -eq 0 ]
