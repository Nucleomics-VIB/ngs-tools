#!/usr/bin/env bash
# test_issue24_python_tools.sh
# Level 3 test (issue #24): the two small Python tools run on small data, and
# the output must equal the expected files in tests/data/issue24_expected/.
#   nexus2phy.py      NEXUS matrix (0/1/2) to a binary PHYLIP file (2 -> 1)
#   find_Nregions.py  runs of N in a FASTA file, as BED lines
#
# The expected files were written by hand from tests/data/issue24.nexus and
# tests/data/issue24_n.fa. The current code gives the same output on the Mac
# (nexus2phy.py) and on pacbio01 (both), 2026-12-24.
#
# What each part needs, else it is SKIPPED:
#   nexus2phy.py      python3
#   find_Nregions.py  python3 with Biopython (Bio.SeqIO). The Mac python3 of
#                     MacPorts has no Biopython: SKIP there.
#
# Test data is lower case: the commit hook reads upper case DNA as keys.
# find_Nregions.py finds only upper case N: the test writes an upper case copy
# of issue24_n.fa in its temp folder. The lower case file gives no line (a
# soft-masked n run is not a gap for this script).
#
# Not covered (bugs, issue #48): a taxon on the line of the closing ";" is
# dropped, and a file with no matrix gives a traceback.
#
# Usage:  bash tests/test_issue24_python_tools.sh
#   ISSUE24_SCRIPTS  folder of the 2 scripts (default: the repo). (Not
#                    SCRIPTS: the login profile on pacbio01 sets that name.)
#   ISSUE24_PYTHON   the python to use (default: python3 on PATH)
# Needs:  bash and python3. The exit code is 1 when a check FAILS.
# On pacbio01 run it with:  bash -lc 'bash tests/test_issue24_python_tools.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.0 (#24)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE24_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
py=${ISSUE24_PYTHON:-python3}
data="$here/data"
exp="$data/issue24_expected"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue24_test.XXXXXX")
trap 'chmod -R u+w "$work"; rm -rf "$work"' EXIT

pass=0; fail=0; skip=0
ok()   { echo "PASS $1"; pass=$((pass+1)); }
ko()   { echo "FAIL $1"; fail=$((fail+1)); }
sk()   { echo "SKIP $1"; skip=$((skip+1)); }
same() { # name expected actual: on a difference, show it
  if [ -f "$3" ] && cmp -s "$2" "$3"; then ok "$1"; return; fi
  ko "$1"
  if [ ! -f "$3" ]; then echo "     no output file $(basename "$3")"
  elif [ ! -f "$2" ]; then echo "     no expected file; the output is:"; sed 's/^/     | /' "$3"
  else diff "$2" "$3" | head -20 | sed 's/^/     /'; fi
}

# run <dir> <script> <args...>: run the script with $py in the folder
# $work/<dir>; stdout goes to out.txt, stderr to err.txt, the exit code to rc.txt
run() {
  local d="$work/$1" s=$2; shift 2
  mkdir -p "$d"
  (cd "$d" && "$py" "$scripts/$s" "$@" < /dev/null > out.txt 2> err.txt; echo $? > rc.txt)
}
rc_is() { # name dir code
  local rc; rc=$(cat "$2/rc.txt" 2> /dev/null)
  if [ "$rc" = "$3" ]; then ok "$1: exit code $3"
  else ko "$1: exit code ${rc:-none}, expected $3"; sed 's/^/     /' "$2/err.txt" | head -5; fi
}

if ! "$py" -c 'import sys; sys.exit(0 if sys.version_info[0] == 3 else 1)' > /dev/null 2>&1; then
  sk "nexus2phy.py ($py is missing or is not python 3)"
  sk "find_Nregions.py ($py is missing or is not python 3)"
  echo "pass: $pass  fail: $fail  skip: $skip"
  exit 0
fi

# 1. nexus2phy.py ---------------------------------------------------------------
# 1a. input in the current folder: in.phy next to it, 2 becomes 1, "?" stays,
#     the blank line in the matrix is skipped, short names get 10 characters
mkdir -p "$work/nx"; cp "$data/issue24.nexus" "$work/nx/in.nexus"
run nx nexus2phy.py in.nexus
rc_is "nexus2phy.py in.nexus" "$work/nx" 0
same "nexus2phy.py in.nexus: binary PHYLIP in.phy" "$exp/nexus2phy.phy" "$work/nx/in.phy"
if [ "$(cat "$work/nx/out.txt")" = "Converted in.nexus to in.phy" ]; then
  ok "nexus2phy.py in.nexus: the 'Converted' line"
else ko "nexus2phy.py in.nexus: stdout is not 'Converted in.nexus to in.phy'"; sed 's/^/     | /' "$work/nx/out.txt"; fi

# 1b. absolute path from another folder: the .phy goes next to the input,
#     not to the current folder
mkdir -p "$work/nxabs/in" "$work/nxabs/run"; cp "$data/issue24.nexus" "$work/nxabs/in/x.nexus"
run nxabs/run nexus2phy.py "$work/nxabs/in/x.nexus"
rc_is "nexus2phy.py /abs/path/x.nexus" "$work/nxabs/run" 0
same "nexus2phy.py /abs/path/x.nexus: x.phy next to the input" "$exp/nexus2phy.phy" "$work/nxabs/in/x.phy"
extra=$(find "$work/nxabs/run" -type f ! -name out.txt ! -name err.txt ! -name rc.txt)
if [ -z "$extra" ]; then
  ok "nexus2phy.py /abs/path/x.nexus: no file in the current folder"
else ko "nexus2phy.py /abs/path/x.nexus: a file in the current folder"; printf '     %s\n' "$extra"; fi

# 1c. no argument: the usage text and exit code 1
run nxnone nexus2phy.py
rc_is "nexus2phy.py with no argument" "$work/nxnone" 1
if cat "$work/nxnone/out.txt" "$work/nxnone/err.txt" | grep -q '^Usage: '; then
  ok "nexus2phy.py with no argument: usage text"
else ko "nexus2phy.py with no argument: no usage text"; fi

# 1d. a file that does not exist: exit code 1 and no .phy file
run nxmiss nexus2phy.py nothere.nexus
rc_is "nexus2phy.py nothere.nexus" "$work/nxmiss" 1
if [ ! -e "$work/nxmiss/nothere.phy" ]; then ok "nexus2phy.py nothere.nexus: no .phy file"
else ko "nexus2phy.py nothere.nexus: a .phy file was written"; fi

# 2. find_Nregions.py -----------------------------------------------------------
if ! "$py" -c 'import Bio.SeqIO' > /dev/null 2>&1; then
  sk "find_Nregions.py (Biopython is missing for $py)"
else
  # 2a. upper case N: one BED line for each run, 0-based start, end not in
  #     the run; a run at the start, at the end, and over a line break
  mkdir -p "$work/fn"
  awk '/^>/ { print; next } { print toupper($0) }' "$data/issue24_n.fa" > "$work/fn/in.fa"
  run fn find_Nregions.py in.fa
  rc_is "find_Nregions.py <upper case FASTA>" "$work/fn" 0
  same "find_Nregions.py <upper case FASTA>: BED lines" "$exp/find_Nregions.bed" "$work/fn/out.txt"

  # 2b. lower case n: no line (the search is case-sensitive)
  run fnlc find_Nregions.py "$data/issue24_n.fa"
  rc_is "find_Nregions.py <lower case FASTA>" "$work/fnlc" 0
  if [ -f "$work/fnlc/out.txt" ] && [ ! -s "$work/fnlc/out.txt" ]; then
    ok "find_Nregions.py <lower case FASTA>: no line"
  else ko "find_Nregions.py <lower case FASTA>: output not empty"; sed 's/^/     | /' "$work/fnlc/out.txt" | head -5; fi

  # 2c. no argument: the argparse error and exit code 2
  run fnnone find_Nregions.py
  rc_is "find_Nregions.py with no argument" "$work/fnnone" 2
  if grep -q '^usage: ' "$work/fnnone/err.txt"; then ok "find_Nregions.py with no argument: usage text"
  else ko "find_Nregions.py with no argument: no usage text"; fi
fi

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
