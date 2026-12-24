#!/usr/bin/env bash
# test_issue25_gc_density.sh
# Level 3 test (issue #25): the GC and feature density shell tools run on
# small data, and the output must equal the expected files in
# tests/data/issue25_expected/.
#   gcpercent.sh    GC fraction in windows of a FASTA file, as an IGV track
#   bed2density.sh  count of BED features in windows of a genome, as an IGV track
#
# The expected files are the output of the current code on pacbio01
# (bedtools 2.31.1), 2026-12-24. Each value was checked by hand against
# tests/data/issue25_genome.fa, issue25.genome and issue25_features.bed.
#
# What each part needs, else it is SKIPPED:
#   gcpercent.sh   bioawk, bedtools and gawk. igvtools is on no host: when it
#                  is missing, a stand-in igvtools writes the arguments it
#                  gets, and the test checks the command that the script
#                  makes. When the real igvtools is there, the test checks
#                  that a .tdf file is made.
#                  The argument checks (no -i, a missing file) need nothing:
#                  stand-ins of the four tools are first on PATH.
#   bed2density.sh bedtools
#
# Test data is lower case: the commit hook reads upper case DNA as keys.
# bedtools nuc counts lower case bases as A, C, G and T.
# Both scripts write their output next to their input: the test copies the
# input into its temp folder first.
#
# Not covered (bugs, issue #50): the .igv files have no header row;
# bed2density.sh with a BED file of 3 columns exits 0 with an empty track;
# gcpercent.sh with no -i stops before its message.
#
# Usage:  bash tests/test_issue25_gc_density.sh
#   ISSUE25_SCRIPTS  folder of the 2 scripts (default: the repo). (Not
#                    SCRIPTS: the login profile on pacbio01 sets that name.)
# Needs:  bash. The exit code is 1 when a check FAILS.
# On pacbio01 run it with:  bash -lc 'bash tests/test_issue25_gc_density.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.0 (#25)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE25_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
data="$here/data"
exp="$data/issue25_expected"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue25_test.XXXXXX")
trap 'chmod -R u+w "$work"; rm -rf "$work"' EXIT

pass=0; fail=0; skip=0
ok()   { echo "PASS $1"; pass=$((pass+1)); }
ko()   { echo "FAIL $1"; fail=$((fail+1)); }
sk()   { echo "SKIP $1"; skip=$((skip+1)); }
has()  { command -v "$1" > /dev/null 2>&1; }
same() { # name expected actual: on a difference, show it
  if [ -f "$3" ] && cmp -s "$2" "$3"; then ok "$1"; return; fi
  ko "$1"
  if [ ! -f "$3" ]; then echo "     no output file $(basename "$3")"
  elif [ ! -f "$2" ]; then echo "     no expected file; the output is:"; sed 's/^/     | /' "$3"
  else diff "$2" "$3" | head -20 | sed 's/^/     /'; fi
}

# run <dir> <script> <args...>: run the script with bash in the folder
# $work/<dir>, with PATH set to $XPATH (default: PATH); stdout goes to
# out.txt, stderr to err.txt, the exit code to rc.txt
run() {
  local d="$work/$1" s=$2; shift 2
  mkdir -p "$d"
  (cd "$d" && PATH="${XPATH:-$PATH}" bash "$scripts/$s" "$@" \
     < /dev/null > out.txt 2> err.txt; echo $? > rc.txt)
}
rc_is() { # name dir code
  local rc; rc=$(cat "$2/rc.txt" 2> /dev/null)
  if [ "$rc" = "$3" ]; then ok "$1: exit code $3"
  else ko "$1: exit code ${rc:-none}, expected $3"; sed 's/^/     /' "$2/err.txt" | head -5; fi
}
says() { # name file text: the file has a line equal to the text
  if grep -qxF -- "$3" "$2" 2> /dev/null; then ok "$1"
  else ko "$1: no line '$3'"; sed 's/^/     | /' "$2" | head -5; fi
}

# Stand-ins. $work/fake: the four tools of gcpercent.sh, which fail when they
# run (the argument checks stop before). $work/igv: an igvtools that writes
# its arguments, one per line, to igvtools_args.txt in the current folder.
mkdir -p "$work/fake" "$work/igv"
for t in bioawk bedtools igvtools gawk; do
  printf '#!/bin/sh\necho "stand-in %s must not run" >&2\nexit 99\n' "$t" > "$work/fake/$t"
done
printf '#!/bin/sh\nprintf "%%s\\n" "$@" > igvtools_args.txt\n' > "$work/igv/igvtools"
chmod +x "$work"/fake/* "$work/igv/igvtools"

# 1. gcpercent.sh: argument checks ----------------------------------------------
# 1a. no -i: exit code 1 and no output folder. (Today basename with no
# operand stops the script under set -e, before the message "# no fasta
# provided!": the test does not check the message.)
XPATH="$work/fake:$PATH" run gcnoi gcpercent.sh -w 10
rc_is "gcpercent.sh with no -i" "$work/gcnoi" 1
if [ -z "$(find "$work/gcnoi" -name '*-gcpercent')" ]; then ok "gcpercent.sh with no -i: no output folder"
else ko "gcpercent.sh with no -i: an output folder is made"; fi

# 1b. a file that does not exist: a message, exit code 1 and no output folder
XPATH="$work/fake:$PATH" run gcmiss gcpercent.sh -i nothere.fa
rc_is "gcpercent.sh -i <missing file>" "$work/gcmiss" 1
says "gcpercent.sh -i <missing file>: message" "$work/gcmiss/out.txt" "## ERROR! Fasta input not found"
if [ ! -e "$work/gcmiss/nothere-gcpercent" ]; then ok "gcpercent.sh -i <missing file>: no output folder"
else ko "gcpercent.sh -i <missing file>: the folder nothere-gcpercent is made"; fi

# 2. gcpercent.sh on issue25_genome.fa ------------------------------------------
missing=""
for t in bioawk bedtools gawk; do has "$t" || missing="$missing $t"; done
if [ -n "$missing" ]; then
  sk "gcpercent.sh on small data: missing$missing"
else
  if has igvtools; then realigv=1; gpath=$PATH
  else realigv=0; gpath="$work/igv:$PATH"; fi

  # 2a. -w 10: 5 windows; the folder is <input prefix>-gcpercent
  mkdir -p "$work/gc10"; cp "$data/issue25_genome.fa" "$work/gc10/"
  XPATH=$gpath run gc10 gcpercent.sh -i issue25_genome.fa -w 10
  rc_is "gcpercent.sh -w 10" "$work/gc10" 0
  says "gcpercent.sh -w 10: done message" "$work/gc10/out.txt" "# all done."
  o="$work/gc10/issue25_genome-gcpercent"
  same "gcpercent.sh -w 10: sizes"           "$exp/gc_sizes.txt"     "$o/issue25_genome.sizes"
  same "gcpercent.sh -w 10: windows"         "$exp/gc_10bps.bed"     "$o/issue25_genome.10bps.bed"
  same "gcpercent.sh -w 10: bedtools nuc"    "$exp/gc_nuc_10bps.txt" "$o/issue25_genome_nuc_10bps.txt"
  same "gcpercent.sh -w 10: GC track (.igv)" "$exp/gc_10.igv"        "$o/issue25_genome_GC_10.igv"
  if [ "$realigv" = 1 ]; then
    if [ -s "$o/issue25_genome_GC_10.tdf" ]; then ok "gcpercent.sh -w 10: igvtools makes the .tdf"
    else ko "gcpercent.sh -w 10: no .tdf file from igvtools"; fi
  else
    same "gcpercent.sh -w 10: igvtools command (stand-in)" \
      "$exp/gc_igvtools_args.txt" "$work/gc10/igvtools_args.txt"
  fi

  # 2b. -p mygc and the default width (100): one window per record
  mkdir -p "$work/gcp"; cp "$data/issue25_genome.fa" "$work/gcp/"
  XPATH=$gpath run gcp gcpercent.sh -i issue25_genome.fa -p mygc
  rc_is "gcpercent.sh -p mygc" "$work/gcp" 0
  same "gcpercent.sh -p mygc: GC track, width 100" \
    "$exp/gc_100.igv" "$work/gcp/mygc-gcpercent/issue25_genome_GC_100.igv"
fi

# 3. bed2density.sh -------------------------------------------------------------
# windows of 1 kb; f3 crosses two windows; a window with no feature has no line
if ! has bedtools; then
  sk "bed2density.sh on small data: missing bedtools"
else
  mkdir -p "$work/dens"
  cp "$data/issue25.genome" "$data/issue25_features.bed" "$work/dens/"
  run dens bed2density.sh issue25.genome 1 issue25_features.bed
  rc_is "bed2density.sh" "$work/dens" 0
  same "bed2density.sh: windows"           "$exp/density_1k_windows.bed" "$work/dens/issue25.genome_1k_windows.bed"
  same "bed2density.sh: window x feature"  "$exp/density_1k_windows.txt" "$work/dens/issue25_features_1k_windows.txt"
  same "bed2density.sh: density track"     "$exp/density_1k.igv"         "$work/dens/issue25_features_1k_density.igv"
fi

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
