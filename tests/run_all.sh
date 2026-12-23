#!/usr/bin/env bash
# run_all.sh
# One command that runs the tests of the repo (issue #15). See tests/TEST_PLAN.md.
#   Level 0  each script is named in tests/TEST_PLAN.md
#   Level 1  syntax of each script
#              .sh   bash -n and shellcheck -S error
#              .pl   perl -c                 (SKIP when a module is missing)
#              .py   py_compile, into a temp folder (no __pycache__ in the repo)
#              .R .r R parse()
#              .awk  gawk -o- (parse only; mawk -W dump when gawk is missing)
#              .c .cpp  gcc / g++ -fsyntax-only   (SKIP when zlib.h is missing)
#   Level 2  "-h" prints the usage text and stops, for the scripts listed in
#            this file (see LEVEL2 below). Each runs in an empty temp folder.
#            The check needs the exit code, the usage text and no new file.
#   Level 3  each tests/test_issue*.sh runs, and its PASS/FAIL/SKIP lines count.
#   Level 4  wrappers of large tools: level 1 and level 2 only.
#
# Usage:  bash tests/run_all.sh
#   RUN_ALL_DIR  folder of the scripts for levels 0 to 2 (default: the repo).
#                Point it at a copy with a syntax error to see a FAIL at
#                level 1. (Not SCRIPTS: the login profile on pacbio01 sets
#                that name.) Level 3 always tests the repo of this runner.
#   RUN_ALL_QUIET=1  print only FAIL, SKIP and the totals.
# Exit code: 1 when a check FAILS, else 0. A missing tool or module is a SKIP.
# On pacbio01 run it with:  bash -lc 'bash tests/run_all.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.0 (#15)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
dir=${RUN_ALL_DIR:-$repo}
dir=$(cd "$dir" && pwd) || exit 2
quiet=${RUN_ALL_QUIET:-0}
plan="$here/TEST_PLAN.md"

tmp=$(mktemp -d "${TMPDIR:-/tmp}/run_all.XXXXXX") || exit 2
trap 'chmod -R u+w "$tmp"; rm -rf "$tmp"' EXIT

pass=0; fail=0; skip=0
ok() { pass=$((pass+1)); [ "$quiet" = 1 ] || echo "PASS $1"; }
ko() { fail=$((fail+1)); echo "FAIL $1"; }
sk() { skip=$((skip+1)); echo "SKIP $1"; }
has() { command -v "$1" > /dev/null 2>&1; }
tmo() { if has timeout; then timeout 30 "$@"; elif has gtimeout; then gtimeout 30 "$@"; else "$@"; fi; }

# -- the list of scripts ------------------------------------------------------
# Every script of the folder: shell, Perl, Python, R, awk, C, C++. Headers and
# the binaries of filter_N_seq/bin are not scripts.
list=$(cd "$dir" && find . \( -name .git -o -name .claude -o -name __pycache__ \) -prune -o \
  -type f \( -name '*.sh' -o -name '*.pl' -o -name '*.py' -o -name '*.R' -o -name '*.r' \
  -o -name '*.awk' -o -name '*.c' -o -name '*.cpp' \) -print | sed 's|^\./||' | LC_ALL=C sort)

# -- level 0: the plan names each script ---------------------------------------
echo "== level 0: each script is in tests/TEST_PLAN.md"
if [ ! -f "$plan" ]; then
  ko "L0 tests/TEST_PLAN.md is missing"
else
  for f in $list; do
    if grep -qF "\`$f\`" "$plan"; then ok "L0 $f"; else ko "L0 $f is not in tests/TEST_PLAN.md"; fi
  done
fi

# -- level 1: syntax -----------------------------------------------------------
echo "== level 1: syntax"
check() { # name command...   (the command output goes to $tmp/out)
  local name=$1; shift
  if "$@" > "$tmp/out" 2>&1; then ok "$name"; else ko "$name"; head -5 "$tmp/out" | sed 's/^/     /'; fi
}
verdict_rules() { # file: the rules that .botthom/verdicts.yaml excuses in this file, as SC1,SC2
  [ -f "$dir/.botthom/verdicts.yaml" ] || return 0
  awk -F'"' -v f="$1" '/^  - rule:/{r=$2} /^    path:/{ if ($2 == f) printf "%s%s", (n++ ? "," : ""), r }' \
    "$dir/.botthom/verdicts.yaml"
}
for f in $list; do
  p="$dir/$f"
  case $f in
    *.sh)
      check "L1 bash -n $f" bash -n "$p"
      if has shellcheck; then
        # a rule with a verdict in .botthom/verdicts.yaml is a known false alarm
        ex=$(verdict_rules "$f")
        if [ -n "$ex" ]; then check "L1 shellcheck -S error $f (verdicts: $ex)" shellcheck -S error -e "$ex" "$p"
        else check "L1 shellcheck -S error $f" shellcheck -S error "$p"; fi
      else sk "L1 shellcheck $f (shellcheck is missing)"; fi ;;
    *.pl)
      if ! has perl; then sk "L1 perl -c $f (perl is missing)"
      elif perl -c "$p" > "$tmp/out" 2>&1; then ok "L1 perl -c $f"
      elif grep -q "Can't locate" "$tmp/out"; then
        sk "L1 perl -c $f ($(grep -o "Can't locate [^ ]*" "$tmp/out" | head -1 | sed "s/Can't locate //") is missing)"
      else ko "L1 perl -c $f"; head -5 "$tmp/out" | sed 's/^/     /'; fi ;;
    *.py)
      if ! has python3; then sk "L1 py_compile $f (python3 is missing)"
      else check "L1 py_compile $f" python3 -I -c \
        'import py_compile,sys; py_compile.compile(sys.argv[1], cfile=sys.argv[2], doraise=True)' "$p" "$tmp/py.pyc"; fi ;;
    *.R|*.r)
      if ! has Rscript; then sk "L1 R parse $f (Rscript is missing)"
      else check "L1 R parse $f" Rscript -e 'invisible(parse(file = commandArgs(TRUE)[1]))' "$p"; fi ;;
    *.awk)
      if has gawk; then check "L1 gawk parse $f" gawk -o- -f "$p"
      elif has mawk; then check "L1 mawk parse $f" mawk -W dump -f "$p"
      else sk "L1 awk parse $f (gawk and mawk are missing)"; fi ;;
    *.c|*.cpp)
      if [[ $f == *.c ]]; then cc=gcc; lang="-x c"; else cc=g++; lang="-x c++"; fi
      if ! has "$cc"; then sk "L1 $cc -fsyntax-only $f ($cc is missing)"
      elif $cc $lang -fsyntax-only "$p" > "$tmp/out" 2>&1; then ok "L1 $cc -fsyntax-only $f"
      elif grep -q "zlib.h" "$tmp/out"; then sk "L1 $cc -fsyntax-only $f (zlib.h is missing)"
      else ko "L1 $cc -fsyntax-only $f"; head -5 "$tmp/out" | sed 's/^/     /'; fi ;;
  esac
done

# -- level 2: -h prints the usage text and stops --------------------------------
# The code of each script was read: -h runs before any work. "0" or "1" is the
# exit code that the code gives; "nz" is a die in Perl (any non-zero code).
LEVEL2="
DownsampleBam_x.sh 0
Eukaryome_classify_ITS.sh 1
Unite_classify_ITS.sh 1
Unite_classify_ITS_bck.sh 1
asm2cvg.sh 0
asm2dotplot.sh 0
bcftoolsParallel.sh 0
cmpasm2vcf.sh 0
fasta2consensus.sh 0
gcpercent.sh 0
genmap_mappability.sh 0
gepard_plot.sh 0
makeENSref.sh 0
mappability.sh 0
mapped2fastx.sh 0
mappedlongreads.sh 0
mappedpairedreads.sh 0
mauve_reorder.sh 0
merge2multiVCF.sh 0
mummer_biplot.sh 0
run_Deepvariant.sh 0
run_GLnexus.sh 0
run_Hap_py.sh 0
run_StarBuildRef.sh 0
run_assemblytics.sh 0
run_clumpify.sh 0
run_freebayes.sh 0
run_funAnnotate.sh 0
run_mm2PMDeepvariant.sh 0
tsv2md.sh 1
varscan2mpileup2cns.sh 0
varscan2mpileup2somatic.sh 0
varscan2mpileup2trio.sh 0
fasta2merge.pl nz
fastaCleanHeader.pl nz
fastaConsensusFilter.pl nz
fastaSplit.pl nz
fastabreak.pl nz
fastarotate.pl nz
fastastats.pl nz
joinFastqPair.pl nz
vcf2binary.pl nz
"
echo "== level 2: -h prints the usage text"
n=0
while read -r f want; do
  [ -n "$f" ] || continue
  p="$dir/$f"
  if [ ! -f "$p" ]; then ko "L2 -h $f (the script is missing)"; continue; fi
  case $f in *.pl) interp=perl ;; *) interp=bash ;; esac
  if ! has "$interp"; then sk "L2 -h $f ($interp is missing)"; continue; fi
  n=$((n+1)); w="$tmp/l2.$n"; mkdir "$w"
  (cd "$w" && tmo "$interp" "$p" -h < /dev/null > "$tmp/l2.out" 2> "$tmp/l2.err"); rc=$?
  cat "$tmp/l2.out" "$tmp/l2.err" > "$tmp/l2.all"
  if grep -q "Can't locate" "$tmp/l2.all"; then
    sk "L2 -h $f ($(grep -o "Can't locate [^ ]*" "$tmp/l2.all" | head -1 | sed "s/Can't locate //") is missing)"; continue
  fi
  bad=""
  if [ "$want" = nz ]; then [ "$rc" -ne 0 ] || bad="$bad exit code is 0, expected non-zero;"
  else [ "$rc" -eq "$want" ] || bad="$bad exit code is $rc, expected $want;"; fi
  grep -qi usage "$tmp/l2.all" || bad="$bad no usage text;"
  [ -z "$(ls -A "$w")" ] || bad="$bad new file: $(ls -A "$w" | head -3 | tr '\n' ' ');"
  if [ -z "$bad" ]; then ok "L2 -h $f"; else ko "L2 -h $f:$bad"; fi
done <<< "$LEVEL2"

# -- level 3: the test of each fixed issue ---------------------------------------
echo "== level 3: tests/test_issue*.sh"
for t in "$here"/test_issue*.sh; do
  [ -f "$t" ] || continue
  tn=$(basename "$t")
  bash "$t" > "$tmp/l3.out" 2>&1; rc=$?
  tp=$(grep -cE '^PASS[ :]' "$tmp/l3.out"); tf=$(grep -cE '^FAIL[ :]' "$tmp/l3.out"); ts=$(grep -cE '^SKIP[ :]' "$tmp/l3.out")
  grep -E '^(FAIL|SKIP)[ :]' "$tmp/l3.out" | sed "s/^/  [$tn] /"
  pass=$((pass+tp)); fail=$((fail+tf)); skip=$((skip+ts))
  if [ "$rc" -ne 0 ] && [ "$tf" -eq 0 ]; then ko "L3 $tn exits with code $rc and prints no FAIL line"; tail -5 "$tmp/l3.out" | sed 's/^/     /'; fi
  [ "$quiet" = 1 ] || echo "     $tn: PASS $tp  FAIL $tf  SKIP $ts  (exit code $rc)"
done

echo "== totals"
echo "PASS $pass  FAIL $fail  SKIP $skip"
[ "$fail" -eq 0 ]
