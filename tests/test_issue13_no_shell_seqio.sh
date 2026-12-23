#!/usr/bin/env bash
# test_issue13_no_shell_seqio.sh
# Checks the fix of issue #13: fastaCleanHeader.pl and fastastats.pl read
# compressed FASTA and write the output with no shell.
#   - input .gz, .zip, .bz2 and plain: the list form of open, Bio::SeqIO -fh
#   - fastaCleanHeader.pl -z: bgzip runs in a list-form pipe; Perl opens the file
#   - .bz2 input runs bzip2 -dc (the old code ran bgzip -c, which compresses)
#
# For each script and each input type the test uses an input file whose name
# holds ';touch PWNED_x;' (and one that starts with '-'). No PWNED file may
# appear, and the output must equal the output for plain input.
# Also: perl -c on both scripts, and the perlcritic command of the live
# Bot'Thom scan (the three policies) when perlcritic is installed.
#
# Usage:  bash tests/test_issue13_no_shell_seqio.sh
#   ISSUE13_SCRIPTS  folder of the 2 scripts (default: the repo); point it
#                 at a copy of the old code to see the test fail. (Not
#                 SCRIPTS: the login profile on pacbio01 sets that name.)
# Needs:  perl, gzip, unzip, bzip2, bgzip, BioPerl (Bio::SeqIO). A part whose
#         tool is missing is SKIPPED. The exit code is 1 when a part FAILS.
#         Sequences in the test are lower case on purpose.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.0 (#13)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE13_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
stand_ins="$here/lib"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue13_test.XXXXXX")
trap 'chmod -R u+w "$work"; rm -rf "$work"' EXIT

pass=0; fail=0; skip=0
ok()   { echo "PASS $1"; pass=$((pass+1)); }
ko()   { echo "FAIL $1"; fail=$((fail+1)); }
sk()   { echo "SKIP $1"; skip=$((skip+1)); }
same() { # name expected actual
  if [ -f "$3" ] && [ -s "$3" ] && cmp -s "$2" "$3"; then ok "$1"
  else ko "$1"; fi
}
no_pwned() { # name dir
  if compgen -G "$2/PWNED*" > /dev/null; then ko "$1: a command from the file name ran"
  else ok "$1: no command from the file name ran"; fi
}
has_perl() { perl -M"$1" -e 1 2> /dev/null; }
have() { command -v "$1" > /dev/null; }

# 1. syntax and perlcritic ----------------------------------------------------
for s in fastaCleanHeader.pl fastastats.pl; do
  if has_perl Bio::SeqIO; then
    if perl -I "$stand_ins" -c "$scripts/$s" > /dev/null 2>&1; then ok "perl -c $s"; else ko "perl -c $s"; fi
  else
    sk "perl -c $s (BioPerl, Bio::SeqIO, is missing)"
  fi
done
policies='\bBuiltinFunctions::ProhibitStringyEval\b|\bInputOutput::ProhibitBacktickOperators\b|\bInputOutput::ProhibitTwoArgOpen\b'
if have perlcritic; then
  if (cd "$scripts" && perlcritic --noprofile --quiet --force --severity 1 --only --include "$policies" \
        -- fastaCleanHeader.pl fastastats.pl) > "$work/pc.txt" 2>&1; then
    ok "perlcritic finds no place in the 2 scripts"
  else ko "perlcritic finds places"; sed 's/^/     /' "$work/pc.txt"; fi
else
  sk "perlcritic (not installed)"
fi
# no Bio::SeqIO -file value may hold a mode or a command
if grep -nE -- '-file[[:space:]]*=>' "$scripts/fastaCleanHeader.pl" "$scripts/fastastats.pl" | grep -q .; then
  ko "a Bio::SeqIO -file value is left in the scripts"
else ok "no Bio::SeqIO -file value in the scripts"; fi

# bgzip must run. When it does not (pacbio01 had this until issue #20: it now
# links to htslib 1.24), a stand-in "bgzip" that runs gzip -c checks the pipe
# code on such a host; the test says so.
bgz_note=
if ! { have bgzip && echo x | bgzip -c > /dev/null 2>&1; }; then
  if have gzip; then
    mkdir -p "$work/bin"
    printf '#!/bin/sh\nexec gzip -c\n' > "$work/bin/bgzip"; chmod +x "$work/bin/bgzip"
    PATH="$work/bin:$PATH"; bgz_note=" (stand-in bgzip = gzip -c; real bgzip does not run here)"
  fi
fi

# 2. input files ---------------------------------------------------------------
if ! has_perl Bio::SeqIO; then
  sk "run tests (BioPerl, Bio::SeqIO, is missing)"
  echo "pass: $pass  fail: $fail  skip: $skip"; [ "$fail" -eq 0 ]; exit
fi
fa="$work/in.fa"
printf '%s\n' '>s1 first sequence' acgtacgtacgtacgt acgtac '>s2 second one' ggccggccaatt \
  '>s3' ttttaaaacccc > "$fa"

# make_input <type> <dir> <name>: write the input file <name> of one type
make_input() {
  case "$1" in
    plain) cp "$fa" "$2/$3" ;;
    gz)    gzip -c "$fa" > "$2/$3" ;;
    bz2)   bzip2 -c "$fa" > "$2/$3" ;;
    zip)   perl -MIO::Compress::Zip=zip -e 'zip $ARGV[0] => $ARGV[1], Name => "in.fa" or die' "$fa" "$2/$3" ;;
  esac
}
ext() { case "$1" in plain) echo fa ;; *) echo "fa.$1" ;; esac; }
tool_ok() { case "$1" in plain) return 0 ;; gz) have gzip ;; bz2) have bzip2 ;; zip) have unzip ;; esac; }

# reference output: plain input with a safe name
ref="$work/ref"; mkdir -p "$ref"; cp "$fa" "$ref/ref.fa"
(cd "$ref" && perl "$scripts/fastaCleanHeader.pl" -i ref.fa > /dev/null 2>&1)
(cd "$ref" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i ref.fa > /dev/null 2>&1)
[ -s "$ref/ref_cleaned.fa" ] || echo "NOTE: reference run of fastaCleanHeader.pl gave no output"
tail -n +3 "$ref/ref_stats.txt" > "$ref/stats_tail.txt" 2> /dev/null

for type in plain gz zip bz2; do
  if ! tool_ok "$type"; then sk "$type input (tool is missing)"; continue; fi
  for stem in 'h;touch PWNED_x;' '-dash;touch PWNED_y;'; do
    name="$stem.$(ext "$type")"
    label=".$(ext "$type") named '$stem'"
    # fastaCleanHeader.pl, plain output
    d="$work/c_${type}_${#stem}"; mkdir -p "$d"; make_input "$type" "$d" "$name"
    (cd "$d" && perl "$scripts/fastaCleanHeader.pl" -i "$name" > /dev/null 2> err.txt)
    same "fastaCleanHeader.pl $label: output" "$ref/ref_cleaned.fa" "$d/${stem}_cleaned.fa"
    no_pwned "fastaCleanHeader.pl $label" "$d"
    # fastaCleanHeader.pl -z, bgzip output
    if have bgzip; then
      d="$work/z_${type}_${#stem}"; mkdir -p "$d"; make_input "$type" "$d" "$name"
      (cd "$d" && perl "$scripts/fastaCleanHeader.pl" -z -i "$name" > /dev/null 2> err.txt)
      if [ -f "$d/${stem}_cleaned.fa.gz" ]; then gzip -dc "$d/${stem}_cleaned.fa.gz" > "$d/out.fa" 2> /dev/null; fi
      same "fastaCleanHeader.pl -z $label: bgzip output$bgz_note" "$ref/ref_cleaned.fa" "$d/out.fa"
      no_pwned "fastaCleanHeader.pl -z $label" "$d"
    else
      sk "fastaCleanHeader.pl -z $label (bgzip is missing)"
    fi
    # fastastats.pl
    d="$work/s_${type}_${#stem}"; mkdir -p "$d"; make_input "$type" "$d" "$name"
    (cd "$d" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i "$name" > /dev/null 2> err.txt)
    if [ -f "$d/${stem}_stats.txt" ]; then tail -n +3 "$d/${stem}_stats.txt" > "$d/tail.txt"; fi
    same "fastastats.pl $label: report" "$ref/stats_tail.txt" "$d/tail.txt"
    no_pwned "fastastats.pl $label" "$d"
  done
done

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
