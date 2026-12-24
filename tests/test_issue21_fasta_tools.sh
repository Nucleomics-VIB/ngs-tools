#!/usr/bin/env bash
# test_issue21_fasta_tools.sh
# Level 3 test (issue #21): the FASTA Perl tools run on small data, and the
# output must equal the expected files in tests/data/issue21_expected/.
#   fasta2merge.pl, fastaCleanHeader.pl, fastaConsensusFilter.pl,
#   fastaSplit.pl, fastabreak.pl, fastarotate.pl, fastastats.pl
#
# The expected files come from the current code, run on pacbio01
# (BioPerl 1.6.924) on 2026-12-23. Each value was also checked by hand.
# Sections 1 to 7 run each script in its own temp folder, with an input file
# name in that folder. Section 8 (issue #33) runs the scripts on an input in a
# subfolder and on an absolute path, and checks -o, the value 0 and a break past
# the end.
#
# Test data is lower case: the commit hook reads upper case DNA as keys.
#   - fastaConsensusFilter.pl needs upper case letters: the test makes them
#     when it runs, and compares the output in lower case.
#   - fastastats.pl gets long sequences, made when the test runs. With these
#     lengths, N50 and N90 were right also in the old code (the sums added
#     the 50 or 90, which only matters on short data). The report check
#     leaves out the "maximum length" line: section 9 (issue #32) checks it,
#     N50 and N90 on tiny data, and -x, against values computed by hand.
#     It loads the stand-in of tests/lib/ for Statistics::Descriptive.
#
# Usage:  bash tests/test_issue21_fasta_tools.sh
#   ISSUE21_SCRIPTS  folder of the 7 scripts (default: the repo). (Not
#                 SCRIPTS: the login profile on pacbio01 sets that name.)
# Needs:  perl and BioPerl (Bio::SeqIO). Without BioPerl each script is
#         SKIPPED. The exit code is 1 when a check FAILS.
# On pacbio01 run it with:  bash -lc 'bash tests/test_issue21_fasta_tools.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.2: section 9, N50,
#   N90 and -x of fastastats.pl on tiny data, values by hand (#32)
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1: section 8, the
#   subfolder, absolute path, -o, 0 and past-the-end cases (#33)
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.0 (#21)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE21_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
data="$here/data"
exp="$data/issue21_expected"
stand_ins="$here/lib"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue21_test.XXXXXX")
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
lower() { tr '[:upper:]' '[:lower:]' < "$1"; }

tools=(fasta2merge.pl fastaCleanHeader.pl fastaConsensusFilter.pl fastaSplit.pl
       fastabreak.pl fastarotate.pl fastastats.pl)
if ! perl -MBio::SeqIO -e 1 2> /dev/null; then
  for t in "${tools[@]}"; do sk "$t (BioPerl, Bio::SeqIO, is missing)"; done
  echo "pass: $pass  fail: $fail  skip: $skip"
  exit 0
fi

# run <dir> <input> <script> <args...>: copy the input into a new folder, run
# the script there; stdout goes to out.txt, stderr to err.txt, the exit code
# to rc.txt
run() {
  local d="$work/$1" in=$2 s=$3; shift 3
  mkdir -p "$d"; cp "$data/$in" "$d/"
  (cd "$d" && perl -I "$stand_ins" "$scripts/$s" "$@" > out.txt 2> err.txt; echo $? > rc.txt)
}
rc_is() { # name dir code
  local rc; rc=$(cat "$2/rc.txt" 2> /dev/null)
  if [ "$rc" = "$3" ]; then ok "$1: exit code $3"
  else ko "$1: exit code ${rc:-none}, expected $3"; sed 's/^/     /' "$2/err.txt" | head -5; fi
}

# 1. fasta2merge.pl: all records become one record -----------------------------
run merge issue21_multi.fa fasta2merge.pl -i issue21_multi.fa
rc_is "fasta2merge.pl" "$work/merge" 0
same "fasta2merge.pl: merged record" "$exp/fasta2merge_merged.fa" "$work/merge/merged-issue21_multi.fa"
same "fasta2merge.pl: '# adding' lines" "$exp/fasta2merge_stdout.txt" "$work/merge/out.txt"

# 2. fastabreak.pl: cut the first record at 12 ----------------------------------
run brk issue21_circ.fa fastabreak.pl -i issue21_circ.fa -b 12
rc_is "fastabreak.pl -b 12" "$work/brk" 0
same "fastabreak.pl -b 12: two records" "$exp/fastabreak_12.fa" "$work/brk/issue21_circ_break-12.fa"
run brk_end issue21_circ.fa fastabreak.pl -i issue21_circ.fa -b 99
rc=$(cat "$work/brk_end/rc.txt")
if [ "$rc" -ne 0 ] && grep -q 'break is further than the sequence end' "$work/brk_end/err.txt"; then
  ok "fastabreak.pl -b 99 (past the end): stops with an error"
else
  ko "fastabreak.pl -b 99 (past the end): exit code $rc and no 'break is further' error"
fi

# 3. fastarotate.pl: the new sequence starts after position 12 ------------------
run rotate issue21_circ.fa fastarotate.pl -i issue21_circ.fa -b 12
rc_is "fastarotate.pl -b 12" "$work/rotate" 0
same "fastarotate.pl -b 12: rotated record" "$exp/fastarotate_12.fa" "$work/rotate/issue21_circ_rotate-12.fa"

# 4. fastaConsensusFilter.pl: keep the records with >= 50 % upper case ---------
# k0, k50, k90, k100: the first 0, 20, 36, 40 of 40 bases are upper case
d="$work/cons"; mkdir -p "$d"
perl -e 'for (["k0",0],["k50",20],["k90",36],["k100",40]) { my ($n,$u) = @$_;
  my $s = "acgt" x 10; substr($s, 0, $u) = uc substr($s, 0, $u); print ">$n\n$s\n" }' > "$d/cons.fa"
(cd "$d" && perl "$scripts/fastaConsensusFilter.pl" -i cons.fa -m 50 > out.txt 2> err.txt; echo $? > rc.txt)
rc_is "fastaConsensusFilter.pl -m 50" "$d" 0
for f in cons_gt50pc.fa cons_gt50pc_bad.fa; do
  if [ -f "$d/$f" ]; then lower "$d/$f" > "$d/lc_$f"; fi
  same "fastaConsensusFilter.pl -m 50: $f" "$exp/fastaConsensusFilter_lc_$f" "$d/lc_$f"
done
# the records keep their upper case: k100 is all upper case in the output
if grep -qx 'ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT' "$d/cons_gt50pc.fa" 2> /dev/null; then
  ok "fastaConsensusFilter.pl: the output keeps the upper case"
else
  ko "fastaConsensusFilter.pl: the output does not keep the upper case"
fi

# 5. fastaCleanHeader.pl: spaces in the names become a delimiter --------------
run clean issue21_multi.fa fastaCleanHeader.pl -i issue21_multi.fa
rc_is "fastaCleanHeader.pl" "$work/clean" 0
same "fastaCleanHeader.pl: output" "$exp/fastaCleanHeader_default.fa" "$work/clean/issue21_multi_cleaned.fa"
same "fastaCleanHeader.pl: '=>' lines" "$exp/fastaCleanHeader_default_stderr.txt" "$work/clean/err.txt"
run clean_c issue21_multi.fa fastaCleanHeader.pl -i issue21_multi.fa -c -o c_only
same "fastaCleanHeader.pl -c -o: output" "$exp/fastaCleanHeader_c.fa" "$work/clean_c/c_only.fa"
run clean_sd issue21_multi.fa fastaCleanHeader.pl -i issue21_multi.fa -s ' contig' -d _ -o s_d
same "fastaCleanHeader.pl -s ' contig' -d _: output" "$exp/fastaCleanHeader_s_d.fa" "$work/clean_sd/s_d.fa"

# 6. fastaSplit.pl: 2 records in each file ----------------------------------------
run split issue21_multi.fa fastaSplit.pl issue21_multi.fa part 2
rc_is "fastaSplit.pl 2" "$work/split" 0
(cd "$work/split" && ls part_*.fasta > files.txt 2> /dev/null)
same "fastaSplit.pl 2: file names" "$exp/fastaSplit_files.txt" "$work/split/files.txt"
for f in part_01.fasta part_02.fasta; do
  same "fastaSplit.pl 2: $f" "$exp/fastaSplit_$f" "$work/split/$f"
done
same "fastaSplit.pl 2: stdout" "$exp/fastaSplit_stdout.txt" "$work/split/out.txt"

# 7. fastastats.pl: the report, without and with -m ------------------------------
# lengths 1200, 500 (with 20 n) and 300
d="$work/stats"; mkdir -p "$d"
perl -e 'my %s = (s1 => "acgt" x 300, s2 => ("acgt" x 120) . ("n" x 20), s3 => "ggcc" x 75);
  for (sort keys %s) { print ">$_\n"; print "$1\n" while $s{$_} =~ /(.{1,60})/g }' > "$d/long.fa"
# line 1 has the date and line 2 the file name; the "maximum length" line is checked in section 9 (#32)
report() { [ -f "$1" ] && tail -n +3 "$1" | grep -v '^# maximum length'; }
(cd "$d" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i long.fa > out.txt 2> err.txt; echo $? > rc.txt)
rc_is "fastastats.pl" "$d" 0
report "$d/long_stats.txt" > "$d/report.txt"
same "fastastats.pl: report" "$exp/fastastats_report.txt" "$d/report.txt"
# -m 0.4: records of 0.4 kb and longer (the 300 bp record goes)
(cd "$d" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i long.fa -m 0.4 > out_m.txt 2> err_m.txt)
report "$d/long_stats.txt" > "$d/report_m.txt"
same "fastastats.pl -m 0.4: report" "$exp/fastastats_report_m0.4.txt" "$d/report_m.txt"

# 8. input in a subfolder, input with an absolute path, -o, -b 0 / -m 0 (issue #33) --
# The output must be next to the input, with the input folder in the path one time.
mkdir -p "$work/p33/sub"
cp "$data/issue21_multi.fa" "$data/issue21_circ.fa" "$work/p33/sub/"
# cons.fa from section 4
cp "$work/cons/cons.fa" "$work/p33/sub/"
p33="$work/p33"
# runp <script> <args...>: run in $p33 (stdout to out33.txt, stderr to err33.txt)
runp() { local s=$1; shift; (cd "$p33" && perl "$scripts/$s" "$@" > out33.txt 2> err33.txt; echo $? > rc33.txt); }
rcp() { # name code
  local rc; rc=$(cat "$p33/rc33.txt" 2> /dev/null)
  if [ "$rc" = "$2" ]; then ok "$1: exit code $2"
  else ko "$1: exit code ${rc:-none}, expected $2"; sed 's/^/     /' "$p33/err33.txt" | head -5; fi
}
none() { # name file: the file must not exist
  if [ ! -e "$2" ]; then ok "$1"; else ko "$1: the file $(basename "$2") exists"; fi
}
cons_lc() { [ -f "$1" ] && lower "$1" > "$1.lc"; echo "$1.lc"; }

# relative path in a subfolder
runp fasta2merge.pl -i sub/issue21_multi.fa
rcp "fasta2merge.pl sub/x.fa" 0
same "fasta2merge.pl sub/x.fa: output next to the input" "$exp/fasta2merge_merged.fa" "$p33/sub/merged-issue21_multi.fa"
runp fastabreak.pl -i sub/issue21_circ.fa -b 12
rcp "fastabreak.pl sub/x.fa" 0
same "fastabreak.pl sub/x.fa: output next to the input" "$exp/fastabreak_12.fa" "$p33/sub/issue21_circ_break-12.fa"
runp fastarotate.pl -i sub/issue21_circ.fa -b 12
rcp "fastarotate.pl sub/x.fa" 0
same "fastarotate.pl sub/x.fa: output next to the input" "$exp/fastarotate_12.fa" "$p33/sub/issue21_circ_rotate-12.fa"
runp fastaConsensusFilter.pl -i sub/cons.fa -m 50
rcp "fastaConsensusFilter.pl sub/x.fa" 0
same "fastaConsensusFilter.pl sub/x.fa: good records" "$exp/fastaConsensusFilter_lc_cons_gt50pc.fa" "$(cons_lc "$p33/sub/cons_gt50pc.fa")"
same "fastaConsensusFilter.pl sub/x.fa: bad records" "$exp/fastaConsensusFilter_lc_cons_gt50pc_bad.fa" "$(cons_lc "$p33/sub/cons_gt50pc_bad.fa")"
none "no output in a doubled folder (sub/sub)" "$p33/sub/sub"
rm -f "$p33"/sub/merged-* "$p33"/sub/*_break-* "$p33"/sub/*_rotate-* "$p33"/sub/*_gt*

# absolute path
runp fasta2merge.pl -i "$p33/sub/issue21_multi.fa"
rcp "fasta2merge.pl absolute path" 0
same "fasta2merge.pl absolute path: output next to the input" "$exp/fasta2merge_merged.fa" "$p33/sub/merged-issue21_multi.fa"
runp fastabreak.pl -i "$p33/sub/issue21_circ.fa" -b 12
rcp "fastabreak.pl absolute path" 0
same "fastabreak.pl absolute path: output next to the input" "$exp/fastabreak_12.fa" "$p33/sub/issue21_circ_break-12.fa"
runp fastarotate.pl -i "$p33/sub/issue21_circ.fa" -b 12
rcp "fastarotate.pl absolute path" 0
same "fastarotate.pl absolute path: output next to the input" "$exp/fastarotate_12.fa" "$p33/sub/issue21_circ_rotate-12.fa"
runp fastaConsensusFilter.pl -i "$p33/sub/cons.fa" -m 50
rcp "fastaConsensusFilter.pl absolute path" 0
same "fastaConsensusFilter.pl absolute path: good records" "$exp/fastaConsensusFilter_lc_cons_gt50pc.fa" "$(cons_lc "$p33/sub/cons_gt50pc.fa")"
same "fastaConsensusFilter.pl absolute path: bad records" "$exp/fastaConsensusFilter_lc_cons_gt50pc_bad.fa" "$(cons_lc "$p33/sub/cons_gt50pc_bad.fa")"
rm -f "$p33"/sub/merged-* "$p33"/sub/*_break-* "$p33"/sub/*_rotate-* "$p33"/sub/*_gt*

# -o is the path as given: the input folder is not added
mkdir -p "$p33/outdir"
runp fasta2merge.pl -i sub/issue21_multi.fa -o outdir/m.fa
same "fasta2merge.pl -o: output at the given path" "$exp/fasta2merge_merged.fa" "$p33/outdir/m.fa"
runp fastabreak.pl -i sub/issue21_circ.fa -b 12 -o outdir/b.fa
same "fastabreak.pl -o: output at the given path" "$exp/fastabreak_12.fa" "$p33/outdir/b.fa"
runp fastarotate.pl -i sub/issue21_circ.fa -b 12 -o outdir/r.fa
same "fastarotate.pl -o: output at the given path" "$exp/fastarotate_12.fa" "$p33/outdir/r.fa"
runp fastaConsensusFilter.pl -i sub/cons.fa -m 50 -o outdir/c.fa
same "fastaConsensusFilter.pl -o: good records at the given path" "$exp/fastaConsensusFilter_lc_cons_gt50pc.fa" "$(cons_lc "$p33/outdir/c.fa")"
same "fastaConsensusFilter.pl -o: bad records at the given path" "$exp/fastaConsensusFilter_lc_cons_gt50pc_bad.fa" "$(cons_lc "$p33/outdir/c_bad.fa")"
none "-o: nothing written in the input folder" "$p33/sub/c.fa"

# the value 0 is accepted
runp fastaConsensusFilter.pl -i sub/cons.fa -m 0
rcp "fastaConsensusFilter.pl -m 0" 0
# every record has at least 0 % upper case: all 4 records are kept, none is bad
if [ "$(grep -c '^>' "$p33/sub/cons_gt0pc.fa" 2> /dev/null)" = 4 ] && [ "$(grep -c '^>' "$p33/sub/cons_gt0pc_bad.fa" 2> /dev/null)" = 0 ]; then
  ok "fastaConsensusFilter.pl -m 0: all 4 records are kept"
else
  ko "fastaConsensusFilter.pl -m 0: expected 4 good records and 0 bad records"
fi
runp fastarotate.pl -i sub/issue21_circ.fa -b 0
rcp "fastarotate.pl -b 0" 0
# a rotation by 0 keeps the sequence (the header gets a "rotated_at_0" note)
# (the output has one line, the input has three: join the lines)
if [ "$(grep -v '^>' "$p33/sub/issue21_circ_rotate-0.fa" 2> /dev/null | tr -d '\n')" = "$(grep -v '^>' "$data/issue21_circ.fa" | tr -d '\n')" ]; then
  ok "fastarotate.pl -b 0: the sequence is unchanged"
else
  ko "fastarotate.pl -b 0: the sequence changed or there is no output"
fi
runp fastabreak.pl -i sub/issue21_circ.fa -b 0
rc=$(cat "$p33/rc33.txt")
if [ "$rc" -ne 0 ] && ! grep -q 'Usage' "$p33/err33.txt" && grep -q 'not inside the sequence' "$p33/err33.txt"; then
  ok "fastabreak.pl -b 0: a range error, not the usage text"
else
  ko "fastabreak.pl -b 0: exit code $rc, expected a range error"
fi
none "fastabreak.pl -b 0: no output file left" "$p33/sub/issue21_circ_break-0.fa"

# a break past the end leaves no output file
runp fastabreak.pl -i sub/issue21_circ.fa -b 99
none "fastabreak.pl -b 99: no output file left" "$p33/sub/issue21_circ_break-99.fa"
runp fastarotate.pl -i sub/issue21_circ.fa -b 99
rc=$(cat "$p33/rc33.txt")
if [ "$rc" -ne 0 ] && grep -q 'break is further than the sequence end' "$p33/err33.txt"; then
  ok "fastarotate.pl -b 99 (past the end): stops with an error"
else
  ko "fastarotate.pl -b 99 (past the end): exit code $rc and no 'break is further' error"
fi
none "fastarotate.pl -b 99: no output file left" "$p33/sub/issue21_circ_rotate-99.fa"

# 9. fastastats.pl: N50, N90 and -x on tiny data, values by hand (issue #32) ----
# issue32_nxx.fa has records of 8, 6, 4 and 2 bp (total 20); -m 0 keeps all.
#   N50: half is 10; 8 is not enough, 8+6=14 is: N50 = 6 bp in 2 records; 6/20 = 300.000
#   N90: 18;         8+6+4=18 is enough:          N90 = 4 bp in 3 records; 4/20 = 200.000
# -x 0.006 keeps records up to 6 bp (6, 4, 2; total 12; the 8 bp record goes):
#   N50: 6;     6 is enough:     N50 = 6 bp in 1 record;  6/12 = 500.000
#   N90: 10.8;  6+4+2=12 needed: N90 = 2 bp in 3 records; 2/12 = 166.667
# The old code filtered on the N count (0 here), so -x kept all 4 records.
d="$work/nxx"; mkdir -p "$d"; cp "$data/issue32_nxx.fa" "$d/"
(cd "$d" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i issue32_nxx.fa -m 0 > out.txt 2> err.txt; echo $? > rc.txt)
rc_is "fastastats.pl N50/N90" "$d" 0
want() { # name file text: the report must have this line
  if [ -f "$2" ] && [ "$(grep -cxF -- "$3" "$2")" -ge 1 ]; then ok "$1"
  else ko "$1: no line '$3'"; fi
}
r="$d/issue32_nxx_stats.txt"
# the report has two N50 lines: the first is for all records, the last for the filtered set
nxx() { [ -f "$r" ] && grep -F -- "$1" "$r" | sed -n "$2p"; }
for part in 1 2; do # both parts are the same without -x
  [ "$(nxx 'molecules-length-N50' $part)" = "# molecules-length-N50 [kb]: 0.006 (2 records)" ] \
    && ok "fastastats.pl N50 part $part: 0.006 kb, 2 records" || ko "fastastats.pl N50 part $part: not 0.006 kb (2 records)"
  [ "$(nxx 'molecules-length-N90' $part)" = "# molecules-length-N90 [kb]: 0.004 (3 records)" ] \
    && ok "fastastats.pl N90 part $part: 0.004 kb, 3 records" || ko "fastastats.pl N90 part $part: not 0.004 kb (3 records)"
done
want "fastastats.pl N50/genome length" "$r" "# N50/genome length: 300.000"
want "fastastats.pl N90/genome length" "$r" "# N90/genome length: 200.000"
(cd "$d" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i issue32_nxx.fa -m 0 -x 0.006 > out_x.txt 2> err_x.txt)
want "fastastats.pl -x: the maximum is printed as given (kb)" "$r" "# maximum length [kb]: 0.006"
want "fastastats.pl -x: the 8 bp record goes" "$r" "# Filtered-bases: 12"
[ "$(grep -c '^# Molecule count: 3$' "$r")" -eq 1 ] \
  && ok "fastastats.pl -x: 3 records stay" || ko "fastastats.pl -x: not 3 records in the filtered set"
[ "$(nxx 'molecules-length-N50' 2)" = "# molecules-length-N50 [kb]: 0.006 (1 records)" ] \
  && ok "fastastats.pl -x: N50 of the filtered set is 0.006 kb, 1 record" || ko "fastastats.pl -x: N50 of the filtered set is wrong"
[ "$(nxx 'molecules-length-N90' 2)" = "# molecules-length-N90 [kb]: 0.002 (3 records)" ] \
  && ok "fastastats.pl -x: N90 of the filtered set is 0.002 kb, 3 records" || ko "fastastats.pl -x: N90 of the filtered set is wrong"
want "fastastats.pl -x: N90/filtered length" "$r" "# N90/genome length: 166.667"

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
