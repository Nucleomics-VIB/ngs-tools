#!/usr/bin/env bash
# test_issue22_circ_tools.sh
# Level 3 test (issue #22): the circular genome Perl tools run on small data,
# and the output must equal the expected files in tests/data/issue22_expected/.
#   circ-perm.pl, addflancs2circ.pl
#
# The expected files were computed by hand from tests/data/issue22_one.fa
# (30 bp), issue22_two.fa and issue22_flank_two.fa (25 bp and 42 bp), and the
# code gives the same output on pacbio01 (BioPerl 1.6.924).
#
# Issue #35: circ-perm.pl computes the end position for each record. Checks 10
# to 13 turn two records of different lengths (25 bp and 8 bp, both orders) and
# use -id alone.
#
# Test data is lower case: the commit hook reads upper case DNA as keys.
#
# Usage:  bash tests/test_issue22_circ_tools.sh
#   ISSUE22_SCRIPTS  folder of the 2 scripts (default: the repo). (Not
#                 SCRIPTS: the login profile on pacbio01 sets that name.)
# Needs:  perl and BioPerl (Bio::SeqIO). Without BioPerl each script is
#         SKIPPED. The exit code is 1 when a check FAILS.
# On pacbio01 run it with:  bash -lc 'bash tests/test_issue22_circ_tools.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.2 (#22, #36, #35)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE22_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
data="$here/data"
exp="$data/issue22_expected"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue22_test.XXXXXX")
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

tools=(circ-perm.pl addflancs2circ.pl)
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
  (cd "$d" && perl "$scripts/$s" "$@" > out.txt 2> err.txt; echo $? > rc.txt)
}
rc_is() { # name dir code
  local rc; rc=$(cat "$2/rc.txt" 2> /dev/null)
  if [ "$rc" = "$3" ]; then ok "$1: exit code $3"
  else ko "$1: exit code ${rc:-none}, expected $3"; sed 's/^/     /' "$2/err.txt" | head -5; fi
}

# 1. circ-perm.pl: the new sequence starts after position 12 -------------------
run cp12 issue22_one.fa circ-perm.pl -in issue22_one.fa -out cp.fa -split 12
rc_is "circ-perm.pl -split 12" "$work/cp12" 0
same "circ-perm.pl -split 12: turned record" "$exp/circperm_12.fa" "$work/cp12/cp.fa"

# 2. -rev: the reverse complement of the turned record, id ends in .rc
run cprev issue22_one.fa circ-perm.pl -in issue22_one.fa -out cp.fa -split 12 -rev
rc_is "circ-perm.pl -split 12 -rev" "$work/cprev" 0
same "circ-perm.pl -split 12 -rev: reverse complement" "$exp/circperm_12_rev.fa" "$work/cprev/cp.fa"

# 3. -max 20: the bases after position 20 go
run cpmax issue22_one.fa circ-perm.pl -in issue22_one.fa -out cp.fa -split 12 -max 20
rc_is "circ-perm.pl -split 12 -max 20" "$work/cpmax" 0
same "circ-perm.pl -split 12 -max 20: 20 bases" "$exp/circperm_12_max20.fa" "$work/cpmax/cp.fa"

# 4. the input file as the last argument, with no -in
run cplast issue22_one.fa circ-perm.pl -out cp.fa -split 4 issue22_one.fa
rc_is "circ-perm.pl -split 4 <input>" "$work/cplast" 0
same "circ-perm.pl -split 4 <input>: turned record" "$exp/circperm_4_last_arg.fa" "$work/cplast/cp.fa"

# 5. -reg and -pre: only c2 is turned and gets the prefix; c1 stays as it is
run cpreg issue22_two.fa circ-perm.pl -in issue22_two.fa -out cp.fa -split 3 -reg '^c2$' -pre p_
rc_is "circ-perm.pl -reg '^c2\$' -pre p_" "$work/cpreg" 0
same "circ-perm.pl -reg '^c2\$' -pre p_: c1 kept, c2 turned" "$exp/circperm_two_reg_c2.fa" "$work/cpreg/cp.fa"

# 6. no -split: the usage text, an exit code that is not 0, and no output file
run cpusage issue22_one.fa circ-perm.pl -in issue22_one.fa -out cp.fa
rc=$(cat "$work/cpusage/rc.txt")
if [ "$rc" -ne 0 ] && grep -q '^circ-perm.pl -in inFile -out outFile -split' "$work/cpusage/err.txt" \
   && [ ! -e "$work/cpusage/cp.fa" ]; then
  ok "circ-perm.pl with no -split: usage text, exit code $rc, no output file"
else
  ko "circ-perm.pl with no -split: exit code $rc, usage text or output file not as expected"
fi

# 7. addflancs2circ.pl -flank 5: flank + sequence + flank (#36: 5 front bases)
run af5 issue22_one.fa addflancs2circ.pl -in issue22_one.fa -out af5.fa -flank 5
rc_is "addflancs2circ.pl -flank 5" "$work/af5" 0
same "addflancs2circ.pl -flank 5: record with flanks" "$exp/addflancs_5.fa" "$work/af5/af5.fa"
same "addflancs2circ.pl -flank 5: stdout line" "$exp/addflancs_5_stdout.txt" "$work/af5/out.txt"

# 8. -flank 100 on 30 bp: the flank becomes half the length, 15
run af100 issue22_one.fa addflancs2circ.pl -in issue22_one.fa -out af.fa -flank 100
rc_is "addflancs2circ.pl -flank 100" "$work/af100" 0
same "addflancs2circ.pl -flank 100: 15 bp flanks" "$exp/addflancs_100.fa" "$work/af100/af.fa"

# 9. two records, the short one (25 bp, odd length) first, -flank 20: the first
#    flank is 12 (half of 25, a whole number), the second record is 42 bp and
#    keeps the flank 20. A flank that leaks from record 1 to record 2 gives 12.
run aftwo issue22_flank_two.fa addflancs2circ.pl -in issue22_flank_two.fa -out aftwo.fa -flank 20
rc_is "addflancs2circ.pl -flank 20, two records" "$work/aftwo" 0
same "addflancs2circ.pl -flank 20, two records: 12 and 20 bp flanks" "$exp/addflancs_two_20.fa" "$work/aftwo/aftwo.fa"
# both flanks have the length that the new id names (the id says N, the
# record is the sequence length plus 2 * N)
len_ok=1
for want in "s1 25 12" "s2 42 20"; do
  read -r rid rlen rfl <<< "$want"
  got=$(awk -v id="$rid" '/^>/{on=(index($0,">" id ".with-")==1); next} on{n+=length($0)} END{print n+0}' "$work/aftwo/aftwo.fa")
  [ "$got" -eq $(( rlen + 2 * rfl )) ] || { len_ok=0; echo "     $rid: $got bases, expected $(( rlen + 2 * rfl ))"; }
done
if [ "$len_ok" = 1 ] && grep -q '^>s1.with-12bps-flanks$' "$work/aftwo/aftwo.fa" \
   && grep -q '^>s2.with-20bps-flanks$' "$work/aftwo/aftwo.fa"; then
  ok "addflancs2circ.pl: each record is its length plus 2 flanks of the length in its id"
else
  ko "addflancs2circ.pl: a flank does not have the length that its id names"
fi

# 10. two records, short (8 bp) then long (25 bp): both are turned (#35: the
#     end of record 1 was used for record 2, so the long record lost bases)
run cpsl issue35_short_long.fa circ-perm.pl -in issue35_short_long.fa -out cp.fa -split 4
rc_is "circ-perm.pl -split 4, short then long" "$work/cpsl" 0
same "circ-perm.pl -split 4, short then long: both records turned" "$exp/circperm_short_long_4.fa" "$work/cpsl/cp.fa"
[ ! -s "$work/cpsl/err.txt" ] && ok "circ-perm.pl short then long: no message on stderr" \
  || { ko "circ-perm.pl short then long: message on stderr"; sed 's/^/     /' "$work/cpsl/err.txt" | head -5; }

# 11. two records, long (25 bp) then short (8 bp): no error on the short record
run cpls issue35_long_short.fa circ-perm.pl -in issue35_long_short.fa -out cp.fa -split 4
rc_is "circ-perm.pl -split 4, long then short" "$work/cpls" 0
same "circ-perm.pl -split 4, long then short: both records turned" "$exp/circperm_long_short_4.fa" "$work/cpls/cp.fa"
[ ! -s "$work/cpls/err.txt" ] && ok "circ-perm.pl long then short: no message on stderr" \
  || { ko "circ-perm.pl long then short: message on stderr"; sed 's/^/     /' "$work/cpls/err.txt" | head -5; }

# 12. -max 20 with two records: the 8 bp record is cut to its length (warning
#     on stderr), the 25 bp record is cut to 20
run cpmax2 issue35_short_long.fa circ-perm.pl -in issue35_short_long.fa -out cp.fa -split 4 -max 20
rc_is "circ-perm.pl -split 4 -max 20, two records" "$work/cpmax2" 0
same "circ-perm.pl -split 4 -max 20, two records: own end for each" "$exp/circperm_short_long_4_max20.fa" "$work/cpmax2/cp.fa"
if grep -q 'larger than record s1' "$work/cpmax2/err.txt"; then
  ok "circ-perm.pl -max larger than a record: warning on stderr"
else
  ko "circ-perm.pl -max larger than a record: no warning on stderr"
fi

# 13. -id alone: only c2 is turned (no -reg, so c1 must stay as it is)
run cpid issue22_two.fa circ-perm.pl -in issue22_two.fa -out cp.fa -split 3 -id c2
rc_is "circ-perm.pl -split 3 -id c2" "$work/cpid" 0
same "circ-perm.pl -split 3 -id c2: c1 kept, c2 turned" "$exp/circperm_two_id_c2.fa" "$work/cpid/cp.fa"

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
