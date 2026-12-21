#!/usr/bin/env bash
# test_issue12_three_arg_open.sh
# Checks the fix of issue #12: four Perl scripts use the three-argument (or
# list) form of open, so no shell reads a file name.
#   filtermappings.pl, joinFastqPair.pl, fastastats.pl, vcf2binary.pl
#
# Part 1 runs perlcritic with the flags of the live Bot'Thom scan (the three
# policies, every severity, no profile, --force). It must find no place.
# perlcritic runs on this computer when it is installed; else in a throwaway
# container of the Bot'Thom image (docker run --rm, no network), here or
# over ssh on BOTTHOM_SSH.
# Part 2 runs each script on input whose file name holds ';touch PWNED_x;'.
# No PWNED file may appear, and the output must be the same as the output of
# the old code. The expected files in tests/data/issue12_expected/ come from
# the old code, run on pacbio01 on 2026-12-21 (safe input only).
# joinFastqPair.pl and fastastats.pl always load the test stand-ins of
# tests/lib/ (FASTX::Reader, Statistics::Descriptive), so the output does not
# depend on the installed modules.
#
# Usage:  bash tests/test_issue12_three_arg_open.sh
#   ISSUE12_SCRIPTS  folder of the 4 scripts (default: the repo); point it
#                 at a copy of the old code to see the test fail. (Not
#                 SCRIPTS: the login profile on pacbio01 sets that name.)
#   BOTTHOM_SSH   ssh name of the Bot'Thom host (default: r730)
#   BOTTHOM_IMAGE Bot'Thom image                 (default: botthom:latest)
# Needs:  perl, gzip, unzip; samtools for filtermappings.pl; BioPerl
#         (Bio::SeqIO) for fastastats.pl. A part whose tool is missing is
#         SKIPPED. The exit code is 1 when a part FAILS.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-21 v1.0 (#12)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE12_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
data="$here/data"
exp="$data/issue12_expected"
stand_ins="$here/lib"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue12_test.XXXXXX")
trap 'chmod -R u+w "$work"; rm -rf "$work"' EXIT

pass=0; fail=0; skip=0
ok()   { echo "PASS $1"; pass=$((pass+1)); }
ko()   { echo "FAIL $1"; fail=$((fail+1)); }
sk()   { echo "SKIP $1"; skip=$((skip+1)); }
same() { # name expected actual
  if [ -f "$3" ] && cmp -s "$2" "$3"; then ok "$1"
  else ko "$1"; [ -f "$3" ] && diff "$2" "$3" | head -5; fi
}
no_pwned() { # name dir: a hostile file name creates a file PWNED_* when a shell reads it
  if compgen -G "$2/PWNED*" > /dev/null; then ko "$1: a command from the file name ran"
  else ok "$1: no command from the file name ran"; fi
}
has_perl() { perl -M"$1" -e 1 2> /dev/null; }

files=(filtermappings.pl joinFastqPair.pl fastastats.pl vcf2binary.pl)

# 1. perlcritic, as the live Bot'Thom scan runs it --------------------------
policies='\bBuiltinFunctions::ProhibitStringyEval\b|\bInputOutput::ProhibitBacktickOperators\b|\bInputOutput::ProhibitTwoArgOpen\b'
pc_args=(--noprofile --quiet --force --severity 1 --only --include "$policies" --verbose '%f:%l:%c:%s:%p\n')
image=${BOTTHOM_IMAGE:-botthom:latest}
host=${BOTTHOM_SSH:-r730}
pc_out="$work/perlcritic.txt"
pc_rc=
if command -v perlcritic > /dev/null; then
  (cd "$scripts" && perlcritic "${pc_args[@]}" -- "${files[@]}") > "$pc_out" 2>&1; pc_rc=$?
  where="perlcritic on this computer"
else
  # The command for the container. printf %q quotes each argument for sh.
  inner="mkdir -p /tmp/s && cd /tmp/s && tar xf - && perlcritic$(printf ' %q' "${pc_args[@]}" -- "${files[@]}")"
  tarball() { (cd "$scripts" && COPYFILE_DISABLE=1 tar --no-xattrs -cf - "${files[@]}"); }
  if docker image inspect "$image" > /dev/null 2>&1; then
    tarball | docker run --rm -i --network none --entrypoint sh "$image" -c "$inner" > "$pc_out" 2>&1
    pc_rc=$?; where="the $image container here"
  else
    # shellcheck disable=SC2029  # $image and $inner expand here, on purpose
    tarball | ssh -o BatchMode=yes "$host" "docker run --rm -i --network none --entrypoint sh $image -c $(printf '%q' "$inner")" > "$pc_out" 2>&1
    pc_rc=$?; where="the $image container on $host"
  fi
fi
case "$pc_rc" in
  0) ok "perlcritic finds no place in the 4 scripts ($where)" ;;
  2) ko "perlcritic finds places ($where):"; sed 's/^/     /' "$pc_out" ;;
  *) sk "perlcritic did not run ($where, exit $pc_rc)"; sed 's/^/     /' "$pc_out" | head -5 ;;
esac

# 2. vcf2binary.pl: plain, gzip and zip input --------------------------------
for form in vcf vcf.gz vcf.zip; do
  d="$work/vcf_$form"; mkdir -p "$d"
  in="v;touch PWNED_v;.$form"
  case "$form" in
    vcf)     cp "$data/issue12.vcf" "$d/$in" ;;
    vcf.gz)  gzip -c "$data/issue12.vcf" > "$d/$in" ;;
    vcf.zip) perl -MIO::Compress::Zip=zip -e 'zip $ARGV[0] => $ARGV[1], Name => "issue12.vcf" or die' \
               "$data/issue12.vcf" "$d/$in" ;;
  esac
  # basename() takes off .vcf and .vcf.gz, not .vcf.zip
  case "$form" in vcf.zip) stem="$in" ;; *) stem="v;touch PWNED_v;" ;; esac
  (cd "$d" && perl "$scripts/vcf2binary.pl" -i "$in" > /dev/null 2> err.txt)
  same "vcf2binary.pl .$form: full table" "$exp/issue12_ge1_le2_full_binary.txt" "$d/${stem}_ge1_le2_full_binary.txt"
  no_pwned "vcf2binary.pl .$form" "$d"
done
d="$work/vcf_b"; mkdir -p "$d"; in="v;touch PWNED_v;.vcf"
cp "$data/issue12.vcf" "$d/$in"
(cd "$d" && perl "$scripts/vcf2binary.pl" -i "$in" -b > /dev/null 2> err.txt)
same "vcf2binary.pl -b: binary matrix" "$exp/issue12_ge1_le2_binary.txt" "$d/v;touch PWNED_v;_ge1_le2_binary.txt"

# 3. filtermappings.pl ---------------------------------------------------------
if command -v samtools > /dev/null; then
  d="$work/filter"; mkdir -p "$d"; in="s;touch PWNED_f;.sam"
  cp "$data/issue12.sam" "$d/$in"
  # samtools adds an @PG line with its version and command line: not compared
  (cd "$d" && perl "$scripts/filtermappings.pl" "$in" chr1 2> err.txt | grep -v '^@PG' > out.sam)
  same "filtermappings.pl: pairs on chr1" "$exp/filtermappings_chr1.sam" "$d/out.sam"
  no_pwned "filtermappings.pl" "$d"
else
  sk "filtermappings.pl (samtools is missing)"
fi

# 4. joinFastqPair.pl (test stand-in for FASTX::Reader) ------------------------
d="$work/join"; mkdir -p "$d"; in="r;touch PWNED_j;1.fastq"
cp "$data/issue12_R1.fastq" "$d/$in"; cp "$data/issue12_R2.fastq" "$d/r2.fastq"
(cd "$d" && perl -I "$stand_ins" "$scripts/joinFastqPair.pl" -i "$in" -j r2.fastq 2> err.txt)
gz="$d/merged-r;touch PWNED_j;1.fq.gz"
if [ -f "$gz" ] && gzip -t "$gz" 2> /dev/null; then
  gzip -dc "$gz" > "$d/merged.fq"; same "joinFastqPair.pl: joined reads" "$exp/joinFastqPair_merged.fq" "$d/merged.fq"
else
  ko "joinFastqPair.pl: no valid gzip file $gz"
fi
no_pwned "joinFastqPair.pl" "$d"

# 5. fastastats.pl (BioPerl; test stand-in for Statistics::Descriptive) --------
if has_perl Bio::SeqIO; then
  d="$work/stats"; mkdir -p "$d"; in="f;touch PWNED_s;.fa"
  cp "$data/issue12.fa" "$d/$in"
  (cd "$d" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i "$in" > /dev/null 2> err.txt)
  rep="$d/f;touch PWNED_s;_stats.txt"
  if [ -f "$rep" ]; then tail -n +3 "$rep" > "$d/tail.txt"; else : > "$d/tail.txt"; fi
  same "fastastats.pl: report" "$exp/fastastats_report_tail.txt" "$d/tail.txt"
  no_pwned "fastastats.pl" "$d"
  if [ "$(id -u)" -eq 0 ]; then
    sk "fastastats.pl: folder that cannot be written (root can write every folder)"
  else
    ro="$work/stats_ro"; mkdir -p "$ro"; cp "$data/issue12.fa" "$ro/in.fa"; chmod 555 "$ro"
    (cd "$work" && perl -I "$stand_ins" "$scripts/fastastats.pl" -i "$ro/in.fa" > /dev/null 2> "$work/ro_err.txt")
    rc=$?
    if [ "$rc" -ne 0 ] && grep -q 'cannot write' "$work/ro_err.txt"; then
      ok "fastastats.pl: stops with an error when it cannot write the report"
    else
      ko "fastastats.pl: exit $rc and no 'cannot write' error for a folder that cannot be written"
    fi
  fi
else
  sk "fastastats.pl (BioPerl, Bio::SeqIO, is missing)"
fi

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
