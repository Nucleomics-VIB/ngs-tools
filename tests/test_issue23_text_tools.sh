#!/usr/bin/env bash
# test_issue23_text_tools.sh
# Level 3 test (issue #23): the small text shell tools run on small data, and
# the output must equal the expected files in tests/data/issue23_expected/.
#   tsv2md.sh, revcomp_sequence.sh, splitreads.sh, fastqsplit.sh
#
# The expected files were written by hand from tests/data/issue23_table.tsv
# and tests/data/issue23_reads.fq. The current code gives the same output on
# the Mac and on pacbio01, 2026-12-23.
#
# What each part needs, else it is SKIPPED:
#   revcomp_sequence.sh  bash 4 or newer (declare -A, ${x^^}) and rev. The
#                        bash 3.2 case needs /bin/bash older than 4 (the Mac).
#   splitreads.sh        pigz, GNU split (on the Mac: gsplit) and a zcat that
#                        reads .gz (the Mac zcat reads only .Z: the test puts
#                        a zcat that runs "gzip -dc" first on PATH)
#   fastqsplit.sh        nothing: when the conda env fastqsplitter is missing,
#                        a stand-in fastqsplitter writes the arguments it gets,
#                        and the test checks the command that the script makes.
#                        When the env exists, the real tool runs, and the test
#                        checks that the chunks hold all the reads.
#
# Test data is lower case: the commit hook reads upper case DNA as keys.
# revcomp_sequence.sh prints upper case DNA: the test changes the sequences of
# its output to lower case before the compare, and checks the case apart.
#
# Usage:  bash tests/test_issue23_text_tools.sh
#   ISSUE23_SCRIPTS  folder of the 4 scripts (default: the repo). (Not
#                 SCRIPTS: the login profile on pacbio01 sets that name.)
# Needs:  bash and gzip. The exit code is 1 when a check FAILS.
# On pacbio01 run it with:  bash -lc 'bash tests/test_issue23_text_tools.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.2 (#23, #39, #38)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
scripts=${ISSUE23_SCRIPTS:-$repo}
scripts=$(cd "$scripts" && pwd)
data="$here/data"
exp="$data/issue23_expected"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue23_test.XXXXXX")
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
# $work/<dir>; stdin is the file IN (default /dev/null), stdout goes to
# out.txt, stderr to err.txt, the exit code to rc.txt
run() {
  local d="$work/$1" s=$2; shift 2
  mkdir -p "$d"
  (cd "$d" && bash "$scripts/$s" "$@" < "${IN:-/dev/null}" > out.txt 2> err.txt; echo $? > rc.txt)
}
rc_is() { # name dir code
  local rc; rc=$(cat "$2/rc.txt" 2> /dev/null)
  if [ "$rc" = "$3" ]; then ok "$1: exit code $3"
  else ko "$1: exit code ${rc:-none}, expected $3"; sed 's/^/     /' "$2/err.txt" | head -5; fi
}

# 1. tsv2md.sh ------------------------------------------------------------------
# 1a. -H: the first line is the header
run tsvh tsv2md.sh -H "$data/issue23_table.tsv"
rc_is "tsv2md.sh -H <file>" "$work/tsvh" 0
same "tsv2md.sh -H <file>: table with header" "$exp/tsv2md_header.md" "$work/tsvh/out.txt"

# 1b. no -H, from stdin: an empty header, then all lines as data
tail -n +2 "$data/issue23_table.tsv" > "$work/body.tsv"
IN="$work/body.tsv" run tsvin tsv2md.sh
rc_is "tsv2md.sh < stdin" "$work/tsvin" 0
same "tsv2md.sh < stdin: empty header, 2 data lines" "$exp/tsv2md_no_header.md" "$work/tsvin/out.txt"

# 1c. an empty field stays an empty cell
printf 'r1\t\t0.5\n' > "$work/empty.tsv"
run tsvempty tsv2md.sh "$work/empty.tsv"
rc_is "tsv2md.sh, empty field" "$work/tsvempty" 0
same "tsv2md.sh, empty field: empty cell" "$exp/tsv2md_empty_field.md" "$work/tsvempty/out.txt"

# 2. revcomp_sequence.sh --------------------------------------------------------
# lc_seq <file>: the sequences of the 3 sequence lines in lower case
lc_seq() { awk 'BEGIN { FS = OFS = ": " } /^(Original|Reverse)/ { $2 = tolower($2) } { print }' "$1"; }
# seq_upper <file>: the 3 sequence lines are there, with no lower case letter
seq_upper() {
  awk -F': ' '/^(Original|Reverse)/ { n++; if ($2 ~ /[a-z]/ || $2 == "") bad = 1 }
              END { exit (n == 3 && !bad) ? 0 : 1 }' "$1"
}
if ! bash -c '[ "${BASH_VERSINFO[0]}" -ge 4 ]'; then
  sk "revcomp_sequence.sh (needs bash 4 or newer; bash is $(bash -c 'echo $BASH_VERSION'))"
elif ! has rev; then
  sk "revcomp_sequence.sh (rev is missing)"
else
  # 2a. IUPAC codes: complement R/Y, W stays W, and the IUPAC note
  run rciupac revcomp_sequence.sh cgaccwgcggarggatcatta
  rc_is "revcomp_sequence.sh <IUPAC sequence>" "$work/rciupac" 0
  lc_seq "$work/rciupac/out.txt" > "$work/rciupac/out_lc.txt"
  same "revcomp_sequence.sh <IUPAC sequence>: 3 sequences and the note" "$exp/revcomp_iupac.txt" "$work/rciupac/out_lc.txt"
  if seq_upper "$work/rciupac/out.txt"; then ok "revcomp_sequence.sh <IUPAC sequence>: sequences in upper case"
  else ko "revcomp_sequence.sh <IUPAC sequence>: sequences not in upper case"; fi

  # 2b. spaces at the ends go, a space inside becomes "-", u becomes T
  run rcclean revcomp_sequence.sh " acgu tt "
  rc_is "revcomp_sequence.sh ' acgu tt '" "$work/rcclean" 0
  lc_seq "$work/rcclean/out.txt" > "$work/rcclean/out_lc.txt"
  same "revcomp_sequence.sh ' acgu tt ': cleaned sequence and the note" "$exp/revcomp_cleaned.txt" "$work/rcclean/out_lc.txt"

  # 2c. no argument: the usage text and exit code 1
  run rcnone revcomp_sequence.sh
  rc_is "revcomp_sequence.sh with no argument" "$work/rcnone" 1
  if grep -q '^Usage: .*revcomp_sequence.sh <DNA_sequence>' "$work/rcnone/out.txt"; then
    ok "revcomp_sequence.sh with no argument: usage text"
  else ko "revcomp_sequence.sh with no argument: no usage text"; fi
fi

# 2b. bash 3.2 (issue #39): the script stops with a message and exit code 1
if [ -x /bin/bash ] && /bin/bash -c '[ "${BASH_VERSINFO[0]}" -lt 4 ]'; then
  mkdir -p "$work/rcold"
  (cd "$work/rcold" && /bin/bash "$scripts/revcomp_sequence.sh" acg > out.txt 2> err.txt; echo $? > rc.txt)
  rc_is "revcomp_sequence.sh under /bin/bash 3.2" "$work/rcold" 1
  if grep -q 'needs bash 4 or newer' "$work/rcold/err.txt"; then
    ok "revcomp_sequence.sh under /bin/bash 3.2: message on stderr"
  else ko "revcomp_sequence.sh under /bin/bash 3.2: no message on stderr"; fi
  if grep -q 'Reverse complement' "$work/rcold/out.txt"; then
    ko "revcomp_sequence.sh under /bin/bash 3.2: prints a result"
  else ok "revcomp_sequence.sh under /bin/bash 3.2: no result line"; fi
else
  sk "revcomp_sequence.sh under bash 3.2 (/bin/bash is missing or is bash 4 or newer)"
fi

# 3. splitreads.sh --------------------------------------------------------------
# The script needs GNU split (--filter) and a zcat that reads .gz. The folder
# $gnu goes first on PATH and holds what the host lacks.
gnu="$work/gnubin"; mkdir -p "$gnu"
need=""
if ! has pigz; then need="pigz"; fi
if ! split --version 2> /dev/null | grep -q GNU; then
  if has gsplit; then ln -s "$(command -v gsplit)" "$gnu/split"; else need="$need GNU split"; fi
fi
printf 'x\n' | gzip -c > "$work/probe.gz"
if [ "$(zcat "$work/probe.gz" 2> /dev/null)" != x ]; then
  # Not a link to gzcat: the Mac gzcat reads only .Z when its name is zcat.
  printf '#!/bin/sh\nexec gzip -dc "$@"\n' > "$gnu/zcat"; chmod 755 "$gnu/zcat"
fi
if [ -n "$need" ]; then
  sk "splitreads.sh (missing:${need# })"
else
  # 3a. 2 reads for each chunk: 5 reads give 3 chunks; the "_1" stays in the name
  mkdir -p "$work/sr"; gzip -c "$data/issue23_reads.fq" > "$work/sr/s_1.fastq.gz"
  PATH="$gnu:$PATH" run sr splitreads.sh s_1.fastq.gz 2
  rc_is "splitreads.sh <reads_1.fastq.gz> 2" "$work/sr" 0
  n=$(cd "$work/sr" && ls s_*_1.fq.gz 2> /dev/null | wc -l | tr -d ' ')
  if [ "$n" = 3 ]; then ok "splitreads.sh <reads_1.fastq.gz> 2: 3 chunks"
  else ko "splitreads.sh <reads_1.fastq.gz> 2: $n chunks, expected 3"; ls "$work/sr" | sed 's/^/     /'; fi
  for c in 000 001 002; do
    f="$work/sr/s_${c}_1.fq.gz"
    if [ -f "$f" ]; then gzip -dc "$f" > "$work/sr/s_${c}_1.fq"; fi
    same "splitreads.sh <reads_1.fastq.gz> 2: chunk s_${c}_1.fq.gz" "$exp/splitreads_${c}_1.fq" "$work/sr/s_${c}_1.fq"
  done

  # 3b. the default size (10 million reads): one chunk with all the reads
  mkdir -p "$work/srdef"; cp "$work/sr/s_1.fastq.gz" "$work/srdef/"
  PATH="$gnu:$PATH" run srdef splitreads.sh s_1.fastq.gz
  rc_is "splitreads.sh <reads_1.fastq.gz>" "$work/srdef" 0
  if [ -f "$work/srdef/s_000_1.fq.gz" ]; then gzip -dc "$work/srdef/s_000_1.fq.gz" > "$work/srdef/s_000_1.fq"; fi
  same "splitreads.sh <reads_1.fastq.gz>: one chunk s_000_1.fq.gz" "$data/issue23_reads.fq" "$work/srdef/s_000_1.fq"

  # 3c. no argument (issue #38): usage text, exit code 1, no file, no wait
  # for input (stdin is /dev/null; "timeout" is used when the host has it)
  mkdir -p "$work/srnone"
  if has timeout; then tmo="timeout 20"; else tmo=""; fi
  (cd "$work/srnone" && PATH="$gnu:$PATH" $tmo bash "$scripts/splitreads.sh" < /dev/null > out.txt 2> err.txt; echo $? > rc.txt)
  rc_is "splitreads.sh with no argument" "$work/srnone" 1
  if grep -q '^# splitreads <reads.fastq.gz>' "$work/srnone/out.txt" && ! grep -q '\\n' "$work/srnone/out.txt"; then
    ok "splitreads.sh with no argument: usage text, no literal \\n"
  else ko "splitreads.sh with no argument: no usage text, or a literal \\n"; sed 's/^/     /' "$work/srnone/out.txt" | head -5; fi
  if grep -q 'splitting' "$work/srnone/out.txt" || [ -n "$(ls "$work/srnone" | grep -v -e '^out.txt$' -e '^err.txt$' -e '^rc.txt$')" ]; then
    ko "splitreads.sh with no argument: it ran a command or made a file"
  else ok "splitreads.sh with no argument: no command, no file"; fi

  # 3d. a name with no pair suffix (issue #38): s_000.fq.gz, s_001.fq.gz, ...
  # that are real gzip files
  mkdir -p "$work/srnp"; gzip -c "$data/issue23_reads.fq" > "$work/srnp/s.fastq.gz"
  PATH="$gnu:$PATH" run srnp splitreads.sh s.fastq.gz 2
  rc_is "splitreads.sh <reads.fastq.gz> 2 (no pair suffix)" "$work/srnp" 0
  names=$(cd "$work/srnp" && ls | grep -v -e '^s\.fastq\.gz$' -e '^out.txt$' -e '^err.txt$' -e '^rc.txt$' | tr '\n' ' ')
  if [ "$names" = "s_000.fq.gz s_001.fq.gz s_002.fq.gz " ]; then ok "splitreads.sh <reads.fastq.gz> 2: chunk names s_000.fq.gz s_001.fq.gz s_002.fq.gz"
  else ko "splitreads.sh <reads.fastq.gz> 2: chunk names '$names'"; fi
  : > "$work/srnp/all.fq"
  for c in 000 001 002; do
    f="$work/srnp/s_${c}.fq.gz"
    if [ -f "$f" ] && gzip -t "$f" 2> /dev/null; then
      ok "splitreads.sh <reads.fastq.gz> 2: s_${c}.fq.gz is a gzip file"
      gzip -dc "$f" >> "$work/srnp/all.fq"
    else ko "splitreads.sh <reads.fastq.gz> 2: s_${c}.fq.gz is missing or not a gzip file"; fi
  done
  same "splitreads.sh <reads.fastq.gz> 2: the chunks hold all the reads" "$data/issue23_reads.fq" "$work/srnp/all.fq"
fi

# 4. fastqsplit.sh --------------------------------------------------------------
# The script activates the conda env fastqsplitter. Is it there? Ask it the
# way the script does.
if bash -c 'source /etc/profile.d/conda.sh && conda activate fastqsplitter && command -v fastqsplitter' \
     > /dev/null 2>&1; then real=1; else real=0; fi
fake="$work/fakebin"; mkdir -p "$fake"
printf '#!/bin/sh\nprintf "%%s\\n" "$@" > fastqsplitter_args.txt\n' > "$fake/fastqsplitter"
chmod 755 "$fake/fastqsplitter"
mkdir -p "$work/fq" "$work/fqdef"
gzip -c "$data/issue23_reads.fq" > "$work/fq/s_1.fastq.gz"
cp "$work/fq/s_1.fastq.gz" "$work/fqdef/"

if [ "$real" = 1 ]; then
  # 4a (real). -c 2: the 2 chunks hold all the reads
  run fq fastqsplit.sh -i s_1.fastq.gz -c 2 -t 2
  rc_is "fastqsplit.sh -i <fastq> -c 2 (real fastqsplitter)" "$work/fq" 0
  ( cd "$work/fq" && gzip -dc s_1_chunk_1.fq.gz s_1_chunk_2.fq.gz 2> /dev/null | paste - - - - | LC_ALL=C sort ) > "$work/fq/chunks.txt"
  paste - - - - < "$data/issue23_reads.fq" | LC_ALL=C sort > "$work/fq/reads.txt"
  same "fastqsplit.sh -i <fastq> -c 2 (real fastqsplitter): 2 chunks hold all reads" "$work/fq/reads.txt" "$work/fq/chunks.txt"
else
  # 4a (stand-in). -c 2 -t 3: the command that the script makes
  PATH="$fake:$PATH" run fq fastqsplit.sh -i s_1.fastq.gz -c 2 -t 3
  rc_is "fastqsplit.sh -i <fastq> -c 2 -t 3 (stand-in fastqsplitter)" "$work/fq" 0
  same "fastqsplit.sh -i <fastq> -c 2 -t 3: arguments of fastqsplitter" "$exp/fastqsplit_c2_t3_args.txt" "$work/fq/fastqsplitter_args.txt"
  grep '^# fastqsplitter' "$work/fq/out.txt" > "$work/fq/cmd.txt"
  same "fastqsplit.sh -i <fastq> -c 2 -t 3: command line on stdout" "$exp/fastqsplit_c2_t3_cmd.txt" "$work/fq/cmd.txt"

  # 4b (stand-in). the defaults: 8 chunks, 2 threads
  PATH="$fake:$PATH" run fqdef fastqsplit.sh -i s_1.fastq.gz
  rc_is "fastqsplit.sh -i <fastq> (stand-in fastqsplitter)" "$work/fqdef" 0
  same "fastqsplit.sh -i <fastq>: 8 chunks and 2 threads" "$exp/fastqsplit_default_args.txt" "$work/fqdef/fastqsplitter_args.txt"
fi

# 4c. no -i: the error, exit code 1, and fastqsplitter does not run
PATH="$fake:$PATH" run fqnoi fastqsplit.sh -c 2
rc_is "fastqsplit.sh with no -i" "$work/fqnoi" 1
if grep -q '^Error: Input FASTQ file not provided.' "$work/fqnoi/err.txt" \
   && grep -q '^Usage: fastqsplit.sh -i <input_fastq>' "$work/fqnoi/err.txt" \
   && [ ! -e "$work/fqnoi/fastqsplitter_args.txt" ]; then
  ok "fastqsplit.sh with no -i: error and usage text, fastqsplitter does not run"
else ko "fastqsplit.sh with no -i: error, usage text or run of fastqsplitter not as expected"; fi

# 4d. an unknown option: the usage text and exit code 1
PATH="$fake:$PATH" run fqbad fastqsplit.sh -x
rc_is "fastqsplit.sh -x" "$work/fqbad" 1
if grep -q '^Usage: fastqsplit.sh -i <input_fastq>' "$work/fqbad/err.txt"; then ok "fastqsplit.sh -x: usage text"
else ko "fastqsplit.sh -x: no usage text"; fi

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
