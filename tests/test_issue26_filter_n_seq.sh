#!/usr/bin/env bash
# test_issue26_filter_n_seq.sh
# Level 3 test (issue #26): the filter_N_seq tool runs on small data, and the
# output must equal the expected files in tests/data/issue26_expected/.
# The tool splits a FASTA file into records made only of N, "." and "-"
# (.empty.fasta) and all other records (.noempty.fasta). It has 4 versions:
#   filter_N_seq/filter_N_seq.c      C
#   filter_N_seq/filter_N_seq.cpp    C++
#   filter_N_seq/filter_N_seq2.cpp   C++, also reads stdin and writes stdout
#   filter_N_seq/bin/filter_N_seq.sh bash and awk
# The test builds the 3 programs from source in its temp folder. It does not
# run the prebuilt binaries of filter_N_seq/bin/.
#
# The expected files are the output of the current code on the Mac,
# 2026-12-24. Each record was checked by hand against
# tests/data/issue26_seqs.fa.
#
# Test data is lower case: the commit hook reads upper case DNA as keys.
# The tool finds only upper case N: the test writes upper case copies of the
# input and of the expected files in its temp folder. One check runs the C
# program on the lower case file: there, a run of n is a known base.
#
# What the C and C++ programs give and the shell script does not:
#   - a record with no sequence goes to .empty.fasta, with an empty line;
#     the shell script drops it (expected file sh_empty.fasta).
#   - the output names keep the extension of the input (in.fa gives
#     in.fa.empty.fasta); the shell script removes it (in.empty.fasta).
# Not covered (bugs, issue #52): with a missing input file, the C and C++
# programs still make two empty output files; the shell script writes its
# messages to stdout.
#
# What each part needs, else it is SKIPPED:
#   C program        gcc and zlib (zlib.h, -lz)
#   C++ programs     g++ and zlib
#   gzip input       gzip
#   shell script     bash and awk
#
# Usage:  bash tests/test_issue26_filter_n_seq.sh
#   ISSUE26_SRC  folder of the tool (default: <repo>/filter_N_seq)
# Needs:  bash. The exit code is 1 when a check FAILS.
# On pacbio01 run it with:  bash -lc 'bash tests/test_issue26_filter_n_seq.sh'
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.0 (#26)

set -u
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
src=${ISSUE26_SRC:-$repo/filter_N_seq}
src=$(cd "$src" && pwd)
data="$here/data"
exp="$data/issue26_expected"
work=$(mktemp -d "${TMPDIR:-/tmp}/issue26_test.XXXXXX")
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
  else diff "$2" "$3" | head -20 | sed 's/^/     /'; fi
}
# upper <in> <out>: copy a FASTA file, with the sequence lines in upper case
upper() { awk '/^>/ { print; next } { print toupper($0) }' "$1" > "$2"; }

# run <dir> <command...>: run the command in the folder $work/<dir>, with
# stdin from $STDIN (default: /dev/null); stdout goes to out.txt, stderr to
# err.txt, the exit code to rc.txt
run() {
  local d="$work/$1"; shift
  mkdir -p "$d"
  (cd "$d" && "$@" < "${STDIN:-/dev/null}" > out.txt 2> err.txt; echo $? > rc.txt)
}
rc_is() { # name dir code
  local rc; rc=$(cat "$2/rc.txt" 2> /dev/null)
  if [ "$rc" = "$3" ]; then ok "$1: exit code $3"
  else ko "$1: exit code ${rc:-none}, expected $3"; sed 's/^/     /' "$2/err.txt" | head -5; fi
}
others() { # dir: the names of the files in dir that run() did not make
  local f
  for f in "$1"/*; do
    [ -e "$f" ] || continue
    case ${f##*/} in out.txt|err.txt|rc.txt) ;; *) printf '%s ' "${f##*/}" ;; esac
  done
}

# Upper case copies of the input and of the expected files
mkdir -p "$work/in" "$work/exp"
upper "$data/issue26_seqs.fa" "$work/in/seqs.fa"
for f in empty noempty sh_empty; do upper "$exp/$f.fasta" "$work/exp/$f.fasta"; done

# 1. Build the 3 programs ---------------------------------------------------------
# build <name> <compiler> <std> <source>: SKIP when the compiler or zlib is
# missing, FAIL when the build fails for another cause
mkdir -p "$work/bin"
build() {
  local name=$1 cc=$2 std=$3 file=$4
  if ! has "$cc"; then sk "build $file: missing $cc"; return 1; fi
  if "$cc" -O2 "-std=$std" -I"$src/lib" -o "$work/bin/$name" "$src/$file" -lz \
       > "$work/bin/$name.log" 2>&1; then
    ok "build $file"; return 0
  fi
  if grep -q -e 'zlib.h' -e '-lz' "$work/bin/$name.log"; then
    sk "build $file: missing zlib"; return 1
  fi
  ko "build $file"; sed 's/^/     /' "$work/bin/$name.log" | head -10; return 1
}
built=""
build fc    gcc c11   filter_N_seq.c    && built="$built fc"
build fcpp  g++ c++11 filter_N_seq.cpp  && built="$built fcpp"
build fcpp2 g++ c++11 filter_N_seq2.cpp && built="$built fcpp2"
is_built() { case " $built " in *" $1 "*) return 0 ;; esac; return 1; }

# 2. The 3 programs with -i on the upper case input ------------------------------
for p in fc fcpp fcpp2; do
  case $p in
    fc)    n="filter_N_seq.c" ;;
    fcpp)  n="filter_N_seq.cpp" ;;
    fcpp2) n="filter_N_seq2.cpp" ;;
  esac
  if ! is_built "$p"; then sk "$n on small data: not built"; continue; fi
  b="$work/bin/$p"

  # 2a. -i seqs.fa: two files, seqs.fa.empty.fasta and seqs.fa.noempty.fasta
  mkdir -p "$work/$p"; cp "$work/in/seqs.fa" "$work/$p/"
  run "$p" "$b" -i seqs.fa
  rc_is "$n -i" "$work/$p" 0
  same "$n -i: empty records"     "$work/exp/empty.fasta"   "$work/$p/seqs.fa.empty.fasta"
  same "$n -i: non-empty records" "$work/exp/noempty.fasta" "$work/$p/seqs.fa.noempty.fasta"

  # 2b. -i <a file that does not exist>: exit code 3 (the output files that
  # the C and C++ programs leave are bug #52: not checked)
  run "${p}_miss" "$b" -i nothere.fa
  rc_is "$n -i <missing file>" "$work/${p}_miss" 3
done

# 3. Arguments: no -i, or a wrong option ------------------------------------------
for p in fc fcpp; do
  is_built "$p" || continue
  [ "$p" = fc ] && n="filter_N_seq.c" || n="filter_N_seq.cpp"
  run "${p}_noi" "$work/bin/$p"
  rc_is "$n with no -i" "$work/${p}_noi" 1
  if grep -q '^Usage:' "$work/${p}_noi/err.txt"; then ok "$n with no -i: usage text on stderr"
  else ko "$n with no -i: no usage text on stderr"; fi
done
if is_built fcpp2; then
  run fcpp2_x "$work/bin/fcpp2" -x
  rc_is "filter_N_seq2.cpp -x (wrong option)" "$work/fcpp2_x" 1
fi

# 4. filter_N_seq2.cpp reads stdin: the non-empty records on stdout, no file ---
if is_built fcpp2; then
  STDIN="$work/in/seqs.fa" run fcpp2_in "$work/bin/fcpp2"
  rc_is "filter_N_seq2.cpp < seqs.fa" "$work/fcpp2_in" 0
  same "filter_N_seq2.cpp < seqs.fa: stdout" "$work/exp/noempty.fasta" "$work/fcpp2_in/out.txt"
  extra=$(others "$work/fcpp2_in")
  if [ -z "$extra" ]; then ok "filter_N_seq2.cpp < seqs.fa: no output file"
  else ko "filter_N_seq2.cpp < seqs.fa: files made: $extra"; fi
fi

# 5. filter_N_seq.c on a gzip file: the same records ----------------------------
if ! is_built fc; then
  sk "filter_N_seq.c on a gzip file: not built"
elif ! has gzip; then
  sk "filter_N_seq.c on a gzip file: missing gzip"
else
  mkdir -p "$work/fcgz"; gzip -c "$work/in/seqs.fa" > "$work/fcgz/seqs.fa.gz"
  run fcgz "$work/bin/fc" -i seqs.fa.gz
  rc_is "filter_N_seq.c -i seqs.fa.gz" "$work/fcgz" 0
  same "filter_N_seq.c -i seqs.fa.gz: empty records" \
    "$work/exp/empty.fasta" "$work/fcgz/seqs.fa.gz.empty.fasta"
  same "filter_N_seq.c -i seqs.fa.gz: non-empty records" \
    "$work/exp/noempty.fasta" "$work/fcgz/seqs.fa.gz.noempty.fasta"
fi

# 6. filter_N_seq.c on the lower case file: n is a known base --------------------
if is_built fc; then
  mkdir -p "$work/fclc"; cp "$data/issue26_seqs.fa" "$work/fclc/lc.fa"
  run fclc "$work/bin/fc" -i lc.fa
  rc_is "filter_N_seq.c -i <lower case>" "$work/fclc" 0
  same "filter_N_seq.c -i <lower case>: empty records" \
    "$exp/lc_empty.fasta" "$work/fclc/lc.fa.empty.fasta"
  same "filter_N_seq.c -i <lower case>: non-empty records" \
    "$exp/lc_noempty.fasta" "$work/fclc/lc.fa.noempty.fasta"
fi

# 7. bin/filter_N_seq.sh ----------------------------------------------------------
sh="$src/bin/filter_N_seq.sh"
if ! has awk; then
  sk "filter_N_seq.sh: missing awk"
else
  # 7a. -i seqs.fa: seqs.empty.fasta and seqs.noempty.fasta; no record s4
  mkdir -p "$work/sh"; cp "$work/in/seqs.fa" "$work/sh/"
  run sh bash "$sh" -i seqs.fa
  rc_is "filter_N_seq.sh -i" "$work/sh" 0
  same "filter_N_seq.sh -i: empty records"     "$work/exp/sh_empty.fasta" "$work/sh/seqs.empty.fasta"
  same "filter_N_seq.sh -i: non-empty records" "$work/exp/noempty.fasta"  "$work/sh/seqs.noempty.fasta"

  # 7b. no -i: exit code 1; a file that does not exist: exit code 2, no file
  run sh_noi bash "$sh"
  rc_is "filter_N_seq.sh with no -i" "$work/sh_noi" 1
  run sh_miss bash "$sh" -i nothere.fa
  rc_is "filter_N_seq.sh -i <missing file>" "$work/sh_miss" 2
  extra=$(others "$work/sh_miss")
  if [ -z "$extra" ]; then ok "filter_N_seq.sh -i <missing file>: no output file"
  else ko "filter_N_seq.sh -i <missing file>: files made: $extra"; fi
fi

echo "pass: $pass  fail: $fail  skip: $skip"
[ "$fail" -eq 0 ]
