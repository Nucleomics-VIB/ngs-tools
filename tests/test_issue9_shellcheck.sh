#!/usr/bin/env bash
# test_issue9_shellcheck.sh
# Checks the fixes of #9 (Bot'Thom Code risks, 4 MEDIUM shellcheck Findings)
# and the verdict file .botthom/verdicts.yaml.
#
# 1. bash -n passes on the 4 fixed scripts.
# 2. shellcheck no longer reports the 4 fixed rules in those scripts.
# 3. Each verdict in .botthom/verdicts.yaml names a rule that shellcheck
#    still reports in its file, at the number of places the verdict gives.
# 4. The SC2328 verdict holds: an "if" on an empty command substitution
#    uses the exit status of the command inside it.
#
# Usage: bash tests/test_issue9_shellcheck.sh   (from the repo root)
# Needs: shellcheck (0.11 tested). A verdict whose rule is unknown to the
# installed version of it (SC2328 before 0.10) is a SKIP, not a FAIL.
# Exit code 1 when a check fails.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.1 (#19)

set -u -o pipefail
cd "$(dirname "$0")/.." || exit 2
command -v shellcheck >/dev/null || { echo "SKIP: shellcheck not found"; exit 2; }

fail=0
pass() { echo "PASS: $*"; }
bad()  { echo "FAIL: $*"; fail=1; }

# 1 + 2: the 4 real Findings are fixed
fixed=( "asm2cvg.sh:SC2077" "bcftoolsParallel.sh:SC2157"
        "blast_assembly2NT.sh:SC2068" "get_ENSembl_ref.sh:SC2287" )
for item in "${fixed[@]}"; do
  f=${item%%:*}; rule=${item##*:}
  if bash -n "$f"; then pass "bash -n $f"; else bad "bash -n $f"; fi
  # capture first: shellcheck exits 1 on any finding, and pipefail would hide the match
  out=$(shellcheck -f gcc "$f" 2>/dev/null)
  if grep -q "\[${rule}\]" <<<"$out"; then
    bad "$rule still reported in $f"
  else
    pass "$rule gone from $f"
  fi
done

# 3: every verdict matches what shellcheck reports now
verdicts=.botthom/verdicts.yaml
n=$(grep -c '^  - rule:' "$verdicts")
if [ "$n" -eq 9 ]; then pass "$verdicts has 9 verdicts"; else bad "$verdicts has $n verdicts, expected 9"; fi
# Bot'Thom ignores "# shellcheck disable=" comments and counts one place per line.
# So count on a copy where each such comment line is blank (line numbers stay).
tmp=$(mktemp -d) || exit 2
trap 'rm -rf "$tmp"' EXIT
# A rule that is newer than shellcheck 0.9 has a sample text that it must report.
sample() { case $1 in SC2328) printf "x=\$(echo a >/dev/null)\n" ;; esac; }
knows() {
  local s; s=$(sample "$1")
  [ -n "$s" ] || return 0
  printf '%s\n' "$s" > "$tmp/probe.sh"
  s=$(shellcheck -f gcc "$tmp/probe.sh" 2>/dev/null)
  grep -q "\[$1\]" <<<"$s"
}
sc_version=$(shellcheck --version | awk '/^version:/{print $2}')
while read -r rule path places; do
  if ! knows "$rule"; then
    echo "SKIP: verdict $rule $path: shellcheck $sc_version does not know $rule"
    continue
  fi
  sed 's/^[[:space:]]*#[[:space:]]*shellcheck[[:space:]]\{1,\}disable=.*$//' "$path" > "$tmp/copy.sh"
  got=$(shellcheck -f gcc "$tmp/copy.sh" 2>/dev/null | grep "\[${rule}\]" | cut -d: -f2 | sort -u | grep -c .)
  if [ "$got" -eq "$places" ]; then
    pass "verdict $rule $path: $got place(s)"
  else
    bad "verdict $rule $path: shellcheck reports $got place(s), the verdict says $places"
  fi
done < <(awk -F'"' '/^  - rule:/{r=$2} /^    path:/{p=$2} /^    places:/{split($0,a,": "); print r, p, a[2]}' "$verdicts")

# 4: the SC2328 verdict (makeENSref.sh lines 55 and 64)
f0() { return 0; }
f1() { return 1; }
# shellcheck disable=SC2091,SC2327,SC2328  # the pattern of makeENSref.sh, on purpose
if $(f0 >/dev/null) && ! $(f1 >/dev/null); then
  pass "SC2328 pattern uses the exit status"
else
  bad "SC2328 pattern does not use the exit status"
fi

exit "$fail"
