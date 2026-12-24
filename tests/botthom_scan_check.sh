#!/usr/bin/env bash
# botthom_scan_check.sh
# Read-only check of the Bot'Thom Repo scan of ngs-tools (issue #10).
# It reads the live Bot'Thom database over ssh, with sqlite in read-only
# mode. It never writes to the database.
#
# Checks:
#   1. The latest full scan (status done) is a scan of the target commit.
#   2. The scan counts CRITICAL, HIGH and MEDIUM are all 0.
#   3. Finding SC2328 of tests/test_issue9_shellcheck.sh is a false positive
#      (verdict file), or is resolved.
#   4. No open Finding has a rule id that starts with botthom.P1. (the
#      Bot'Thom own rules: lendist.R:44 and tsv2md.sh:35 are closed, issue #7).
# It also lists the open CRITICAL, HIGH and MEDIUM Findings for a human.
#
# Usage:  bash tests/botthom_scan_check.sh [commit]
#   commit  the commit to look for (default: git rev-parse origin/main)
# Environment:
#   BOTTHOM_SSH      ssh host of the Bot'Thom database (default r730)
#   BOTTHOM_REPO_ID  repo id in Bot'Thom (default 6, ngs-tools)
#   BOTTHOM_DB       database path on that host
# Exit: 0 all pass, 1 a check fails, 2 no scan of the target commit yet,
#       3 ssh or sqlite not reachable (SKIP).
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1 (#10, #7)

set -u

ssh_host="${BOTTHOM_SSH:-r730}"
repo_id="${BOTTHOM_REPO_ID:-6}"
db="${BOTTHOM_DB:-/data/wt_data/botthom/db/botthom.db}"

case "$repo_id" in
  '' | *[!0-9]*) echo "FAIL repo id is not a number: $repo_id"; exit 1 ;;
esac

target="${1:-$(git rev-parse origin/main 2>/dev/null)}"
case "$target" in
  '' | *[!0-9a-f]*) echo "SKIP no valid target commit (give one as argument)"; exit 3 ;;
esac
target="$(git rev-parse "$target" 2>/dev/null || echo "$target")"

# Send one SQL text to the database; sqlite opens it read-only.
run_sql() {
  ssh -o BatchMode=yes -o ConnectTimeout=15 "$ssh_host" \
    "sqlite3 -readonly 'file:${db}?mode=ro'" 2>/dev/null
}

scan="$(run_sql <<SQL
select id, commit_to, finished, counts_json from repo_scans
 where repo_id = ${repo_id} and kind = 'full' and status = 'done'
 order by id desc limit 1;
SQL
)" || { echo "SKIP cannot read the Bot'Thom database over ssh ($ssh_host)"; exit 3; }

if [ -z "$scan" ]; then
  echo "SKIP no answer from the database (ssh, sqlite or repo id wrong)"
  exit 3
fi

scan_id="${scan%%|*}"
rest="${scan#*|}"
scan_commit="${rest%%|*}"
rest="${rest#*|}"
scan_time="${rest%%|*}"
counts="${rest#*|}"

echo "INFO latest full scan: id $scan_id, commit $scan_commit, finished $scan_time"
echo "INFO counts: $counts"
echo "INFO target commit: $target"

if [ "$scan_commit" != "$target" ]; then
  echo "WAIT the latest full scan is not a scan of the target commit"
  exit 2
fi
echo "PASS scan commit equals target commit"

fail=0
count_of() {
  printf '%s' "$counts" | grep -o "\"$1\": *[0-9]*" | grep -o '[0-9]*$' | head -n 1
}
for sev in CRITICAL HIGH MEDIUM; do
  n="$(count_of "$sev")"
  if [ "${n:-x}" = "0" ]; then
    echo "PASS $sev = 0"
  else
    echo "FAIL $sev = ${n:-unknown}"
    fail=1
  fi
done

echo "INFO open CRITICAL/HIGH/MEDIUM Findings (path:line rule review):"
open="$(run_sql <<SQL
select severity || ' ' || path || ':' || line || ' ' || rule_id || ' ' ||
       case when repo_hidden = 1 then 'hidden'
            when coalesce(hidden_review, '') != '' then hidden_review
            else 'none' end
  from findings
 where repo_id = ${repo_id} and severity in ('CRITICAL', 'HIGH', 'MEDIUM')
   and (resolved_at is null or resolved_at = '')
 order by severity, path, line;
SQL
)" || { echo "SKIP cannot list the open Findings"; exit 3; }
if [ -n "$open" ]; then
  printf '%s\n' "$open" | sed 's/^/INFO   /'
else
  echo "INFO   (none)"
fi

sc="$(run_sql <<SQL
select coalesce(hidden_review, '') || '|' || coalesce(review_source, '') || '|' ||
       coalesce(resolved_at, '')
  from findings
 where repo_id = ${repo_id} and rule_id = 'SC2328'
   and path = 'tests/test_issue9_shellcheck.sh'
 order by id desc limit 1;
SQL
)" || { echo "SKIP cannot read the SC2328 Finding"; exit 3; }
if [ -z "$sc" ]; then
  echo "PASS SC2328 on tests/test_issue9_shellcheck.sh is not in the database"
else
  review="${sc%%|*}"
  rest="${sc#*|}"
  source_="${rest%%|*}"
  resolved="${rest#*|}"
  if [ -n "$resolved" ]; then
    echo "PASS SC2328 on tests/test_issue9_shellcheck.sh is resolved"
  elif [ "$review" = "false_positive" ] && [ "$source_" = "verdict_file" ]; then
    echo "PASS SC2328 on tests/test_issue9_shellcheck.sh is a false positive (verdict file)"
  else
    echo "FAIL SC2328 on tests/test_issue9_shellcheck.sh: review='$review' source='$source_'"
    fail=1
  fi
fi

p1="$(run_sql <<SQL
select path || ':' || line || ' ' || rule_id
  from findings
 where repo_id = ${repo_id} and rule_id like 'botthom.P1.%'
   and (resolved_at is null or resolved_at = '')
 order by path, line;
SQL
)" || { echo "SKIP cannot list the open botthom.P1 Findings"; exit 3; }
if [ -z "$p1" ]; then
  echo "PASS no open botthom.P1 Finding"
else
  echo "FAIL open botthom.P1 Finding found"
  printf '%s\n' "$p1" | sed 's/^/INFO   /'
  fail=1
fi

if [ "$fail" -eq 0 ]; then
  echo "RESULT PASS"
  exit 0
fi
echo "RESULT FAIL"
exit 1
