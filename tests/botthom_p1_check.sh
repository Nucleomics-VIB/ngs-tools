#!/usr/bin/env bash
# botthom_p1_check.sh
# Runs the Bot'Thom P1 rules (shell commands built from input data) on the
# given scripts, before a merge. The live Bot'Thom scan runs these rules on
# main after each push; this check gives the same result on a branch.
# It sends the files over ssh to the Bot'Thom host and runs Opengrep in a
# throwaway container of the Bot'Thom image (docker run --rm, no network).
#
# Usage:  bash tests/botthom_p1_check.sh FILE...
#   BOTTHOM_SSH   ssh name of the Bot'Thom host (default: r730)
#   BOTTHOM_IMAGE Bot'Thom image on that host  (default: botthom:latest)
# Output: one line per finding: rule, file, line. Exit code 1 when a finding
# is found, 2 when the check cannot run.
#
# Example (#5): no finding is expected in the four scripts of #4:
#   bash tests/botthom_p1_check.sh consensusQualFilter.sh fastq2metrics.awk fastaSplit.pl lendist.R
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-04 v1.0 (#5)

set -u -o pipefail
[ "$#" -gt 0 ] || { echo "usage: $0 FILE..." >&2; exit 2; }
for f in "$@"; do
  [ -f "$f" ] || { echo "not a file: $f" >&2; exit 2; }
done
host=${BOTTHOM_SSH:-r730}
image=${BOTTHOM_IMAGE:-botthom:latest}

# Inside the container: each rule file of /app/rules/P1, without pack.yaml
# (pack.yaml is the pack description, not a rule file).
# shellcheck disable=SC2016  # the $ signs are for the shell in the container
inner='mkdir -p /tmp/s && cd /tmp/s && tar xf - &&
cfg="" && for r in /app/rules/P1/*.yaml; do
  [ "$(basename "$r")" = pack.yaml ] || cfg="$cfg --config $r"; done &&
opengrep scan --quiet $cfg --json . 2>/dev/null'

# shellcheck disable=SC2029  # $image and $inner expand here, on purpose
json=$(COPYFILE_DISABLE=1 tar --no-xattrs -cf - "$@" 2>/dev/null |
  ssh "$host" "docker run --rm -i --network none --entrypoint sh $image -c '$inner'") || {
  echo "the check did not run on $host ($image)" >&2; exit 2; }

printf '%s' "$json" | python3 -c '
import json, sys
d = json.load(sys.stdin)
if d.get("errors"):
    for e in d["errors"]:
        print("opengrep error:", e.get("type"), e.get("message") or e.get("long_msg"), file=sys.stderr)
    sys.exit(2)
n = len(d["paths"]["scanned"])
for r in d["results"]:
    print(r["check_id"].split(".", 3)[-1], r["path"], r["start"]["line"])
print("files scanned: %d  findings: %d" % (n, len(d["results"])))
sys.exit(1 if d["results"] else 0)
'
