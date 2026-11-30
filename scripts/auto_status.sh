#!/bin/bash
# Every 20 min: refresh the AUTO-STATUS block in HANDOFF.md with the DFT pipeline state, commit and push.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
REPO=$DMT_REPO
RUN=${RUN_DIR:-/tmp/claude-0/-home-user-DM-target-mats/24d061b1-e67b-55c6-9aed-831e226b02ed/scratchpad/dft}
BR=claude/confident-volta-2bnwqq
while true; do
  cd "$RUN" || exit 1
  latest=$(ls -t *.out 2>/dev/null | head -1)
  {
    echo "<!-- AUTO-STATUS:BEGIN -->"
    echo "### Live status (auto-updated $(date -u '+%Y-%m-%d %H:%M UTC'))"
    echo "- pw.x/ph.x processes running: $(pgrep -x pw.x | wc -l)/$(pgrep -x ph.x | wc -l)"
    echo "- pipeline.log: $(tr '\n' ';' < pipeline.log 2>/dev/null)"
    echo "- dielectric.log: $(tr '\n' ';' < dielectric.log 2>/dev/null)"
    echo "- latest output: \`$latest\` — SCF iterations: $(grep -c 'iteration #' "$latest" 2>/dev/null), last energy: $(grep '^!' "$latest" 2>/dev/null | tail -1 | awk '{print $5}') Ry"
    echo "- finished outputs: $(for f in *.out; do grep -q 'JOB DONE' "$f" && printf '%s ' "$f"; done)"
    echo "- run directory (ephemeral): \`$RUN\`"
    echo "<!-- AUTO-STATUS:END -->"
  } > /tmp/auto_status_block.md
  # copy finished DFT outputs into the repo
  mkdir -p "$REPO/dft/SrSn2As2/runs"
  for f in *.out; do grep -q 'JOB DONE' "$f" && cp -u "$f" "${f%.out}.in" "$REPO/dft/SrSn2As2/runs/" 2>/dev/null; done
  cp -u relaxed.json *.npy *labels.json "$REPO/dft/SrSn2As2/runs/" 2>/dev/null
  cd "$REPO"
  python3 - <<'PY'
import re
s = open('HANDOFF.md').read(); blk = open('/tmp/auto_status_block.md').read().strip()
if '<!-- AUTO-STATUS:BEGIN -->' in s:
    s = re.sub(r'<!-- AUTO-STATUS:BEGIN -->.*?<!-- AUTO-STATUS:END -->', blk, s, flags=re.S)
else:
    s = s.replace('## 1. Who / what', blk + '\n\n## 1. Who / what', 1)
open('HANDOFF.md', 'w').write(s)
PY
  git add HANDOFF.md dft/SrSn2As2/runs >/dev/null 2>&1
  git commit -q -m "Auto-status: DFT pipeline progress $(date -u '+%H:%M UTC')

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01SAvEsNA65ZvgNEytTkFsrh" >/dev/null 2>&1 && \
  for i in 1 2 3 4; do git push -q origin $BR >/dev/null 2>&1 && break; sleep $((2**i)); done
  sleep 1200
done
