#!/usr/bin/env bash
# Watcher started by the final-integration lead (2026-12-13): polls the production driver READ-ONLY and, once it
# has exited cleanly with all datasets done, launches phase B exactly as reviews/round2/implementation/team_locus_layer.md
# section 4 describes, but as a detached systemd user unit (adhesome-postdriver). The script's own `gate` step
# re-verifies everything (PID dead, lock free, status/log rc 0, .done markers, sha256, GPU free) and refuses otherwise.
set -u
REPO="$1"; LOG="${REPO}/data/search_validation/post_driver_unit.log"; WLOG="${REPO}/data/search_validation/post_driver_watch.log"
mkdir -p "${REPO}/data/search_validation"
while true; do
  st="${REPO}/data/search/driver.status"
  if ! systemctl --user is-active --quiet adhesome-search && [[ -f "$st" ]] && awk -F'\t' '{exit !($3=="all" && $4=="exited rc=0")}' "$st"; then
    echo "$(date -Is) driver finished: $(cat "$st")" >> "$WLOG"
    sleep 60
    systemd-run --user --unit=adhesome-postdriver --working-directory="${REPO}" -E PATH="$PATH" -E HOME="$HOME" \
      -p Nice=10 -p StandardOutput=append:"${LOG}" -p StandardError=append:"${LOG}" \
      -- bash workflow/03_search_next/run_post_driver.sh >> "$WLOG" 2>&1
    echo "$(date -Is) launched adhesome-postdriver (rc=$?)" >> "$WLOG"
    exit 0
  fi
  if ! systemctl --user is-active --quiet adhesome-search; then
    echo "$(date -Is) adhesome-search inactive but status not 'all / exited rc=0': $(cat "$st" 2>/dev/null) - NOT launching" >> "$WLOG"
    exit 3
  fi
  sleep 180
done
