#!/usr/bin/env bash
# @kind: hook  shared guard of the pipeline stages; exits non-zero when broken
# =============================================================================
# _guard.sh - shared guard for shell stages (English version of the guard used in the run;
# the logic is unchanged, only messages and comments were translated).
#
# Why: a stage must decide whether to recompute from "was this output made from the current inputs",
# not from "does an output exist".
#   (1) one machine-readable summary line (GUARD_SUMMARY run=.. skip=.. fail=.. na=..)
#   (2) non-zero exit when fail > 0
#   (3) non-zero exit when nothing was processed (total = 0)
#   (3b) all skipped (run = 0, skip > 0): return 64 (= kept) in a normal run; 1 under --dry (DRY=1).
#        GUARD_ALLOW_ALL_SKIP=1 allows it explicitly.
#   (4) a missing input never counts as "up to date"
#   (5) mtime moving backwards is detected (cloud sync restores old mtimes)
#   (6) a change in the set of inputs is detected
#   (7) stat is chosen by OS (GNU vs BSD)
#
# Usage (at the top of a stage):
#   . ./_guard.sh
#   need_recompute OUT IN1 [IN2 ...]   -> 0 if recomputation is needed, 1 if not
#   guard_count run|skip|fail|na       -> tally
#   guard_summary                      -> print the summary; non-zero on failure / nothing processed
#   write_provenance OUT IN1 [IN2 ...] -> OUT.provenance with mtime/size/set of the inputs
#
# Environment:
#   FORCE=1                 recompute everything
#   GUARD_ALLOW_ALL_SKIP=1  treat "all skipped" as success (0)
#   DRY=1                   --dry mode; "all skipped" is a failure
#   GUARD_LABEL=name        stage name in the summary line
# =============================================================================
: "${FORCE:=0}"
: "${GUARD_ALLOW_ALL_SKIP:=0}"
: "${GUARD_LABEL:=$(basename "${0:-stage}")}"
_g_run=0; _g_skip=0; _g_fail=0; _g_na=0; _g_reason=""

# --- decide GNU/BSD stat once, by OS -------------------------------------------
if stat -c %Y . >/dev/null 2>&1; then _g_stat=gnu; else _g_stat=bsd; fi
_g_mtime(){ if [ "$_g_stat" = gnu ]; then stat -c %Y "$1"; else stat -f %m "$1"; fi; }
_g_bytes(){ if [ "$_g_stat" = gnu ]; then stat -c %s "$1"; else stat -f %z "$1"; fi; }

need_recompute() {  # $1=output $2..=inputs
  local out="$1"; shift
  if [ "$FORCE" = "1" ]; then _g_reason="FORCE"; return 0; fi
  if [ ! -s "$out" ];    then _g_reason="not computed"; return 0; fi

  local prov="${out}.provenance"
  local f miss=0
  # (4) a missing input is never "up to date"
  for f in "$@"; do
    if [ ! -e "$f" ]; then _g_reason="input missing: $(basename "$f")"; miss=1; fi
  done
  if [ "$miss" = "1" ]; then return 0; fi

  # (6) has the set of inputs changed (order-independent)
  if [ -s "$prov" ]; then
    local now_set prev_set
    now_set=$(for f in "$@"; do printf '%s\n' "$f"; done | LC_ALL=C sort | tr '\n' '|')
    prev_set=$(grep '^input	' "$prov" 2>/dev/null | cut -f2 | LC_ALL=C sort | tr '\n' '|')
    if [ -n "$prev_set" ] && [ "$now_set" != "$prev_set" ]; then
      _g_reason="set of inputs changed"; return 0
    fi
  fi

  for f in "$@"; do
    # forward (input newer than output)
    if [ "$f" -nt "$out" ]; then _g_reason="input is newer: $(basename "$f")"; return 0; fi
    # (5) backward (mtime moved back / size changed), compared with the provenance file
    if [ -s "$prov" ]; then
      local rec prev_m prev_b cur_m cur_b
      rec=$(grep -F "	${f}	" "$prov" 2>/dev/null | head -1)
      if [ -n "$rec" ]; then
        prev_m=$(printf '%s' "$rec" | sed -n 's/.*mtime=\([0-9]*\).*/\1/p')
        prev_b=$(printf '%s' "$rec" | sed -n 's/.*bytes=\([0-9]*\).*/\1/p')
        cur_m=$(_g_mtime "$f"); cur_b=$(_g_bytes "$f")
        if [ -n "$prev_m" ] && [ "$prev_m" != "$cur_m" ]; then
          _g_reason="input mtime changed (including backwards): $(basename "$f")"; return 0; fi
        if [ -n "$prev_b" ] && [ "$prev_b" != "$cur_b" ]; then
          _g_reason="input size changed: $(basename "$f")"; return 0; fi
      fi
    fi
  done
  _g_reason="up to date"; return 1
}

guard_reason(){ printf '%s' "$_g_reason"; }
guard_count(){ case "$1" in run) _g_run=$((_g_run+1));; skip) _g_skip=$((_g_skip+1));;
                              fail) _g_fail=$((_g_fail+1));; na) _g_na=$((_g_na+1));; esac; }

write_provenance() {  # $1=output $2..=inputs
  local out="$1"; shift; local p="${out}.provenance"; : > "$p"
  { echo "# generated: $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "# output: $out"
    # the script itself and its parameters count as inputs
    if [ -n "${0:-}" ] && [ -e "${0:-}" ]; then
      printf 'script\t%s\tmtime=%s\tbytes=%s\n' "$0" "$(_g_mtime "$0")" "$(_g_bytes "$0")"
    fi
    [ -n "${GUARD_PARAMS:-}" ] && printf 'params\t%s\n' "$GUARD_PARAMS"
    local f; for f in "$@"; do
      [ -e "$f" ] && printf 'input\t%s\tmtime=%s\tbytes=%s\n' "$f" "$(_g_mtime "$f")" "$(_g_bytes "$f")"
    done
  } >> "$p"
}

guard_summary() {
  local total=$((_g_run + _g_skip + _g_fail + _g_na))
  echo
  echo "GUARD_SUMMARY stage=${GUARD_LABEL} run=${_g_run} skip=${_g_skip} fail=${_g_fail} na=${_g_na} total=${total}"
  echo "==== summary (${GUARD_LABEL}) ===="
  echo "  recomputed : ${_g_run}"
  echo "  kept       : ${_g_skip}"
  echo "  failed     : ${_g_fail}"
  echo "  not applic.: ${_g_na}"
  local bad=0
  if [ "$_g_fail" -gt 0 ]; then
    echo "** ${_g_fail} failure(s). Check the logs."; bad=1; fi
  if [ "$total" -eq 0 ]; then
    echo "** nothing was processed. Check the location and conditions of the inputs."; bad=1; fi
  if [ "$_g_run" -eq 0 ] && [ "$_g_skip" -gt 0 ]; then
    if [ "$GUARD_ALLOW_ALL_SKIP" = "1" ]; then
      echo "(all up to date, nothing recomputed; allowed by GUARD_ALLOW_ALL_SKIP=1)"
    elif [ "${DRY:-0}" = "1" ]; then
      echo "** --dry recomputed nothing (all ${_g_skip} skipped). Empty the work directory or set FORCE=1."
      bad=1
    else
      echo "** nothing recomputed (all ${_g_skip} skipped) = treated as kept."
      [ "$bad" -eq 0 ] && bad=64
    fi
  fi
  return $bad
}
