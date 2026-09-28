#!/bin/bash
# =============================================================================
# mem_sampler.sh <pid> <samples_file> <stop_file> [interval_seconds]
#
# Samples the resident memory (VmRSS) of <pid> plus all of its descendant
# processes (forked workers included, this sampler excluded) every
# [interval_seconds] (default 0.25) and appends "<epoch seconds> <RSS kB>"
# lines to <samples_file>, until <stop_file> exists or <pid> has exited.
#
# Started and stopped by the memory monitor in time_ram_config.R /
# methods/time_ram_config.py; the method scripts turn the samples into the
# peak and mean RAM of each timed phase. Pure bash apart from sleep, so the
# sampler adds no measurable load.
# =============================================================================

pid=$1
out=$2
stop=$3
interval=${4:-0.25}
self=$$

TOTAL=0

tree_rss_kb() {
  local -a queue=("$pid") kids
  local i=0 p key val unit f
  TOTAL=0
  while (( i < ${#queue[@]} )); do
    p=${queue[i]}
    (( i++ ))
    [[ $p == "$self" ]] && continue
    if [[ -r /proc/$p/status ]]; then
      while read -r key val unit; do
        if [[ $key == VmRSS: ]]; then
          (( TOTAL += val ))
          break
        fi
      done < "/proc/$p/status"
    fi
    for f in /proc/"$p"/task/*/children; do
      [[ -r $f ]] || continue
      kids=()
      read -r -a kids < "$f"
      queue+=("${kids[@]}")
    done
  done
}

now() {
  if [[ -n ${EPOCHREALTIME:-} ]]; then
    NOW=${EPOCHREALTIME/,/.}
  else
    NOW=$(date +%s.%N)
  fi
}

: > "$out"
while [[ ! -e $stop && -d /proc/$pid ]]; do
  now
  tree_rss_kb
  printf '%s %s\n' "$NOW" "$TOTAL" >> "$out"
  sleep "$interval"
done
