#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
OVERWRITE_USER="${OVERWRITE:-}"
TAPE_HIGHRES="${TAPE_HIGHRES:-FALSE}"
OVERWRITE_DEFAULT_TRUE=(dissect_python scaden_python tape_overall_python)

TAGS=(
    bayesprism music mead rna_sieve
    dissect_python omicstweezer_python
    scaden_python
    tape_overall_python tape_highres_python
    quasar
)
METHOD_FAMILIES=(
    bayesprism music mead rna_sieve
    dissect omicstweezer
    scaden tape tape
    quasar
)
SCRIPTS=(
    run_bayes_time.sbatch music_time_ram.sbatch run_mead_time.sbatch run_rna_sieve.sbatch
    run_dissect_python_time.sbatch
    run_omicstweezer_python.sbatch
    run_scaden_python.sbatch
    run_tape_py_overall.sbatch
    run_tape_high_res_py.sbatch
    run_quasar_time.sbatch
)

usage() {
    cat <<'HELP'
Usage: RUN_ALL_TIMERAM.sh [--dry-run] [exclude TAG ...]

Submit the time/RAM method arrays. Each task is one size and repetition.
Deep-learning arrays: 20 conditions x 3 repetitions = 60 tasks each.
Reference-method arrays: 10 test sizes x 3 repetitions = 30 tasks each.
Default: 9 arrays (420 tasks); TAPE high-res is off unless TAPE_HIGHRES=TRUE.

Exclude a whole method:
  bayesprism music mead rna_sieve dissect omics scaden tape quasar

Exclude an individual implementation or TAPE mode:
  dissect_python omicstweezer_python scaden_python
  tape_overall tape_highres tape_overall_python tape_highres_python

Launcher filenames (with or without .sbatch) are also accepted.
Aliases: omics = omicstweezer; rna / rnasieve = rna_sieve.

Examples:
  ./RUN_ALL_TIMERAM.sh
  ./RUN_ALL_TIMERAM.sh exclude tape
  ./RUN_ALL_TIMERAM.sh exclude bayesprism tape_highres
  ./RUN_ALL_TIMERAM.sh --dry-run exclude omics
  OVERWRITE=TRUE ./RUN_ALL_TIMERAM.sh exclude tape
  TAPE_HIGHRES=TRUE ./RUN_ALL_TIMERAM.sh

OVERWRITE defaults to TRUE for dissect_python, scaden_python and
tape_overall_python and to FALSE for all others (FALSE keeps successful
completed repetitions and runs missing/failed ones). Setting OVERWRITE
explicitly applies that value to every array.
--dry-run prints commands without submitting; -h / --help shows this help.
HELP
}

fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }
declare -A EXCLUDED=()
DRY_RUN=false

exclude_tag() {
    local requested=${1,,} found=false i script_name
    case "$requested" in
        omics) requested=omicstweezer ;;
        omics_python) requested=omicstweezer_python ;;
        omics_r) requested=omicstweezer_r ;;
        rna|rnasieve) requested=rna_sieve ;;
    esac
    for i in "${!TAGS[@]}"; do
        script_name=${SCRIPTS[i],,}
        if [[ "$requested" == "${TAGS[i]}" || "$requested" == "${METHOD_FAMILIES[i]}" ||
              "$requested" == "$script_name" || "$requested" == "${script_name%.sbatch}" ]] ||
           { [[ "$requested" == tape_overall || "$requested" == tape_highres ]] &&
             [[ "${TAGS[i]}" == "${requested}_"* ]]; }; then
            EXCLUDED["${TAGS[i]}"]=1
            found=true
        fi
    done
    "$found" || fail "Unknown exclusion '$1'. Use --help to see the tags."
}

# Validate all arguments and selected files before submitting any jobs.
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --dry-run) DRY_RUN=true; shift ;;
        exclude|--exclude)
            shift
            count=0
            while (($#)) && [[ "$1" != --* && "$1" != -h && "$1" != exclude ]]; do
                exclude_tag "$1"
                count=$((count + 1))
                shift
            done
            ((count > 0)) || fail "exclude requires at least one tag."
            ;;
        *) fail "Unknown argument '$1'. Use exclude TAG ... or --help." ;;
    esac
done

if [[ "${TAPE_HIGHRES^^}" != TRUE ]]; then
    EXCLUDED[tape_highres_python]=1
fi

overwrite_for() {
    local tag=$1 t
    if [[ -n "$OVERWRITE_USER" ]]; then
        printf '%s' "$OVERWRITE_USER"
        return
    fi
    for t in "${OVERWRITE_DEFAULT_TRUE[@]}"; do
        [[ "$t" == "$tag" ]] && { printf TRUE; return; }
    done
    printf FALSE
}

SELECTED=()
for i in "${!TAGS[@]}"; do
    if [[ -n "${EXCLUDED[${TAGS[i]}]:-}" ]]; then
        printf 'Skipping %s\n' "${TAGS[i]}"
        continue
    fi
    [[ -f "${SCRIPT_DIR}/${SCRIPTS[i]}" ]] || fail "Missing launcher: ${SCRIPTS[i]}"
    SELECTED+=("$i")
done
if ((${#SELECTED[@]} == 0)); then
    printf 'All launchers excluded; no jobs submitted.\n'
    exit 0
fi
if ! "$DRY_RUN"; then
    command -v sbatch >/dev/null 2>&1 || fail "sbatch is unavailable. Run on the cluster or use --dry-run."
fi

submitted=0
for i in "${SELECTED[@]}"; do
    script="${SCRIPT_DIR}/${SCRIPTS[i]}"
    ow=$(overwrite_for "${TAGS[i]}")
    if "$DRY_RUN"; then
        printf '[%s] OVERWRITE=%q sbatch %q\n' "${TAGS[i]}" "$ow" "$script"
    else
        printf 'Submitting %s (OVERWRITE=%s)\n' "${TAGS[i]}" "$ow"
        if OVERWRITE="$ow" sbatch --export=ALL "$script"; then
            submitted=$((submitted + 1))
        else
            fail "Submission failed for ${TAGS[i]}; ${submitted} earlier arrays were submitted. Stopping."
        fi
    fi
done
if "$DRY_RUN"; then
    printf 'Dry run: %d launchers selected; no jobs submitted.\n' "${#SELECTED[@]}"
else
    printf 'Submitted %d arrays.\n' "$submitted"
fi
