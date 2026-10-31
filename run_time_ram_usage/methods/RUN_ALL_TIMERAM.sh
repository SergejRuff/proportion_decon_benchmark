#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export OVERWRITE="${OVERWRITE:-FALSE}"

TAGS=(
    bayesprism music mead rna_sieve
    dissect_python dissect_r omicstweezer_python omicstweezer_r
    scaden_python scaden_r
    tape_overall_python tape_overall_r tape_highres_python tape_highres_r
)
METHOD_FAMILIES=(
    bayesprism music mead rna_sieve
    dissect dissect omicstweezer omicstweezer
    scaden scaden tape tape tape tape
)
SCRIPTS=(
    run_bayes_time.sbatch music_time_ram.sbatch run_mead_time.sbatch run_rna_sieve.sbatch
    run_dissect_python_time.sbatch run_dissect_r_time.sbatch
    run_omicstweezer_python.sbatch run_omicstweezerR_time.sbatch
    run_scaden_python.sbatch run_scadenR_time.sbatch
    run_tape_py_overall.sbatch run_tapeR_overall.sbatch
    run_tape_high_res_py.sbatch run_tapeR_highres.sbatch
)

usage() {
    cat <<'HELP'
Usage: RUN_ALL_TIMERAM.sh [--dry-run] [exclude TAG ...]

Submit all 14 time/RAM method arrays. Each task is one size and repetition.
Deep-learning arrays: 20 conditions x 3 repetitions = 60 tasks each.
Reference-method arrays: 10 test sizes x 3 repetitions = 30 tasks each.
All 14 arrays together: 720 tasks before exclusions or completed-run skips.

Exclude a whole method:
  bayesprism music mead rna_sieve dissect omics scaden tape

Exclude an individual implementation or TAPE mode:
  dissect_python dissect_r omicstweezer_python omicstweezer_r
  scaden_python scaden_r tape_overall tape_highres
  tape_overall_python tape_overall_r tape_highres_python tape_highres_r

Launcher filenames (with or without .sbatch) are also accepted.
Aliases: omics = omicstweezer; rna / rnasieve = rna_sieve.

Examples:
  ./RUN_ALL_TIMERAM.sh
  ./RUN_ALL_TIMERAM.sh exclude tape
  ./RUN_ALL_TIMERAM.sh exclude bayesprism scaden_r tape_highres
  ./RUN_ALL_TIMERAM.sh --dry-run exclude omics
  OVERWRITE=TRUE ./RUN_ALL_TIMERAM.sh exclude tape

OVERWRITE defaults to FALSE: keep successful completed repetitions and run
missing/failed ones. TRUE replaces existing measurements.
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
    if "$DRY_RUN"; then
        printf '[%s] OVERWRITE=%q sbatch %q\n' "${TAGS[i]}" "$OVERWRITE" "$script"
    else
        printf 'Submitting %s (OVERWRITE=%s)\n' "${TAGS[i]}" "$OVERWRITE"
        if sbatch "$script"; then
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
