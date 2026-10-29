#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

# Only the requested DISSECT comparison is included; other DISSECT runs are untouched.
TAGS=(
    omics_r omics_python scaden_r scaden_python
    tape_r_overall tape_r_persample tape_python_overall tape_python_persample
    dissect_r
)
GROUPS_BY_TAG=(omics omics scaden scaden tape tape tape tape dissect)
SCRIPTS=(
    omics_tweezer_r/omics_100seed.sbatch
    omics_tweezer_r/omics_10_python.sbatch
    scaden_r_implementation/scaden_r_10seed.sbatch
    scaden_r_implementation/scaden_og_10seed.sbatch
    tape_r/tape_r_run_overall.sbatch
    tape_r/tape_r_run_persample.sbatch
    tape_r/run_tape_10seeds_overall.sbatch
    tape_r/run_tape_og_persample.sbatch
    dissect_r/run_dissect_r_10seeds.sbatch
)

usage() {
    cat <<'HELP'
Usage: run_all_method_r.sh [--dry-run] [exclude TAG_OR_GROUP ...]

Submit the nine configured R/Python comparison arrays (ten datasets each).
Only run_dissect_r_10seeds.sbatch is included from dissect_r.

Groups (exclude every listed variant of that method):
  omics scaden tape dissect

Individual tags:
  omics_r omics_python scaden_r scaden_python dissect_r
  tape_r_overall tape_r_persample tape_python_overall tape_python_persample

You may also exclude a launcher by its filename, with or without .sbatch.

Examples:
  ./run_all_method_r.sh
  ./run_all_method_r.sh exclude scaden
  ./run_all_method_r.sh exclude omics_python tape_r_persample
  ./run_all_method_r.sh --dry-run exclude tape
  OVERWRITE=TRUE ./run_all_method_r.sh exclude dissect

Options:
  exclude, --exclude NAME ...  Omit individual launchers or complete groups.
  --dry-run                   Print submissions without calling sbatch.
  -h, --help                  Show this help.

OVERWRITE defaults to FALSE in the submitted launchers.
HELP
}

fail() {
    printf 'Error: %s\n' "$*" >&2
    exit 1
}

declare -A EXCLUDED=()
DRY_RUN=false

# Validate every argument before submitting any jobs.
while (($#)); do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        --dry-run)
            DRY_RUN=true
            shift
            ;;
        exclude|--exclude)
            shift
            count=0
            while (($#)) && [[ "$1" != --* && "$1" != -h && "$1" != exclude ]]; do
                found=false
                for i in "${!TAGS[@]}"; do
                    filename=${SCRIPTS[i]##*/}
                    if [[ "$1" == "${TAGS[i]}" || "$1" == "${GROUPS_BY_TAG[i]}" ||
                          "$1" == "${SCRIPTS[i]}" || "$1" == "$filename" ||
                          "$1" == "${filename%.sbatch}" ]]; then
                        EXCLUDED["${TAGS[i]}"]=1
                        found=true
                    fi
                done
                "$found" || fail "Unknown exclusion '$1'. Use --help to see the tags."
                count=$((count + 1))
                shift
            done
            ((count > 0)) || fail "exclude requires at least one tag."
            ;;
        *)
            fail "Unknown argument '$1'. Use exclude TAG ... or --help."
            ;;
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
    command -v sbatch >/dev/null 2>&1 || fail "sbatch is not available. Run this on the cluster or use --dry-run."
    # Slurm opens relative log paths before running the batch script.
    mkdir -p "${SCRIPT_DIR}/slurm_logs"
    cd "${SCRIPT_DIR}"
fi

submitted=0
for i in "${SELECTED[@]}"; do
    script="${SCRIPT_DIR}/${SCRIPTS[i]}"
    if "$DRY_RUN"; then
        printf '[%s] sbatch %q\n' "${TAGS[i]}" "$script"
        continue
    fi
    printf 'Submitting %s: %s\n' "${TAGS[i]}" "${SCRIPTS[i]}"
    if sbatch "$script"; then
        submitted=$((submitted + 1))
    else
        fail "Submission failed for ${TAGS[i]}; ${submitted} earlier launchers were submitted. Stopping."
    fi
done

if "$DRY_RUN"; then
    printf 'Dry run: %d launchers selected; no jobs submitted.\n' "${#SELECTED[@]}"
else
    printf 'Submitted %d launchers.\n' "$submitted"
fi
