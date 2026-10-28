#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

# Each tag identifies one launcher, including the baseline and OT variants.
TAGS=(
    bayesprism dissect mead music omics quasar rna_sieve scaden tape
    dissect_baseline tape_no_adaptation omics_ot
)
SCRIPTS=(
    bayesprism_real.sbatch
    dissect_real.sbatch
    mead_real.sbatch
    run_music_hpc_real.sbatch
    omics_real.sbatch
    run_quasar_real.sbatch
    rna_sieve_real.sbatch
    scaden_real.sbatch
    tape_realbulk.sbatch
    dissect_tape_baseline/run_dissect_baseline.sbatch
    dissect_tape_baseline/run_tape_real.sbatch
    omics_ot_influence/omics_ot.sbatch
)

usage() {
    cat <<'HELP'
Usage: run_all_real.sh [--dry-run] [exclude TAG ...]

Submit all real-bulk methods, including both baseline runs and the OT sweep.
Exclusions select individual launchers; variants have their own tags.

Tags:
  bayesprism dissect mead music omics quasar rna_sieve scaden tape
  dissect_baseline tape_no_adaptation omics_ot

Examples:
  ./run_all_real.sh
  ./run_all_real.sh exclude quasar
  ./run_all_real.sh exclude quasar tape tape_no_adaptation
  ./run_all_real.sh --dry-run exclude omics_ot
  OVERWRITE=TRUE ./run_all_real.sh exclude quasar

Options:
  exclude, --exclude TAG ...  Omit the named launchers.
  --dry-run                  Print submissions without calling sbatch.
  -h, --help                 Show this help.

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
                for tag in "${TAGS[@]}"; do
                    if [[ "$1" == "$tag" ]]; then
                        found=true
                        break
                    fi
                done
                "$found" || fail "Unknown exclusion '$1'. Use --help to see the tags."
                EXCLUDED["$1"]=1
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
