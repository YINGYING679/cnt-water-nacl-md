#!/bin/bash
#SBATCH --job-name=cnt1010_8nm_10ns
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-gpu=6
#SBATCH --gres=gpu:1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=04:00:00
#SBATCH --partition=gpu

set +u
source /etc/profile
set -eo pipefail

module purge
# GMXRC can reference unset variables and optional shell completions.
if ! module load gromacs/single/cuda/2025.1; then
    printf 'Could not load the GROMACS CUDA module.\n' >&2
    exit 1
fi
set -u

NVT_DIR="${SLURM_SUBMIT_DIR}"
ROOT_DIR="$(dirname "${NVT_DIR}")"
WORKSPACE_DIR="$(cd "${ROOT_DIR}/../../.." && pwd)"
VENV_PYTHON="${WORKSPACE_DIR}/gmx_builder_env/bin/python"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_GPU:-6}"

pme_options=()
analysis_options=()
case "${1:-}" in
    "") ;;
    -notunepme)
        pme_options=(-notunepme)
        analysis_options=(--expected-rcoulomb 0.9)
        ;;
    *) printf 'Unknown run option: %s\n' "$1" >&2; exit 2 ;;
esac

cd "${NVT_DIR}"
analysis_from_ns=${CNT_NVT_ANALYSIS_FROM_NS:-5}
analysis_end_ns=10
analysis_block_ns=1
case "${2:-}" in
    "") ;;
    --extend-to-50ns)
        if [[ "${1:-}" != -notunepme || ! -s nvt.cpt || ! -s nvt.tpr ]]; then
            printf 'The 50 ns extension requires -notunepme, a checkpoint, and its extended TPR.\n' >&2
            exit 2
        fi
        analysis_from_ns=10
        analysis_end_ns=50
        analysis_block_ns=10
        ;;
    *) printf 'Unknown extension option: %s\n' "$2" >&2; exit 2 ;;
esac

if [[ ! -f nvt.tpr ]]; then
    gmx grompp -f nvt.mdp -c "${ROOT_DIR}/EM/em.gro" \
        -p "${ROOT_DIR}/topol.top" -n "${ROOT_DIR}/index.ndx" \
        -o nvt.tpr -po nvt_mdout.mdp
fi

run_nvt() {
    gmx mdrun -s nvt.tpr -deffnm nvt \
        -nb gpu -pme gpu -ntmpi 1 -ntomp "${OMP_NUM_THREADS}" -cpt 15 -maxh 3.5 \
        "${pme_options[@]}" "$@"
}

if [[ -f nvt.cpt ]]; then
    run_nvt -cpi nvt.cpt -append
else
    run_nvt
fi

gmx check -f nvt.xtc > trajectory_check.txt 2>&1
"${VENV_PYTHON}" "${ROOT_DIR}/analyze.py" --nvt-dir "${NVT_DIR}" \
    --from-ns "${analysis_from_ns}" --end-ns "${analysis_end_ns}" \
    --block-ns "${analysis_block_ns}" "${analysis_options[@]}"
if [[ ! -s analysis/summary.json ]]; then
    exit 1
fi
analysis_label="${analysis_from_ns}_${analysis_end_ns}ns"
printf 'Temperature\n0\n' | gmx energy -f nvt.edr -b "$(( analysis_from_ns * 1000 ))" \
    -o "analysis/temperature_${analysis_label}.xvg" > "analysis/temperature_${analysis_label}.txt" 2>&1
