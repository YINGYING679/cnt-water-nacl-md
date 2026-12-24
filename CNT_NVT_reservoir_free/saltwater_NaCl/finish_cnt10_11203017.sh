#!/bin/bash
#SBATCH --job-name=cnt10_summary_11203017
#SBATCH --time=00:05:00
#SBATCH --mem=512M
#SBATCH --mail-type=END,FAIL
#SBATCH --output=cnt10_summary_%j.log
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/saltwater_NaCl
if [[ ${1:-} == --submit ]]; then
    email=${2:?Supply the recipient FU email address}
    [[ "$email" =~ ^[a-zA-Z0-9._+-]+@([a-zA-Z0-9-]+\.)*fu-berlin\.de$ ]] || exit 2
    exec sbatch --dependency=afterany:11203017 --mail-user="$email" finish_cnt10_11203017.sh
fi
python3 summarize_cnt10_six.py
if grep -q awaiting_summary cnt10_six.csv; then
    echo "Missing results in cnt10_six.csv"
    exit 1
fi
echo "All six summaries present in cnt10_six.csv"
