#!/bin/bash
#SBATCH --job-name=IS91_find
#SBATCH --account=def-burrusvi
#SBATCH --array=1-96
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --partition=bio
#SBATCH --output=logs/find_%A_%a.out

set -euo pipefail
module load python/3

export IS91_FLANK=3000        # longueur des flancs cartographies
export IS91_MIN_SEEDS=20      # v4: en-dessous, le flanc est marque "cartographie faible"
export IS91_MIN_COV_PART=0.45 # v4: seuil de la passe basse stringence (extremites tronquees)

BASE=/net/nfs-bio/jbod2/def-burrusvi/20261120_IS91_sequencing
PROG=/net/nfs-bio/jbod2/def-burrusvi/programs/burrus_lab/analyse_IS_seq
cd "$BASE"
mkdir -p analysis/is91 analysis/mu logs

[[ -s analysis/contig_assignment_meta.tsv ]] || { echo "lancer 01c_merge_assign.sh d'abord" >&2; exit 1; }

BC=$(printf "barcode%02d" "$SLURM_ARRAY_TASK_ID")
QUERY=data/long_read/${BC}.fa
[[ -s "$QUERY" ]] || { echo "absent: $QUERY" >&2; exit 0; }

python3 "$PROG/find_IS91.py" "$BC" "$QUERY" > analysis/is91/${BC}.tsv
