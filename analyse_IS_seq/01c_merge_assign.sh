#!/bin/bash
#SBATCH --job-name=IS91_mergeassign
#SBATCH --account=def-burrusvi
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --partition=bio
#SBATCH --output=logs/mergeassign_%j.out
#
# ETAPE MANQUANTE dans le pipeline d'origine : 01b ecrit analysis/assign/<BC>.tsv
# sans en-tete, mais find_IS91.py lit analysis/contig_assignment_meta.tsv avec
# un en-tete (barcode / contig / assignation).  Sans ce fichier, assignation et
# on_target valaient NA partout et summarize_IS91.py retombait silencieusement
# sur TOUS les evenements, cible attendue ou non.

set -euo pipefail
export LC_ALL=C
module load python/3

BASE=/net/nfs-bio/jbod2/def-burrusvi/20261120_IS91_sequencing
PROG=/net/nfs-bio/jbod2/def-burrusvi/programs/burrus_lab/analyse_IS_seq
cd "$BASE"

# en-tete reconstruit a partir de l'ordre des references de 01a
COVS=$(awk '{printf "\tcov_%s", $1}' analysis/db/labels.txt)
{
  printf "barcode\tcontig\tcontig_len%s\tassignation\tbest_ref_label\tref_id\tref_start\tref_end\tref_strand\tplus_frac\tcontig_start\tcontig_end\tn_hsp\n" "$COVS"
  cat analysis/assign/barcode*.tsv
} > analysis/contig_assignment.tsv

python3 "$PROG/merge_metadata.py" analysis/samples.tsv analysis/contig_assignment.tsv \
    > analysis/contig_assignment_meta.tsv

n=$(( $(wc -l < analysis/contig_assignment_meta.tsv) - 1 ))
echo "contig_assignment_meta.tsv : $n contigs"
awk -F'\t' 'NR>1{c[$(NF)]++} END{for(k in c) print "  on_target="k": "c[k]}' analysis/contig_assignment_meta.tsv
