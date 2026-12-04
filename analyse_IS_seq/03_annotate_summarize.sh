#!/bin/bash
#SBATCH --job-name=IS91_annot
#SBATCH --account=def-burrusvi
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --partition=bio
#SBATCH --output=logs/annot_%j.out

set -euo pipefail
module load python/3

BASE=/net/nfs-bio/jbod2/def-burrusvi/20261120_IS91_sequencing
PROG=/net/nfs-bio/jbod2/def-burrusvi/programs/burrus_lab/analyse_IS_seq
cd "$BASE"
GFF=sequences/GCF_056501015.1_ASM5650101v1_genomic.gff

# 0. GenBank -> GFF pour les replicons annotes sous SnapGene
#    (le seqid doit etre identique au nom de sequence du FASTA correspondant)
for gb in sequences/*.gb; do
    [[ -s "$gb" ]] || continue
    python3 "$PROG/gb2gff.py" "$gb" > "${gb%.gb}.gff"
done
EXTRA=$(ls sequences/*.gff 2>/dev/null | grep -v GCF_ | paste -sd, -)
[[ -n "$EXTRA" ]] && GFF="$GFF,$EXTRA"
echo "GFF utilises : $GFF"

# 1. fusion des tables brutes
{ python3 "$PROG/find_IS91.py" --header; cat analysis/is91/barcode*.tsv; } > analysis/IS91_insertions.tsv
{ python3 "$PROG/find_IS91.py" --header-mu; cat analysis/mu/barcode*.tsv 2>/dev/null || true; } > analysis/IS91_mu.tsv

# 2. annotation : site cible normalise, reclassification, replichore, genes
#    --oric / --ter : facultatif.  Sans eux, oriC et le terminus sont estimes
#    par le minimum / maximum du biais GC cumule.  Verifiez les valeurs
#    affichees dans le log avant d'interpreter les colonnes replichore.
python3 "$PROG/annotate_IS91.py" \
    analysis/IS91_insertions.tsv sequences/ analysis/IS91_insertions_annot.tsv \
    --gff "$GFF"

# 3. tables de synthese
python3 "$PROG/summarize_IS91.py" \
    analysis/IS91_insertions_annot.tsv analysis/samples.tsv analysis/ analysis/IS91_mu.tsv

echo
echo "Sorties :"
ls -la analysis/IS91_*.tsv
