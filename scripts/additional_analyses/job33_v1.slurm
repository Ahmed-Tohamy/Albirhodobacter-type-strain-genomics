#!/bin/bash
#SBATCH --job-name=job33_final_checks
#SBATCH --partition=single
#SBATCH --account=loni_moelab26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --output=/work/tohamy/bmc_revision_v1/logs/%x_%j.out
#SBATCH --error=/work/tohamy/bmc_revision_v1/logs/%x_%j.err

W=/work/tohamy/bmc_revision_v1
J=$W/job33_v1
ENV=/work/tohamy/miniconda/envs
R=$J/REPORT_job33_v1.txt
cd $J
exec > $R 2>&1
echo "JOB 33 v1, $(date)"
A=$W/job12_v1/bakta_small/small.gff3
B=$W/job15_v1/bakta_small_v2/small_v2.gff3

echo
echo "===== 1. THE TWO BAKTA RUNS OF THE SMALL PLASMIDS"
ls -l $W/job12_v1/bakta_small/ $W/job15_v1/bakta_small_v2/
for f in $A $B; do
  echo "--- $f"
  grep "^##sequence-region" $f
  awk '/^##FASTA/{p=1;next} p' $f | awk '/^>/{if(n)print n, length(s); n=$1; s=""; next} {s=s $0} END{print n, length(s)}' 
  echo "sequence checksum: $(awk '/^##FASTA/{p=1;next} p && !/^>/' $f | tr -d '\n' | md5sum | cut -d' ' -f1)"
done
echo "--- CDS of run 1 (job 12): contig start end strand product"
awk -F'\t' '$3=="CDS" {p=$9; sub(/.*product=/,"",p); sub(/;.*/,"",p); print $1, $4, $5, $7, p}' $A
echo "--- CDS of run 2 (job 15, final): contig start end strand locus tag product"
awk -F'\t' '$3=="CDS" {p=$9; sub(/.*product=/,"",p); sub(/;.*/,"",p); l=$9; sub(/.*locus_tag=/,"",l); sub(/;.*/,"",l); print $1, $4, $5, $7, l, p}' $B

echo
echo "===== 2. FIGURE 2 WITH THE FINAL ANNOTATION (version 10, same drawing code as version 9)"
cd $W
/work/tohamy/miniconda/bin/python3 - <<'PYEOF'
s = open("fig2_v9.py").read()
old = 'SMALL_DIR = Path("/work/tohamy/bmc_revision_v1/job12_v1/bakta_small")'
new = 'SMALL_DIR = Path("/work/tohamy/bmc_revision_v1/job15_v1/bakta_small_v2")'
assert s.count(old) == 1, "STOP: SMALL_DIR line not found in fig2_v9.py"
s = s.replace(old, new)
s = s.replace("Figure 2 v9", "Figure 2 v10 (v9 with the final Bakta annotation of Plasmids 3 and 4, job 15)", 1)
s = s.replace("fig2_v9_codon_usage_table", "fig2_v10_codon_usage_table")
open("fig2_v10.py", "w").write(s)
print("wrote fig2_v10.py")
PYEOF
export PROJECT_ROOT=/work/tohamy/albirhodobacter_genomes_2026
export ORTHO_TSVS=$W/job23_v1/ortho_out/Results_Nov28/Orthogroups/Orthogroups.tsv
$ENV/figures_env/bin/python fig2_v10.py $W/job30_v1/figures/Figure_2_v10.png 2>&1 | grep -v findfont
echo "--- version 9 table, for comparison"
cat $W/job30_v1/figures/fig2_v9_codon_usage_table.tsv
cd $J

echo
echo "===== 3. SKANI 0.3.1 (the version named in the Methods)"
SK=$ENV/gtdbtk_env/bin/skani
$SK --version
G=/ddnB/work/tohamy/albirhodobacter_genomes_2026/08_taxonomy/phylo_2026/ani/genomes
R86=$G/Albirhodobacter_sp_R86504_GCF_042466415.1.fasta
MAG=$(grep "GCA_048262715" $W/job32_v1/dnadiff_six_table.tsv | head -1 | cut -f9)
AM=$W/job12_v1/sets/Amarinus_three_replicons.fna
FOUR=$W/job12_v1/sets/Aconfluentis_four_large_replicons.fna
SIX=$W/job12_v1/sets/Aconfluentis_six_replicons.fna
one() { echo "$1 | $($SK dist $2 $3 $4 2>/dev/null | tail -n +2 | cut -f3-5 | tr '\t' ' ')"; }
echo "values are: ANI, aligned fraction of the second genome, aligned fraction of the first genome"
one "A. confluentis four, A. marinus (S13: 94.44 79.73 65.88)" "" $FOUR $AM
one "A. confluentis six, A. marinus" "" $SIX $AM
one "A. confluentis four, MAG (S11: 98.53)" "" $FOUR $MAG
one "A. confluentis six, MAG" "" $SIX $MAG
one "A. confluentis four, R86504 slow (S43: 80.7 35.88 27.36)" "--slow" $FOUR $R86
one "A. confluentis six, R86504 slow" "--slow" $SIX $R86
one "A. marinus, R86504 slow (S43: 80.66 35.56 32.82)" "--slow" $AM $R86
one "A. confluentis four, R86504 min-af 1 (S43 unfiltered: 82.01 8.1 6.17)" "--min-af 1" $FOUR $R86
one "A. confluentis six, R86504 min-af 1" "--min-af 1" $SIX $R86
one "A. marinus, R86504 min-af 1 (S43 unfiltered: 81.06 7.76 7.17)" "--min-af 1" $AM $R86

echo
echo "===== 4. READ DEPTH OF PLASMIDS 3 AND 4 ON THE SIX REPLICON MAPPING (for Table S8)"
SAM=$(for s in $ENV/*/bin/samtools; do echo "$($s --version 2>/dev/null | head -1 | awk '{print $2}') $s"; done | sort -V | tail -1 | awk '{print $2}')
echo "samtools: $($SAM --version | head -1)"
stats() { sort -n | awk '{a[NR]=$1; s+=$1; q+=$1*$1; if($1>0)c++} END {m=s/NR; sd=sqrt(q/NR-m*m); med=(NR%2)?a[(NR+1)/2]:(a[NR/2]+a[NR/2+1])/2; printf "positions %d  median %.1f  mean %.1f  SD %.1f  CV %.3f  breadth %.2f%%\n", NR, med, m, sd, sd/m, 100*c/NR}'; }
for set in "ill6 -Q 20 Illumina_mapq20" "ill6 -Q 0 Illumina_all" "ont6 -Q 0 Nanopore_all"; do
  set -- $set
  echo "--- $4"
  for c in cluster_001_consensus small_plasmid_A small_plasmid_B; do
    printf "%s  " $c
    $SAM depth -a $2 $3 -r $c $W/job6_v1/$1.bam | cut -f3 | stats
  done
done
echo "paper values to compare: Plasmid 3 (small_plasmid_A) Illumina 6.8, Nanopore 0.55; Plasmid 4 (small_plasmid_B) Illumina 8.2, Nanopore 0.33 (ratio of plasmid median to chromosome median)"

echo
echo "===== 5. BAKTA SUMMARY OF THE SMALL PLASMIDS (final run), for Table S2"
cat $W/job15_v1/bakta_small_v2/*.txt 2>/dev/null | head -60

echo
echo "JOB 33 DONE, $(date)"
