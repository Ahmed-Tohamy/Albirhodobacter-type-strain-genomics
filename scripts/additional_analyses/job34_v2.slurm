#!/bin/bash
#SBATCH --job-name=job34_v2_compare
#SBATCH --partition=single
#SBATCH --account=loni_moelab26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
#SBATCH --output=/work/tohamy/bmc_revision_v1/logs/%x_%j.out
#SBATCH --error=/work/tohamy/bmc_revision_v1/logs/%x_%j.err
# Job 34 v2 (18 Dec 2026). Only the parts that failed in v1 (Parts 1 and 2), plus coding density and the depth numbers for Table S51.
W=/work/tohamy/bmc_revision_v1
J=$W/job34_v1
ENV=/work/tohamy/miniconda/envs
PY=/work/tohamy/miniconda/bin/python3
cd $J
R=$J/REPORT_job34_v2.txt
exec > $R 2>&1
echo "JOB 34 v2, $(date)"
export PATH=$ENV/mummer_env/bin:$ENV/blast_env/bin:$PATH
THREADS=8 $PY $W/job34_helper_v2.py $J/compare || echo "HELPER FAILED, see the lines above"

echo
echo "===== PART 9. MEDIAN READ DEPTH OF EVERY REPLICON (for two new columns of Table S51)"
echo "report files that hold the relative depths of Table S51 (0.59 and 0.63 for Plasmid 2):"
grep -l -E "0\.59 \(0\.57|0\.59.*0\.57.*0\.62" $W/job*_v1/REPORT*.txt $W/job*_v1/*.tsv $W/*.txt 2>/dev/null | head
for f in $(grep -l -E "0\.59 \(0\.57|0\.59.*0\.57.*0\.62" $W/job*_v1/REPORT*.txt $W/job*_v1/*.tsv 2>/dev/null | head -3); do
  echo "--- $f, lines with a median, a depth or a replicon name"
  grep -n -i -E "median|relative|chromosome|chromid|plasmid|cluster_0|contig_" "$f" | grep -i -E "depth|median|relative|cov" | cut -c1-230 | head -70
done
echo
echo "END OF JOB 34 v2, $(date)"
