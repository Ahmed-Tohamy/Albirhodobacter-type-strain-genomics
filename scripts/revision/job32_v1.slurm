#!/bin/bash
#SBATCH --job-name=job32_six_rows
#SBATCH --partition=single
#SBATCH --account=loni_moelab26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --time=03:00:00
#SBATCH --output=/work/tohamy/bmc_revision_v1/logs/%x_%j.out
#SBATCH --error=/work/tohamy/bmc_revision_v1/logs/%x_%j.err

W=/work/tohamy/bmc_revision_v1
J=$W/job32_v1
ENV=/work/tohamy/miniconda/envs
FOUR=$W/job12_v1/sets/Aconfluentis_four_large_replicons.fna
SIX=$W/job12_v1/sets/Aconfluentis_six_replicons.fna
SK=$ENV/gtdbtk271_env/bin/skani
R=$J/REPORT_job32_v1.txt
cd $J
exec > $R 2>&1
export PATH=$ENV/mummer_env/bin:$PATH
echo "JOB 32 v1, $(date)"

echo
echo "===== 1. OLD DNADIFF REPORTS MADE WITH FOUR REPLICONS (4,574,439 bp), REDONE WITH SIX"
find /work/tohamy/albirhodobacter_genomes_2026 $W -name "*.report" -not -path "$J/*" -not -path "$W/job31_v1/*" 2>/dev/null > all_reports.txt
echo "dnadiff style report files found: $(wc -l < all_reports.txt)"
: > done_keys.txt
: > others.txt
printf "n\tconf_is\told_ANIm\tnew_ANIm\told_aligned_ref\tnew_aligned_ref\told_aligned_qry\tnew_aligned_qry\tother_genome\told_report\n" > dnadiff_six_table.tsv
n=0
while read rep; do
  tb=$(grep -m1 "^TotalBases" "$rep") || continue
  t1=$(echo $tb | awk '{print $2}'); t2=$(echo $tb | awk '{print $3}')
  [ "$t1" = "4574439" ] || [ "$t2" = "4574439" ] || continue
  ref=$(head -1 "$rep" | awk '{print $1}'); qry=$(head -1 "$rep" | awk '{print $2}')
  if [ "$t1" = "4574439" ]; then other=$qry; side=ref; else other=$ref; side=query; fi
  grep -qxF "$side $other" done_keys.txt && continue
  echo "$side $other" >> done_keys.txt
  n=$((n+1))
  if [ ! -s "$other" ]; then echo "SKIP $n: genome file not found: $other   (named in $rep)"; continue; fi
  echo "$other" >> others.txt
  if [ "$side" = "ref" ]; then dnadiff -p d$n $SIX "$other" > d$n.log 2>&1; else dnadiff -p d$n "$other" $SIX > d$n.log 2>&1; fi
  oa=$(grep -m1 "^AvgIdentity" "$rep" | awk '{print $2}'); na=$(grep -m1 "^AvgIdentity" d$n.report | awk '{print $2}')
  oal=$(grep -m1 "^AlignedBases" "$rep"); nal=$(grep -m1 "^AlignedBases" d$n.report)
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $n $side $oa $na $(echo $oal | awk '{print $2}') $(echo $nal | awk '{print $2}') $(echo $oal | awk '{print $3}') $(echo $nal | awk '{print $3}') "$other" "$rep" >> dnadiff_six_table.tsv
done < all_reports.txt
echo "comparisons redone: $(($(wc -l < dnadiff_six_table.tsv)-1))"
echo "columns: n | A. confluentis is | old ANIm | new ANIm | old aligned ref | new aligned ref | old aligned query | new aligned query | other genome"
awk -F'\t' 'NR>1 {m=split($9,a,"/"); print $1" | "$2" | "$3" | "$4" | "$5" | "$6" | "$7" | "$8" | "a[m]}' dnadiff_six_table.tsv
echo "largest change in ANIm between old and new: $(awk -F'\t' 'NR>1 {d=$4-$3; if (d<0) d=-d; if (d>x) x=d} END {printf "%.4f", x}' dnadiff_six_table.tsv)"

echo
echo "===== 2. SKANI AGAINST THE SAME GENOMES (four = control, six = new)"
$SK --version
sort -u others.txt > others_unique.txt
while read g; do
  b=$(basename "$g")
  f=$($SK dist $FOUR "$g" 2>/dev/null | tail -n +2 | cut -f3-5 | tr '\t' ' ')
  s=$($SK dist $SIX "$g" 2>/dev/null | tail -n +2 | cut -f3-5 | tr '\t' ' ')
  echo "$b | four: ${f:-no value} | six: ${s:-no value}   (ANI, aligned fraction of reference, aligned fraction of query)"
  case "$g" in *042466415*|*R86504*|*JAXHCH*)
    fs=$($SK dist --slow $FOUR "$g" 2>/dev/null | tail -n +2 | cut -f3-5 | tr '\t' ' ')
    ss=$($SK dist --slow $SIX "$g" 2>/dev/null | tail -n +2 | cut -f3-5 | tr '\t' ' ')
    echo "$b SLOW | four: ${fs:-no value} | six: ${ss:-no value}";;
  esac
done < others_unique.txt

echo
echo "===== 3. PLASMIDS 3 AND 4 AGAINST THE OTHER A. CONFLUENTIS REPLICONS, NUCMER (blocks of 200 bp or more)"
P=$W/job21_v1
for q in Ac_plasmid_3_12kb Ac_plasmid_4_9kb; do
  for t in Ac_chromosome Ac_chromid Ac_plasmid_1_194kb Ac_plasmid_2_98kb; do
    nucmer --maxmatch -p nm_${q}_${t} $P/$t.fa $P/$q.fa > /dev/null 2>&1
    echo "--- $q on $t  (target start, target end, plasmid start, plasmid end, target length, plasmid length, identity)"
    show-coords -rclTH nm_${q}_${t}.delta | awk -F'\t' '$5>=200 {print "   "$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7}'
  done
done
echo "--- where the manuscript numbers (2,740 bp at 99.96 percent; 933 bp at 99.1 percent) appear in older reports"
grep -n -E "2740|2,740|99\.96|933 bp| 933 |99\.1[^0-9]" $W/job*_v1/REPORT_*.txt 2>/dev/null | cut -c1-240 | head -20

echo
echo "===== 4. THE TWO LEFTOVER CONTIGS OF JOB 31, KRAKEN2"
DB=/work/tohamy/databases/kraken2_standard16_20260226
$ENV/kraken2_env/bin/kraken2 --db $DB --threads 4 --use-names --output kraken_contigs.txt $W/job31_v1/unicycler_residual/assembly.fasta 2> kraken_contigs.log
cut -f1-4 kraken_contigs.txt

echo
echo "JOB 32 DONE, $(date)"
