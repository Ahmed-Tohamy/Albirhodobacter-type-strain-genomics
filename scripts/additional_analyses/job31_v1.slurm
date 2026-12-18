#!/bin/bash
#SBATCH --job-name=job31_ani_unmapped
#SBATCH --partition=single
#SBATCH --account=loni_moelab26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH --output=/work/tohamy/bmc_revision_v1/logs/%x_%j.out
#SBATCH --error=/work/tohamy/bmc_revision_v1/logs/%x_%j.err

W=/work/tohamy/bmc_revision_v1
J=$W/job31_v1
ENV=/work/tohamy/miniconda/envs
AM=$W/job12_v1/sets/Amarinus_three_replicons.fna
FOUR=$W/job12_v1/sets/Aconfluentis_four_large_replicons.fna
SIX=$W/job12_v1/sets/Aconfluentis_six_replicons.fna
R=$J/REPORT_job31_v1.txt
cd $J
exec > $R 2>&1
echo "JOB 31 v1, $(date)"

echo
echo "===== 0. INPUT FILES (sequences and total bases)"
for f in $AM $FOUR $SIX; do
  echo "$f  sequences=$(grep -c '>' $f)  bases=$(grep -v '>' $f | tr -d '\n' | wc -c)"
done

echo
echo "===== 1. ANIm BY DNADIFF (ref then query). FOUR = control, must match Table S12"
( export PATH=$ENV/mummer_env/bin:$PATH
  mkdir -p dnadiff; cd dnadiff
  run() { dnadiff -p $1 $2 $3 > $1.log 2>&1
          echo "--- $1"
          grep -m1 "^TotalBases" $1.report
          grep -m1 "^AlignedBases" $1.report
          grep -m1 "^AvgIdentity" $1.report
          grep -A12 "^\[Alignments\]" $1.report | grep -m1 "^1-to-1"
          grep -E "^(TotalSNPs|TotalIndels|Inversions|Relocations|Translocations)" $1.report ; }
  run mari_vs_conf_FOUR $AM $FOUR
  run conf_FOUR_vs_mari $FOUR $AM
  run mari_vs_conf_SIX  $AM $SIX
  run conf_SIX_vs_mari  $SIX $AM )

echo
echo "===== 2. SKANI. FOUR = control, must match Table S13 (94.44)"
SK=$ENV/gtdbtk271_env/bin/skani
$SK --version
echo "--- four replicons"; $SK dist $AM $FOUR 2>/dev/null
echo "--- six replicons";  $SK dist $AM $SIX 2>/dev/null

echo
echo "===== 3. FLAGSTAT OF READS ON THE FIRST ASSEMBLIES (job 1, before)"
for f in $W/job1_coverage_v1/*.flagstat.txt; do echo "--- $f"; grep -E "primary$|primary mapped" $f; done

SAM=$(for s in $ENV/*/bin/samtools; do echo "$($s --version 2>/dev/null | head -1 | awk '{print $2}') $s"; done | sort -V | tail -1 | awk '{print $2}')
echo
echo "===== 4. FLAGSTAT OF ALL READS ON SIX REPLICONS (job 6 BAM files, after)"
echo "samtools used: $SAM  $($SAM --version | head -1)"
for b in ill6 ont6; do
  echo "--- $b.bam"
  $SAM flagstat -@ 8 $W/job6_v1/$b.bam | grep -E "primary$|primary mapped"
  $SAM view -@ 8 -F 0x900 $W/job6_v1/$b.bam | awk '{n++; L=length($10); t+=L; if (and($2,4)) {u++; ub+=L}} END {printf "primary reads %d  unmapped %d (%.3f%%)  bases %d  unmapped bases %d (%.3f%%)\n", n, u, 100*u/n, t, ub, 100*ub/t}'
done

echo
echo "===== 5. A. CONFLUENTIS ILLUMINA READS STILL UNMAPPED ON SIX REPLICONS"
B=$W/job6_v1/ill6.bam
echo "reads unmapped: $($SAM view -c -f 4 -F 0x900 $B)"
echo "reads in pairs with both mates unmapped: $($SAM view -c -f 12 -F 0x900 $B)"
echo "reads unmapped with the mate mapped: $($SAM view -c -f 4 -F 0x908 $B)"
$SAM view -@ 8 -f 4 -F 0x900 $B | cut -f1 > names_tmp.txt
$SAM view -@ 8 -f 8 -F 0x900 $B | cut -f1 >> names_tmp.txt
sort -u names_tmp.txt > residual_names.txt; rm names_tmp.txt
echo "read pairs with one or both mates unmapped: $(wc -l < residual_names.txt)"
$SAM view -@ 8 -b -N residual_names.txt $B | $SAM collate -@ 8 -u -O - collate_tmp | $SAM fastq -@ 8 -F 0x900 -n -1 residual_R1.fq.gz -2 residual_R2.fq.gz -0 /dev/null -s residual_single.fq.gz - 
echo "pairs written: $(zcat residual_R1.fq.gz | awk 'NR%4==1' | wc -l)"

echo
echo "===== 6. KRAKEN2 OF THOSE READ PAIRS"
DB=$(find /work/tohamy/databases -maxdepth 3 -name hash.k2d 2>/dev/null | head -1 | xargs -r dirname)
echo "database: $DB"
if [ -n "$DB" ]; then
  $ENV/kraken2_env/bin/kraken2 --db $DB --threads 16 --paired --report kraken_residual.report --output /dev/null residual_R1.fq.gz residual_R2.fq.gz 2> kraken.log
  tail -3 kraken.log
  echo "percent, reads, rank, name (unclassified, then the 15 largest genera)"
  awk -F'\t' '$4=="U"{print $1"\t"$2"\t"$4"\t"$6}' kraken_residual.report
  awk -F'\t' '$4=="G"{gsub(/^ +/,"",$6); print $1"\t"$2"\t"$4"\t"$6}' kraken_residual.report | sort -t$'\t' -k1,1nr | head -15
else
  echo "NO KRAKEN2 DATABASE FOUND, step skipped"
fi

echo
echo "===== 7. UNICYCLER ASSEMBLY OF THOSE READ PAIRS (short-read mode)"
( export PATH=$ENV/unicycler_env/bin:$PATH
  rm -rf unicycler_residual
  unicycler -1 residual_R1.fq.gz -2 residual_R2.fq.gz -o unicycler_residual -t 16 > unicycler.log 2>&1 || echo "unicycler ended with an error, see $J/unicycler.log" )
if [ -s unicycler_residual/assembly.fasta ]; then
  echo "contigs: $(grep -c '>' unicycler_residual/assembly.fasta)"
  echo "contigs of 1 kb or more (header gives length, depth and circular=true when circular):"
  grep ">" unicycler_residual/assembly.fasta | awk '{for(i=1;i<=NF;i++) if($i ~ /^length=/){split($i,a,"="); if(a[2]>=1000) print}}' | head -40
  echo "circular contigs: $(grep -c 'circular=true' unicycler_residual/assembly.fasta)"
else
  echo "NO CONTIG WAS ASSEMBLED"
  tail -15 unicycler.log
fi

echo
echo "===== 8. JOB 21 (how the reference rows of Table S12 were made)"
ls -l $W/job21_v1 | head -40
head -70 $W/job21_v1/REPORT_job21_v1.txt

echo
echo "JOB 31 DONE, $(date)"
