#!/bin/bash
#SBATCH --job-name=job34_small_plasmids
#SBATCH --partition=single
#SBATCH --account=loni_moelab26
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=03:00:00
#SBATCH --output=/work/tohamy/bmc_revision_v1/logs/%x_%j.out
#SBATCH --error=/work/tohamy/bmc_revision_v1/logs/%x_%j.err
# Job 34 v1 (17 Dec 2026). What is still missing for Plasmids 3 and 4, plus the gene list for Reviewer 3.
W=/work/tohamy/bmc_revision_v1
J=$W/job34_v1
P=/work/tohamy/albirhodobacter_genomes_2026
ENV=/work/tohamy/miniconda/envs
PY=/work/tohamy/miniconda/bin/python3
SM=$W/job15_v1/bakta_small_v2
BASEPATH=$PATH
mkdir -p $J && cd $J
R=$J/REPORT_job34_v1.txt
exec > $R 2>&1
echo "JOB 34 v1, $(date)"
echo "small plasmid files: $(grep -c '>' $SM/small_v2.fna) sequences, $(grep -c '>' $SM/small_v2.faa) proteins (expect 2 and 24)"

export PATH=$ENV/mummer_env/bin:$ENV/blast_env/bin:$BASEPATH
THREADS=8 $PY $W/job34_helper_v1.py $J/compare || echo "PART 1 or 2 FAILED, see the lines above"

echo
echo "===== PART 3. GECCO ON PLASMIDS 3 AND 4"
export PATH=$ENV/gecco_env/bin:$BASEPATH
gecco --version 2>&1 | head -1
mkdir -p gecco
gecco run -g $SM/small_v2.fna -o gecco -j 8 > gecco/gecco.log 2>&1 || echo "GECCO FAILED: $(tail -3 gecco/gecco.log)"
cl=$(ls gecco/*.clusters.tsv 2>/dev/null | head -1)
if [ -n "$cl" ]; then echo "GECCO clusters on the small plasmids: $(($(wc -l < $cl)-1))"; cat $cl; else echo "no clusters file (GECCO writes none when no cluster is found); last log lines:"; tail -4 gecco/gecco.log; fi
echo "CONTROL, May run on the four large replicons: $(for f in $P/10_functional/J31B2/gecco/*.clusters.tsv; do [ -f "$f" ] && echo "$(($(wc -l < $f)-1)) cluster(s) in $(basename $f)"; done)"

echo
echo "===== PART 4. ABRICATE ON PLASMIDS 3 AND 4"
export PATH=$ENV/abricate_env/bin:$BASEPATH
if abricate --version > abricate_version.txt 2>&1; then
  cat abricate_version.txt; mkdir -p abricate
  for DB in card resfinder argannot megares ncbi plasmidfinder vfdb victors ecoh; do
    abricate --db $DB --threads 8 $SM/small_v2.fna > abricate/small_$DB.tsv 2> abricate/small_$DB.log
    echo "$DB: $(grep -vc '^#' abricate/small_$DB.tsv) hit(s)"; grep -v '^#' abricate/small_$DB.tsv | cut -f2-6,10-11 | head -5
  done
  echo "CONTROL, same tool on the A. confluentis large replicons, vfdb (Table S24 has one hit, acpXL): $(abricate --db vfdb --threads 8 $P/06_reoriented/J31B2/J31B2_polished_reoriented.fasta 2>/dev/null | grep -vc '^#') hit(s)"
else
  echo "ABRICATE DOES NOT START: $(head -2 abricate_version.txt)"
fi

echo
echo "===== PART 5. EGGNOG-MAPPER ON THE 24 PROTEINS"
echo "commands found in the May job files:"; grep -h "emapper.py" $P/jobs/* 2>/dev/null | grep -v "^ *#" | grep -v "version" | head -5
export PATH=$ENV/eggnog_env/bin:$BASEPATH
EGG=""; for d in /work/tohamy/databases/eggnog_db /work/tohamy/databases/eggnog /ddnB/work/tohamy/databases/eggnog_db /ddnB/work/tohamy/databases/eggnog; do [ -s $d/eggnog.db ] && EGG=$d && break; done
echo "eggNOG data folder: ${EGG:-NOT FOUND}"; emapper.py --version 2>&1 | head -2
mkdir -p eggnog
if [ -n "$EGG" ]; then
  emapper.py -i $SM/small_v2.faa --itype proteins -m diamond --data_dir $EGG -o small_plasmids --output_dir eggnog --cpu 8 --override > eggnog/emapper.log 2>&1 || echo "EMAPPER FAILED: $(tail -3 eggnog/emapper.log)"
  a=eggnog/small_plasmids.emapper.annotations
  if [ -s $a ]; then echo "proteins with an eggNOG annotation: $(grep -vc '^#' $a) of 24"; echo "query | COG category | description | preferred name | KEGG ko"; grep -v '^##' $a | cut -f1,7,8,9,12 | sed 's/\t/ | /g'; fi
fi

echo
echo "===== PART 6. dbCAN ON THE 24 PROTEINS"
echo "commands found in the May job files:"; grep -h "run_dbcan" $P/jobs/* 2>/dev/null | grep -v "^ *#" | grep -v -E "help|database|build_db|download" | head -5
export PATH=$ENV/dbcan_env/bin:$BASEPATH
DBC=""; for d in /work/tohamy/databases/dbcan_db /ddnB/work/tohamy/databases/dbcan_db; do [ -d $d ] && DBC=$d && break; done
echo "dbCAN database folder: ${DBC:-NOT FOUND}"; mkdir -p dbcan
run_dbcan CAZyme_annotation --input_raw_data $SM/small_v2.faa --mode protein --output_dir dbcan --db_dir $DBC > dbcan/run.log 2>&1 || echo "run_dbcan FAILED with this command form: $(tail -3 dbcan/run.log)"
ls dbcan
for f in dbcan/overview.tsv dbcan/overview.txt; do [ -f $f ] && { echo "$f: $(($(wc -l < $f)-1)) protein(s) with a CAZyme call"; cat $f; }; done

echo
echo "===== PART 7. WHERE THE 'UNFILTERED' SKANI ROWS OF TABLE S43 CAME FROM"
grep -rhoE "skani +(dist|search|triangle)[^|>;]*" $P/jobs $P/2Js_intermediate_comparative_genomics_may_26/code $P/08_taxonomy 2>/dev/null --include="*.slurm" --include="*.sh" --include="*.py" | sed 's/  */ /g' | sort | uniq -c | sort -rn | head -15

echo
echo "===== PART 8. RESISTANCE GENES, TABLE S23 AGAINST THE FILES ON DISK"
for s in J17J1 J31B2; do f=$P/09_safety/$s/amrfinder/${s}_amrfinder.tsv; echo "$s AMRFinderPlus (May, with --plus): $(($(wc -l < $f)-1)) row(s)"; cut -f2,6,7,9,10,11 $f | sed 's/\t/ | /g'; done
echo "small plasmids, any AMRFinderPlus output from November:"; find $W -maxdepth 3 -iname "*amrfinder*" -newer $SM/small_v2.fna 2>/dev/null | head -5
echo
echo "END OF JOB 34, $(date)"
