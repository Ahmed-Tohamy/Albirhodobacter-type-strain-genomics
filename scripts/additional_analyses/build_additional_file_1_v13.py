#!/usr/bin/env python3
"""Additional file 1, version 13 (18 Dec 2026). Starts from the V12 workbook and applies the changes
that follow from the two small plasmids, the six replicon recalculations and W. Moe's comments.
Run: /work/tohamy/miniconda/envs/figures_env/bin/python scripts/build_additional_file_1_v13.py
Every number typed here comes from a report on LONI named beside it."""
import os, sys, re, copy
from pathlib import Path
import openpyxl
R=Path(os.environ.get("REV_ROOT","/work/tohamy/bmc_revision_v1"))
V12=Path(os.environ.get("V12",str(R/"supp_v12/Additional_file_1_V12.xlsx")))
OUTD=Path(os.environ.get("OUTD",str(R/"supp_v13"))); OUTD.mkdir(parents=True,exist_ok=True)
OUT=OUTD/"Additional_file_1_V13.xlsx"
SMALL=Path(os.environ.get("SMALL",str(R/"job15_v1/bakta_small_v2")))
TYGS=Path(os.environ.get("TYGS",str(R/"job34_v1/tygs_three_genomes_20261217.tsv")))
EGG=Path(os.environ.get("EGG",str(R/"job34_v1/eggnog/small_plasmids.emapper.annotations")))
warns=[]
def warn(m): warns.append(m); print("   WARNING:",m)
print("reading",V12); wb=openpyxl.load_workbook(V12)
assert len(wb.sheetnames)==53 and wb.sheetnames[0]=="README", "this is not the V12 workbook"
AC="A. confluentis JCM 31536T"
def style_like(ws,src_row,dst_row,ncol):
    for c in range(1,ncol+1):
        s=ws.cell(src_row,min(c,ws.max_column)); d=ws.cell(dst_row,c)
        d.font=copy.copy(s.font); d.fill=copy.copy(s.fill); d.alignment=copy.copy(s.alignment); d.border=copy.copy(s.border)
def append(ws,row,like=None):
    ws.append([("" if v is None else v) for v in row])
    if like: style_like(ws,like,ws.max_row,len(row))
def rows(ws): return [[("" if v is None else str(v)) for v in r] for r in ws.iter_rows(values_only=True)]
def find_row(ws,pred):
    for i,r in enumerate(ws.iter_rows(values_only=True),1):
        if pred([("" if v is None else str(v)) for v in r]): return i
    return None

print("=== 1. Table S2, Bakta summary of Plasmids 3 and 4")
ws=wb["S2"]; n0=ws.max_row; txt=SMALL/"small_v2.txt"
if txt.exists():
    lab="A. confluentis JCM 31536T, Plasmids 3 and 4 (annotated separately)"; k=0
    for l in open(txt):
        l=l.rstrip("\n")
        if not l.strip(): continue
        if ":" in l: a,b=l.split(":",1); append(ws,[lab,a.strip(),b.strip()],2); k+=1
        else: append(ws,[lab,l.strip().rstrip(":"),""],2); k+=1
    print("   rows added:",k)
    got=[r for r in rows(ws)[n0:] if r[1].lower() in ("length","count","coding density","cdss")]
    print("   control (expect Length 21263, Count 2, coding density 61.8, CDSs 24):",[(r[1],r[2]) for r in got])
else: warn("Bakta summary not found: %s" % txt)

print("=== 2. Table S8, depth of Plasmids 3 and 4 (job 33 report, mapping of all reads to six replicons)")
ws=wb["S8"]; hdr=rows(ws)[0]; assert hdr[3]=="Nanopore median depth" and len(hdr)==16, hdr
append(ws,[AC,"small_plasmid_A (Plasmid 3)",12280,161,162.7,9.6,0.059,100,1621,1500.2,279.9,0.187,100,0.55,6.8,"Circular contig from the Illumina assembly; Nanopore depth is not a valid copy number estimate for plasmids of this size (ligation library)"],2)
append(ws,[AC,"small_plasmid_B (Plasmid 4)",8983,96,97.4,7.2,0.074,100,1948,1940.8,112.9,0.058,100,0.33,8.2,"Circular contig from the Illumina assembly; Nanopore depth is not a valid copy number estimate for plasmids of this size (ligation library)"],2)
print("   rows now:",ws.max_row-1,"(expect 9)")

print("=== 3. Tables S12, S13 and S43, six replicons (jobs 31, 32 and 33)")
ws=wb["S12"]; r=find_row(ws,lambda c:c[0]=="A. marinus vs A. confluentis"); assert r, "type pair row not found in S12"
assert rows(ws)[r-1][1].startswith("94.667"), rows(ws)[r-1]
append(ws,["A. marinus vs A. confluentis (six replicons)","94.6673","3779645","4595702","","82.6233","","68.0065"]+[""]*6,2)
append(ws,["A. confluentis (six replicons) vs A. marinus","94.6707","4595702","3779645","","67.9994","","82.6146"]+[""]*6,2)
ws=wb["S13"]; rr=rows(ws); assert rr[1][1]=="94.44", rr[1]
drop=[i for i,c in enumerate(rr,1) if i>2]
for i in reversed(drop): ws.delete_rows(i)
append(ws,["A. marinus vs A. confluentis skani (six replicons)","94.44","65.58","79.73","",""],2)
print("   S13: removed %d rows that could not be reproduced (plain mode, aligned fraction below 10%%), added the six replicon row" % len(drop))
ws=wb["S43"]; rr=rows(ws); drop=[i for i,c in enumerate(rr,1) if "unfiltered" in c[0]]
for i in reversed(drop): ws.delete_rows(i)
for i,c in enumerate(rows(ws),1):
    if c[0].endswith(" slow"): ws.cell(i,1).value=c[0][:-5]
append(ws,["A. marinus vs A. confluentis (six replicons)","94.44","65.58","79.73","",""],2)
append(ws,["A. confluentis (six replicons) vs R86504","80.7","35.88","27.24","",""],2)
print("   S43: removed %d 'unfiltered' rows; rows now:" % len(drop)); [print("     ",c[:4]) for c in rows(ws)]

print("=== 4. Table S14, TYGS run of 17 Dec 2026 with six replicons")
ws=wb["S14"]; old=rows(ws); assert old[0][4].startswith("dDDH (d4"), old[0]
if TYGS.exists():
    new=[l.rstrip("\n").split("\t") for l in open(TYGS,encoding="utf8")][1:]
    assert len(new)==111 and all(len(x)==9 for x in new), "TYGS file: expected 111 rows of 9 columns, got %d" % len(new)
    ws.delete_rows(2,ws.max_row)
    for x in new: append(ws,x,None)
    pair=[x for x in new if "confluentis" in x[0] and "marinus" in x[1]][0]; r8=[x for x in new if "R86504" in x[0]+x[1] and ("marinus" in x[0]+x[1] or "confluentis" in x[0]+x[1])]
    print("   rows:",len(new),"| type strain pair d4:",pair[4],pair[5],"| R86504 d4:",sorted(x[4] for x in r8),"(expect 55.9 and 21.7, 21.8)")
else: warn("TYGS table not found: %s (Table S14 left as it was)" % TYGS)

print("=== 5. Table S20, codon usage of Plasmids 3 and 4 (fig2_v10.py, job 33)")
ws=wb["S20"]; ffn=SMALL/"small_v2.ffn"; gff=SMALL/"small_v2.gff3"
VAL={12280:("Plasmid 3","small_plasmid_A__plasmid_p3","61.87","0.8325",13,2355),8983:("Plasmid 4","small_plasmid_B__plasmid_p4","59.96","0.8307",11,1998)}
if ffn.exists() and gff.exists():
    clen={}; loc={}
    for l in open(gff):
        if l.startswith("##sequence-region"): q=l.split(); clen[q[1]]=int(q[3])
        if l.startswith("##FASTA"): break
        c=l.rstrip("\n").split("\t")
        if len(c)>8 and c[2]=="CDS":
            m=re.search(r"locus_tag=([^;]+)",c[8]); loc[m.group(1)]=c[0]
    seqs={}; n=None
    for l in open(ffn):
        if l.startswith(">"): n=l[1:].split()[0]; seqs[n]=""
        else: seqs[n]+=l.strip()
    for L,(nm,cid,gc3,rr_,ncds,ncod) in VAL.items():
        ct=[k for k,v in clen.items() if v==L][0]; g=[k for k in seqs if loc.get(k)==ct]
        withstop=sum(len(seqs[k])//3 for k in g)
        print("   %s: %d CDS, %d codons with stop codons, %d without (figure script counted %d)" % (nm,len(g),withstop,withstop-len(g),ncod))
        if len(g)!=ncds or withstop-len(g)!=ncod: warn("%s: codon count differs from the figure script, check before use" % nm)
        append(ws,[AC,cid,nm,len(g),withstop,gc3,rr_],2)
else: warn("small plasmid gene sequences not found; S20 not extended")

print("=== 6. Tables S24, S25, S29, S39 and S48: Plasmids 3 and 4 (job 34)")
append(wb["S24"],[AC+", Plasmids 3 and 4","all nine databases","","","","","no hit","","","","","","","abricate v1.4.0, job 34"],2)
append(wb["S25"],[AC,"small_plasmid_A and small_plasmid_B","Plasmids 3 and 4","no cluster predicted (GECCO v0.10.3, job 34)"]+[""]*13,2)
append(wb["S29"],[AC+", Plasmids 3 and 4","none of the 24 proteins","","","","0","no CAZyme (run_dbcan, job 34)",""],2)
ws=wb["S39"]; assert ws.max_column==22, ws.max_column
if EGG.exists():
    k=0
    for l in open(EGG):
        if l.startswith("#"): continue
        c=l.rstrip("\n").split("\t")
        if len(c)==21: append(ws,[AC]+c,None); k+=1
    print("   S39: eggNOG rows added for the small plasmids:",k,"(expect 19)")
else: warn("eggNOG output not found: %s" % EGG)
ws=wb["S48"]; rr=rows(ws)
ia=find_row(ws,lambda c:c[0].startswith("S48b")); assert ia and rr[ia-2][0]=="", "S48 layout changed"
newa=[]
for p in ("A. confluentis Plasmid 3","A. confluentis Plasmid 4"):
    for f in ("strict_80pct_1kb","relaxed_70pct_200bp"):
        for t in ("A. marinus Chromosome","A. marinus Chromid","A. marinus chromid-like replicon","A. marinus whole genome"): newa.append([p,t,f,0,0,0,""])
ws.insert_rows(ia-1,len(newa))
for j,x in enumerate(newa):
    for c,v in enumerate(x,1): ws.cell(ia-1+j,c).value=v
ib=find_row(ws,lambda c:c[0].startswith("S48c")); assert ib
newb=[["A. confluentis Plasmid 3",13,12,1,0,0,"Chromosome: 1"],["A. confluentis Plasmid 4",11,11,0,0,0,""]]
ws.insert_rows(ib-1,len(newb))
for j,x in enumerate(newb):
    for c,v in enumerate(x,1): ws.cell(ib-1+j,c).value=v
P3=[("J31B2S_001","Plasmid replication protein RepB-V"),("J31B2S_002","hypothetical protein"),("J31B2S_003","IS66-like element accessory protein TnpA"),("J31B2S_004","IS66 family insertion sequence element accessory protein TnpB"),("J31B2S_005","IS66 family transposase"),("J31B2S_006","Apea-like HEPN domain-containing protein"),("J31B2S_007","hypothetical protein"),("J31B2S_008","hypothetical protein"),("J31B2S_009","Replication region DNA-binding N-term"),("J31B2S_010","DNA invertase Pin-like site-specific DNA recombinase"),("J31B2S_011","hypothetical protein"),("J31B2S_012","Toxin"),("J31B2S_013","Antitoxin")]
P4=[("J31B2S_014","Replication protein"),("J31B2S_015","hypothetical protein"),("J31B2S_016","Plasmid stabilization system"),("J31B2S_017","Ribbon-helix-helix protein CopG domain-containing protein"),("J31B2S_018","hypothetical protein"),("J31B2S_019","HNH nuclease domain-containing protein"),("J31B2S_020","hypothetical protein"),("J31B2S_021","VOC domain-containing protein"),("J31B2S_022","HTH tetR-type domain-containing protein"),("J31B2S_023","hypothetical protein"),("J31B2S_024","hypothetical protein")]
for nm,lst in (("A. confluentis Plasmid 3",P3),("A. confluentis Plasmid 4",P4)):
    for lt,pr in lst:
        if lt=="J31B2S_010": ws.append([nm,lt,pr,"Chromosome","J17J1_005760",46.667,100])
        else: ws.append([nm,lt,pr,"no homolog","","",""])
print("   S48: added 16 alignment rows, 2 summary rows and 24 protein rows; rows now",ws.max_row,"(expect 551)")

print("=== 7. Table S51, new depth columns and note (W. Moe); medians from job2_v1/depth/depth_summary_v1.txt and job 33")
ws=wb["S51"]; rr=rows(ws); assert rr[0][9]=="Depth, Nanopore" and rr[0][10]=="Depth, Illumina" and ws.max_row==10, rr[0]
MED={"A. marinus chromosome":(257.8,294.0),"A. marinus chromid":(262.5,294.2),"A. marinus chromid-like replicon":(245.5,278.3),
     "A. confluentis chromosome":(291.8,239.6),"A. confluentis chromid":(323.6,265.1),"A. confluentis Plasmid 1":(333.6,278.6),
     "A. confluentis Plasmid 2":(173.1,149.9),"A. confluentis Plasmid 3":(161,1617),"A. confluentis Plasmid 4":(96,1948)}
ws.cell(1,10).value="Median read depth, Nanopore (×)"; ws.cell(1,11).value="Median read depth, Illumina (×)"
ws.cell(1,12).value="Relative coverage depth, Nanopore"; ws.cell(1,13).value="Relative coverage depth, Illumina"
style_like(ws,1,1,9)
for c in (10,11,12,13):
    s=ws.cell(1,9); d=ws.cell(1,c); d.font=copy.copy(s.font); d.fill=copy.copy(s.fill); d.alignment=copy.copy(s.alignment); d.border=copy.copy(s.border)
for i in range(2,11):
    name=rr[i-1][0]; reln,reli=rr[i-1][9],rr[i-1][10]; assert name in MED, name
    chrom=MED[name.split(" ")[0]+" "+name.split(" ")[1]+" chromosome"]
    if "Plasmid 3" not in name and "Plasmid 4" not in name and "chromosome" not in name:
        for got,want in ((MED[name][0]/chrom[0],reln),(MED[name][1]/chrom[1],reli)):
            if abs(got-float(want.split()[0]))>0.006: warn("S51 %s: median ratio %.3f does not match the relative depth %s" % (name,got,want))
    ws.cell(i,10).value=MED[name][0]; ws.cell(i,11).value=MED[name][1]
    ws.cell(i,12).value=reln.replace(" (not valid)"," (see note)"); ws.cell(i,13).value=reli
    if "Plasmid 3" in name: ws.cell(i,6).value="0.8325 (13 genes, see note)"
    if "Plasmid 4" in name: ws.cell(i,6).value="0.8307 (11 genes, see note)"
NOTES=["Notes.",
 "Relative coverage depth is the median read depth of the replicon divided by the median read depth of the chromosome of the same strain. Depth was taken as the mean depth of each 1 kb window, and the median over all windows of a replicon is given; the interquartile range of the windows, also divided by the chromosomal median, is in parentheses. A value of 1 corresponds to one copy per chromosome.",
 "The median depths of the chromosomes, chromids, the chromid-like replicon and Plasmids 1 and 2 are from the mapping of all reads to the first assemblies. The values for Plasmids 3 and 4 are from the mapping of all reads to the six replicon assembly of A. confluentis (chromosome median 292× for Nanopore and 239× for Illumina reads with mapping quality of 20 or more). Table S8 gives per-base depth statistics from the validation mapping, so its medians differ slightly from the window medians given here.",
 "Nanopore depth is not a valid copy number estimate for Plasmids 3 and 4, because circular molecules of this size are under-represented in ligation libraries.",
 "RSCU r of Plasmids 3 and 4 rests on 13 and 11 genes (2,355 and 1,998 codons). Random sets of chromosomal genes with the same number of codons gave r of 0.93 to 0.99 (central 95% of 2,000 sets), so the lower values are not explained by the small number of genes. nd, not determined (too few 1 kb windows)."]
ws.append([]); [ws.append([t]) for t in NOTES]
print("   columns now:",[c.value for c in ws[1]][9:]); print("   Plasmid 2 row:",[c.value for c in ws[8]][9:])

print("=== 8. New Table S53, unmapped reads before and after the two small plasmids (jobs 1, 6 and 31)")
ws=wb.create_sheet("S53")
H=["Strain","Platform","Total reads","Unmapped, first assembly","Unmapped, first assembly (%)","Unmapped, final assembly","Unmapped, final assembly (%)","Unmapped bases, final assembly (%)"]
ws.append(H); style_like_src=wb["S52"]
for c in range(1,len(H)+1):
    s=style_like_src.cell(1,1); d=ws.cell(1,c); d.font=copy.copy(s.font); d.fill=copy.copy(s.fill); d.alignment=copy.copy(s.alignment); d.border=copy.copy(s.border)
ws.append(["A. marinus JCM 17680T","Illumina",7459806,31625,0.42,31625,0.42,""])
ws.append(["A. marinus JCM 17680T","Nanopore",170792,20432,11.96,20432,11.96,4.6])
ws.append([AC,"Illumina",7829192,229423,2.93,26790,0.34,0.34])
ws.append([AC,"Nanopore",249083,34186,13.72,33970,13.64,5.54])
ws.append([]); ws.append(["Reads of A. confluentis still unmapped with the final six replicon assembly (Illumina)","Value"])
for a,b in (("Unmapped reads",26790),("Unmapped reads whose mate maps to the genome",16316),("Reads in pairs with neither mate mapped",10474),("Pairs with neither mate mapped",5237),("Pairs with neither mate mapped (% of all reads)",0.13),
            ("Pairs with one or both mates unmapped, classified with Kraken2",21553),("Kraken2: unclassified (%)",71.35),("Kraken2: Herbaspirillum (%)",12.10),("Kraken2: Homo (%)",4.50),("Kraken2: Microbacterium (%)",0.91),("Kraken2: Bradyrhizobium (%)",0.57),("Kraken2: Sphingomonas (%)",0.51),
            ("Unicycler assembly of these pairs: contigs",2),("Contig lengths (bp)","1,085 and 1,027"),("Contig depth (×)","1.0 and 1.6"),("Circular contigs",0)): ws.append([a,b])
ws.append([]); ws.append(["The first assembly of A. marinus is its final assembly (three replicons). The first assembly of A. confluentis had four replicons; the final assembly has six (Plasmids 3 and 4 added)."])
for a,b,want in ((229423,7829192,2.93),(26790,7829192,0.34),(34186,249083,13.72),(33970,249083,13.64),(31625,7459806,0.42),(20432,170792,11.96)):
    if abs(100.0*a/b-want)>0.006: warn("S53 percentage %s of %s is %.3f, typed %.2f" % (a,b,100.0*a/b,want))
print("   percentages checked against the counts")

print("=== 9. README")
ws=wb["README"]
REPL=[("Supplementary Tables S1 to S52","Supplementary Tables S1 to S53"),("The chromid criterion tested in Fig. 2.","The chromid criterion tested in Fig. 3."),
 ("supermatrix for Additional file 2: Fig. S5.","supermatrix for Fig. 2."),("The 14 genomes in Additional file 2: Fig. S5 with","The 14 genomes in Fig. 2 with"),
 ("This is the authoritative caller used in the manuscript.","This is the caller used in the manuscript."),(" The low values support re-evaluating that assignment.",""),
 ("the arm GC skew that are not shown in Table 2.","the arm GC skew, with the median read depth and the relative coverage depth of each replicon (defined in the notes under the table).")]
cnt={a:0 for a,b in REPL}
for row in ws.iter_rows():
    for c in row:
        if isinstance(c.value,str):
            for a,b in REPL:
                if a in c.value: c.value=c.value.replace(a,b); cnt[a]+=1
for a,n in cnt.items():
    if n!=1: warn("README phrase found %d times, expected 1: %s" % (n,a[:60]))
ADD={"Table S2":" Plasmids 3 and 4 of A. confluentis were annotated in a separate Bakta run and are given as a third block.",
 "Table S8":" Plasmids 3 and 4 were added from the mapping of all reads to the six replicon assembly.",
 "Table S12":" Reference comparisons were made with the four large replicons of A. confluentis; two added rows give the type strain pair with all six replicons (ANIm unchanged; in the 26 reference comparisons the largest change in ANIm was 0.0025 points).",
 "Table S13":" A row with all six replicons of A. confluentis was added (ANI unchanged).",
 "Table S14":" Values are from the TYGS run of 17 December 2026 (GGDC 4.0) with all six replicons of A. confluentis.",
 "Table S20":" Plasmids 3 and 4 were added; their values rest on 13 and 11 genes.",
 "Table S24":" No hit on Plasmids 3 and 4.","Table S25":" No cluster on Plasmids 3 and 4.","Table S29":" No CAZyme on Plasmids 3 and 4.",
 "Table S39":" The 24 proteins of Plasmids 3 and 4 (locus tags J31B2S_001 to J31B2S_024) were added; 19 received an annotation.",
 "Table S43":" Values are from skani in its slow mode; rows with all six replicons of A. confluentis were added.",
 "Table S48":" Plasmids 3 and 4 of A. confluentis were added to all three parts."}
last=None; got=set()
for i,row in enumerate(ws.iter_rows(),1):
    v=row[0].value
    if isinstance(v,str) and v in ADD: row[2].value=(row[2].value or "")+ADD[v]; got.add(v)
    if isinstance(v,str) and v=="Table S52": last=i
for k in ADD:
    if k not in got: warn("README row not found: "+k)
assert last, "README row of Table S52 not found"
ws.insert_rows(last+1)
vals=["Table S53","Unmapped reads before and after recovery of the two small plasmids","Number and percentage of Nanopore and Illumina reads that did not map to the first and to the final assembly of each strain, and what the reads of A. confluentis that remain unmapped are (mate status, Kraken2 classification, assembly).","samtools flagstat on the mappings of all reads (bwa-mem and minimap2); Kraken2 v2.1.3 (Standard-16); Unicycler v0.5.1. See Additional file 2: Supplementary Note 4."]
for c,v in enumerate(vals,1):
    ws.cell(last+1,c).value=v; s=ws.cell(last,c); d=ws.cell(last+1,c); d.font=copy.copy(s.font); d.alignment=copy.copy(s.alignment); d.border=copy.copy(s.border); d.fill=copy.copy(s.fill)
print("   README rows for tables:",sum(1 for r in ws.iter_rows(values_only=True) if isinstance(r[0],str) and re.match(r"Table S\d+$",r[0])),"(expect 53)")

wb.save(OUT)
chk=openpyxl.load_workbook(OUT,read_only=True)
print("\nsheets:",len(chk.sheetnames),"(expect 54) | last:",chk.sheetnames[-3:])
print("written:",OUT,os.path.getsize(OUT),"bytes")
print("WARNINGS: %d" % len(warns)); [print("  -",w) for w in warns]
print("DONE")
