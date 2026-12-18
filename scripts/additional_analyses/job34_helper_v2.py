#!/usr/bin/env python3
"""Job 34 helper v2 (18 Dec 2026). v1 stopped in Part 1 on a print line with a bare percent sign; fixed.
Part 0 (new): coding density of the complete genomes, for the Table 1 footnote.
Part 1: the region shared by Plasmid 1 and Plasmid 2 of A. confluentis, with the genes in it.
Part 2: Plasmids 3 and 4 against the A. marinus genome, in the style of Table S48
        (nucmer at 80%/1 kb and 70%/200 bp; BLASTP, partner = best hit >=30% identity over >=50% of the query).
        Plasmid 2 is run again as the control (Table S48 says 90 of 120 proteins without a partner)."""
import os, re, sys, subprocess
from pathlib import Path
from collections import defaultdict
ROOT=Path("/work/tohamy/albirhodobacter_genomes_2026")
SMALL=Path("/work/tohamy/bmc_revision_v1/job15_v1/bakta_small_v2")
OUT=Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
T=os.environ.get("THREADS","8")
def fasta(p):
    d,n,b={},None,[]
    for l in open(p):
        if l.startswith(">"):
            if n: d[n]="".join(b)
            n,b=l[1:].split()[0],[]
        else: b.append(l.strip())
    if n: d[n]="".join(b)
    return d
def run(c): subprocess.run(c,shell=True,check=True)
def cds(gff):
    out=defaultdict(list)
    for l in open(gff):
        if l.startswith("##FASTA"): break
        c=l.rstrip("\r\n").split("\t")
        if len(c)>8 and c[2]=="CDS":
            g=lambda k:(re.search(k+r"=([^;]+)",c[8]) or [None,""])[1]
            out[c[0]].append((int(c[3]),int(c[4]),c[6],g("locus_tag"),g("gene"),g("product")))
    return out
def merged(iv):
    tot,cur=0,None
    for s,e in sorted(iv):
        if cur is None or s>cur[1]+1:
            if cur: tot+=cur[1]-cur[0]+1
            cur=[s,e]
        else: cur[1]=max(cur[1],e)
    return tot+(cur[1]-cur[0]+1 if cur else 0)
def wr(p,d):
    with open(p,"w") as fh:
        for k,v in d.items(): fh.write(">%s\n%s\n"%(k,v))

GC=fasta(ROOT/"06_reoriented/J31B2/J31B2_polished_reoriented.fasta")
GM=fasta(ROOT/"06_reoriented/J17J1/J17J1_polished_reoriented.fasta")
PC=fasta(ROOT/"09_annotation/J31B2/bakta/J31B2.faa")
PM=fasta(ROOT/"09_annotation/J17J1/bakta/J17J1.faa")
CC=cds(ROOT/"09_annotation/J31B2/bakta/J31B2.gff3")
CM=cds(ROOT/"09_annotation/J17J1/bakta/J17J1.gff3")
GS=fasta(SMALL/"small_v2.fna"); PS=fasta(SMALL/"small_v2.faa"); CS=cds(SMALL/"small_v2.gff3")
P1,P2="cluster_005_consensus","cluster_006_consensus"
assert len(GC[P1])==194491 and len(GC[P2])==98181, "plasmid lengths differ from Table 1"
small_name={}
for k,v in GS.items():
    small_name[k]={12280:"Plasmid 3",8983:"Plasmid 4"}[len(v)]
MREP={"cluster_001_consensus":"Chromosome","cluster_002_consensus":"Chromid","cluster_005_flye_direct":"Chromid-like replicon"}

print("===== PART 0. CODING DENSITY (bases inside annotated features / sequence length)")
def feats(gff,types):
    out=defaultdict(list)
    for l in open(gff):
        if l.startswith("##FASTA"): break
        c=l.rstrip("\r\n").split("\t")
        if len(c)>8 and c[2] in types: out[c[0]].append((int(c[3]),int(c[4])))
    return out
ALLT=("CDS","tRNA","rRNA","tmRNA","ncRNA","ncRNA-region","regulatory_region","crispr","CRISPR","sORF","oriC","oriV","oriT","gap")
for lab,types in (("CDS only",("CDS",)),("CDS, tRNA, rRNA, tmRNA, ncRNA",("CDS","tRNA","rRNA","tmRNA","ncRNA")),("every annotated feature",ALLT)):
    fm=feats(ROOT/"09_annotation/J17J1/bakta/J17J1.gff3",types); fc=feats(ROOT/"09_annotation/J31B2/bakta/J31B2.gff3",types); fs=feats(SMALL/"small_v2.gff3",types)
    bm=sum(merged(v) for v in fm.values()); bc=sum(merged(v) for v in fc.values()); bs=sum(merged(v) for v in fs.values())
    lm=sum(len(v) for v in GM.values()); lc=sum(len(v) for v in GC.values()); ls=sum(len(v) for v in GS.values())
    print("%s | A. marinus %.2f%% | A. confluentis four large replicons %.2f%% | Plasmids 3 and 4 %.2f%% | A. confluentis six replicons %.2f%%" % (lab,100.0*bm/lm,100.0*bc/lc,100.0*bs/ls,100.0*(bc+bs)/(lc+ls)))
print("CONTROL: the row that gives 89.8, 89.6 and 61.8 (Table 1 and the Bakta summaries) is the method Bakta uses; take the six replicon value from that row.")
print()
print("===== PART 1. REGION SHARED BY PLASMID 1 (194,491 bp) AND PLASMID 2 (98,181 bp)")
wr(OUT/"P1.fna",{P1:GC[P1]}); wr(OUT/"P2.fna",{P2:GC[P2]})
run(f"nucmer --maxmatch -t {T} -p {OUT}/p1p2 {OUT}/P1.fna {OUT}/P2.fna 2> {OUT}/p1p2.nucmer.log")
run(f"delta-filter -i 80 -l 500 {OUT}/p1p2.delta > {OUT}/p1p2.f.delta")
run(f"show-coords -rclTH {OUT}/p1p2.f.delta > {OUT}/p1p2.coords")
blocks=[]
for l in open(OUT/"p1p2.coords"):
    c=l.rstrip("\n").split("\t")
    if len(c)<9: continue
    blocks.append((int(c[0]),int(c[1]),int(c[2]),int(c[3]),float(c[6])))
a1=merged([(min(b[0],b[1]),max(b[0],b[1])) for b in blocks]); a2=merged([(min(b[2],b[3]),max(b[2],b[3])) for b in blocks])
wid=sum(b[4]*(abs(b[1]-b[0])+1) for b in blocks)/max(sum(abs(b[1]-b[0])+1 for b in blocks),1)
print("blocks of 500 bp or more at 80%% identity or more: %d" % len(blocks))
print("bases of Plasmid 1 in blocks: %d; bases of Plasmid 2 in blocks: %d; length-weighted identity: %.2f%%" % (a1,a2,wid))
print("CONTROL (text says about 10 kb at 95%%): %s" % ("PASS" if 7000<=a1<=13000 and 92<=wid<=98 else "LOOK, differs from the text"))
print("block | Plasmid 1 start-end | Plasmid 2 start-end | identity")
for i,b in enumerate(blocks,1): print("%d | %d-%d | %d-%d | %.2f" % (i,b[0],b[1],b[2],b[3],b[4]))
def genes_in(contig,table,ivs):
    seen=[]
    for s,e,st,lt,gn,pr in table[contig]:
        for a,b in ivs:
            ov=min(e,b)-max(s,a)+1
            if ov>=0.5*(e-s+1):
                seen.append((s,e,st,lt,gn,pr)); break
    return seen
for nm,ct,ivs in (("Plasmid 1",P1,[(min(b[0],b[1]),max(b[0],b[1])) for b in blocks]),("Plasmid 2",P2,[(min(b[2],b[3]),max(b[2],b[3])) for b in blocks])):
    gl=genes_in(ct,CC,ivs)
    print("\nGenes of %s with half or more of their length inside the shared blocks: %d" % (nm,len(gl)))
    print("start | end | strand | locus tag | gene | product")
    for s,e,st,lt,gn,pr in gl: print("%d | %d | %s | %s | %s | %s" % (s,e,st,lt,gn or "-",pr))

print("\n===== PART 2. PLASMIDS 3 AND 4 AGAINST THE A. MARINUS GENOME (TABLE S48 STYLE)")
wr(OUT/"Amar_genome.fna",GM); wr(OUT/"Amar_prot.faa",PM)
run(f"makeblastdb -in {OUT}/Amar_prot.faa -dbtype prot -out {OUT}/Amar_prot > /dev/null")
LOCM={lt:c for c,v in CM.items() for s,e,st,lt,gn,pr in v}
queries=[("Plasmid 2 (control)",P2,GC[P2],[x[3] for x in CC[P2]],PC)]
for k in sorted(GS,key=lambda z:-len(GS[z])): queries.append((small_name[k],k,GS[k],[x[3] for x in CS[k]],PS))
print("query | filter | blocks | aligned bp | % of query | mean identity")
prot_lines=[]; per=[]
for qn,qid,seq,loci,prot in queries:
    tag=qn.split(" (")[0].replace(" ","")
    wr(OUT/f"{tag}.fna",{qid:seq})
    run(f"nucmer --maxmatch -t {T} -p {OUT}/{tag} {OUT}/Amar_genome.fna {OUT}/{tag}.fna 2> {OUT}/{tag}.nucmer.log")
    for lab,idy,ln in (("80% and 1 kb",80,1000),("70% and 200 bp",70,200)):
        run(f"delta-filter -1 -i {idy} -l {ln} {OUT}/{tag}.delta > {OUT}/{tag}.{idy}.delta")
        run(f"show-coords -rclTH {OUT}/{tag}.{idy}.delta > {OUT}/{tag}.{idy}.coords")
        iv=[];w=0.0;al=0;tg=defaultdict(int)
        for l in open(OUT/f"{tag}.{idy}.coords"):
            c=l.rstrip("\n").split("\t")
            if len(c)<13: continue
            s2,e2,pid=int(c[2]),int(c[3]),float(c[6]); L=abs(e2-s2)+1
            iv.append((min(s2,e2),max(s2,e2))); w+=pid*L; al+=L; tg[MREP.get(c[-2],c[-2])]+=L
        bp=merged(iv)
        print("%s | %s | %d | %d | %.2f | %s | %s" % (qn,lab,len(iv),bp,100.0*bp/len(seq),("%.2f"%(w/al)) if al else "-",dict(tg) if tg else ""))
    loci=[x for x in loci if x in prot]
    wr(OUT/f"{tag}.faa",{k:prot[k] for k in loci})
    run(f"blastp -query {OUT}/{tag}.faa -db {OUT}/Amar_prot -evalue 1e-5 -max_target_seqs 5 -num_threads {T} -outfmt '6 qseqid sseqid pident length qcovs evalue bitscore' > {OUT}/{tag}.blastp.tsv")
    best={}
    for l in open(OUT/f"{tag}.blastp.tsv"):
        c=l.rstrip("\n").split("\t")
        if c[0] not in best or float(c[6])>float(best[c[0]][6]): best[c[0]]=c
    cnt=defaultdict(int); n70=0
    prodmap={x[3]:x[5] for v in list(CC.values())+list(CS.values()) for x in v}
    for k in loci:
        b=best.get(k); ok=b is not None and float(b[2])>=30 and float(b[4])>=50
        rep=MREP.get(LOCM.get(b[1],""),"?") if ok else "no partner"
        cnt[rep]+=1
        if ok and float(b[2])>=70: n70+=1
        if "control" not in qn: per.append("%s | %s | %s | %s | %s | %s | %s" % (qn,k,prodmap.get(k,""),rep,b[1] if ok else "-",b[2] if ok else "-",b[4] if ok else "-"))
    prot_lines.append("%s | %d | %d | %d | %d | %d | %d" % (qn,len(loci),cnt["Chromosome"],cnt["Chromid"],cnt["Chromid-like replicon"],cnt["no partner"],n70))
    if "control" in qn: print("CONTROL Plasmid 2 proteins without a partner: %d of %d (Table S48 says 90 of 120): %s" % (cnt["no partner"],len(loci),"PASS" if (cnt["no partner"],len(loci))==(90,120) else "LOOK"))
print("\nquery | proteins | partner on chromosome | on chromid | on chromid-like replicon | no partner | partners at 70% identity or more")
for l in prot_lines: print(l)
print("\nplasmid | locus tag | product | partner replicon | partner locus | identity | query coverage")
for l in per: print(l)
