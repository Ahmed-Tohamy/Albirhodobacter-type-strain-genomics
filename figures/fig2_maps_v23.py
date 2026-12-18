#!/usr/bin/env python3
"""Figure 3 v20 (BMC revision, 28 Nov 2026). Changes from v19: real CDS drawn on two strand
rings; GC skew per window in two colors around a zero line, wrapped across the sequence ends,
on one scale for all replicons; the 167 kb replicon of A. marinus drawn as a chromid-like
replicon; Plasmids 3 and 4 of A. confluentis added. Everything else is unchanged.
Figure 3 v19: separate sqrt-scaled circular replicon maps.
v19 adds an origin "0" marker at 12 o'clock on every replicon (each is reoriented to
dnaA on the chromosome/chromid or repA on the plasmids, so the coordinate origin is
biologically anchored). Scale: every ruler tick labeled, uniform round interval per
class (0.5 Mb chromosome, 0.2 Mb chromid, 50 kb plasmid); name placed adaptively
below the lowest tick label. Titles inside boxes. All data from cluster files."""
import re, glob, math, os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Wedge, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

PROJ = Path(os.environ.get("FIG3_PROJ","/work/tohamy/albirhodobacter_genomes_2026"))
OUTDIR = Path(os.environ.get("FIG_OUT","/work/tohamy/bmc_revision_v1/job26_v1/figures"))
SMALL = Path(os.environ.get("SMALL_DIR","/work/tohamy/bmc_revision_v1/job15_v1"))
OUTDIR.mkdir(parents=True, exist_ok=True)
STEM = "Figure_2_genome_architecture_v23"

STRAINS = {
  "J17J1": {
    "species": r"$\it{A.\ marinus}$ JCM 17680$^{T}$",
    "genome": PROJ/"06_reoriented/J17J1/J17J1_polished_reoriented.fasta",
    "gff":    PROJ/"09_annotation/J17J1/bakta/J17J1.gff3",
    "amr":    PROJ/"09_safety/J17J1/amrfinder/J17J1_amrfinder.tsv",
    "defense":PROJ/"09_safety/J17J1/defensefinder/J17J1_defense_finder_genes.tsv",
    "as_dir": PROJ/"10_functional/J17J1/antismash",
    "virus":  PROJ/"11_mobilome/J17J1/genomad/J17J1_polished_reoriented_summary/J17J1_polished_reoriented_virus_summary.tsv",
    "crispr": PROJ/"26_crispr/J17J1_minced.gff",
    "replicons": [("cluster_001_consensus","chromosome","Chromosome"),
                  ("cluster_002_consensus","chromid","Chromid"),
                  ("cluster_005_flye_direct","chromidlike","Chromid-like replicon")],
  },
  "J31B2": {
    "species": r"$\it{A.\ confluentis}$ JCM 31536$^{T}$",
    "genome": PROJ/"06_reoriented/J31B2/J31B2_polished_reoriented.fasta",
    "gff":    PROJ/"09_annotation/J31B2/bakta/J31B2.gff3",
    "amr":    PROJ/"09_safety/J31B2/amrfinder/J31B2_amrfinder.tsv",
    "defense":PROJ/"09_safety/J31B2/defensefinder/J31B2_defense_finder_genes.tsv",
    "as_dir": PROJ/"10_functional/J31B2/antismash",
    "virus":  PROJ/"11_mobilome/J31B2/genomad/J31B2_polished_reoriented_summary/J31B2_polished_reoriented_virus_summary.tsv",
    "crispr": PROJ/"26_crispr/J31B2_minced.gff",
    "replicons": [("cluster_001_consensus","chromosome","Chromosome"),
                  ("cluster_002_consensus","chromid","Chromid"),
                  ("cluster_005_consensus","plasmid","Plasmid 1"),
                  ("cluster_006_consensus","plasmid","Plasmid 2"),
                  ("@12280","plasmid","Plasmid 3"),
                  ("@8983","plasmid","Plasmid 4")],
    "extra_genome": SMALL/"small_final_v2.fa",
    "extra_gff":    SMALL/"bakta_small_v2/small_v2.gff3",
  },
}
CLASS_COLOR={"chromosome":"#8C8C8C","chromid":"#117733","chromidlike":"#44AA99","plasmid":"#0072B2"}
CLASS_LIGHT={"chromosome":"#C7C7C7","chromid":"#6FBF95","chromidlike":"#A3D9CF","plasmid":"#6FB1DE"}
SKEW_POS="#0B5D2A"; SKEW_NEG="#40358A"; RING_BG="#F1F1F1"; MIN_R=2.3
SKEW_MAX=[0.3]
CARGO_COLOR={"AMR":"#D55E00","Defense":"#8338A8","BGC":"#E6AB02",
             "Conjugation":"#E7298A","CRISPR-Cas":"#1B9E9E","Provirus":"#A6761D"}
CLASS_STEP={"chromosome":500000,"chromid":200000,"chromidlike":50000,"plasmid":50000}
TRA_RE=re.compile(r"\b(tra[A-Z]|trb[A-Z]|vir[BD]\d*|mob[A-Z])\b",re.I)

MAXR=15.5
RULER_OFF_BIG=3.9; RULER_OFF_SM=3.2
SIZE_GAP=4.0; RULER_PAD=3.2
LBL_H_BIG=1.5; LBL_H_SM=1.3
NAME_MIN_BIG=2.4; NAME_MIN_SM=2.0
PGAP={0:5.0,1:6.0}
TITLE_STRIP=9.0
FS_RULER_BIG=12.5; FS_RULER_SM=10.5
FS_NAME_BIG=17.0; FS_NAME_SM=12.5
FS_SIZE_BIG=14.5;  FS_SIZE_SM=12.0
FS_TITLE=21.0; FS_LEGEND=16.0

def parse_gff(p):
    data={}
    for line in open(p):
        if line.startswith("##FASTA"): break
        if line.startswith("##sequence-region"):
            q=line.split()
            if len(q)>=4: data.setdefault(q[1],{"length":int(q[3]),"cds":[]})
            continue
        if line.startswith("#") or "\t" not in line: continue
        f=line.rstrip("\n").split("\t")
        if len(f)<9 or f[2]!="CDS": continue
        d=data.setdefault(f[0],{"length":0,"cds":[]})
        s,e=int(f[3]),int(f[4]); d["length"]=max(d["length"],e)
        lt=(re.search(r"locus_tag=([^;]+)",f[8]) or [None,""])[1]
        gn=(re.search(r"gene=([^;]+)",f[8]) or [None,""])[1]
        pr=(re.search(r"product=([^;]+)",f[8]) or [None,""])[1]
        d["cds"].append((s,e,f[6],lt,gn,pr))
    return data
def locus_lut(g): return {lt:(c,s,e) for c,d in g.items() for s,e,st,lt,gn,pr in d["cds"] if lt}
def load_amr(p):
    out={}
    if not Path(p).exists(): return out
    fh=open(p); h=fh.readline().rstrip("\n").split("\t")
    idx={x.strip():i for i,x in enumerate(h)}; ci=idx.get("Contig id"); si=idx.get("Start")
    for line in fh:
        c=line.rstrip("\n").split("\t")
        if ci is None or si is None or len(c)<=max(ci,si): continue
        try: out.setdefault(c[ci],[]).append(int(c[si]))
        except ValueError: pass
    return out
def load_defense(p,lut):
    out={}
    if not Path(p).exists(): return out
    fh=open(p); h=fh.readline().rstrip("\n").split("\t")
    idx={x.strip():i for i,x in enumerate(h)}; hi=idx.get("hit_id",1)
    for line in fh:
        c=line.rstrip("\n").split("\t")
        if len(c)<=hi: continue
        if c[hi] in lut:
            ct,s,e=lut[c[hi]]; out.setdefault(ct,[]).append((s+e)//2)
    return out
def load_conj(g):
    out={}
    for c,d in g.items():
        for s,e,st,lt,gn,pr in d["cds"]:
            if TRA_RE.search(gn or "") or re.search(r"conjugal|conjugat|T4SS|relaxase",pr or "",re.I):
                out.setdefault(c,[]).append((s+e)//2)
    return out
def load_bgc(as_dir):
    """antiSMASH region files use coordinates local to the region. The position on the
    replicon is in the file comment (Orig. start, Orig. end) and is read from there."""
    out={}
    for rf in sorted(glob.glob(str(Path(as_dir)/"*region*.gbk"))):
        contig=Path(rf).name.split(".region")[0]
        txt=open(rf).read()
        m1=re.search(r"Orig\.\s*start\s*::\s*(\d+)",txt); m2=re.search(r"Orig\.\s*end\s*::\s*(\d+)",txt)
        assert m1 and m2, "no original coordinates in %s" % rf
        out.setdefault(contig,[]).append((int(m1.group(1)),int(m2.group(1))))
    return out
def load_virus(p):
    out={}
    if not Path(p).exists(): return out
    fh=open(p); h=fh.readline().rstrip("\n").split("\t")
    idx={x.strip():i for i,x in enumerate(h)}; ni=idx.get("seq_name",0); co=idx.get("coordinates",3)
    for line in fh:
        c=line.rstrip("\n").split("\t")
        if len(c)<=max(ni,co): continue
        contig=c[ni].split("|")[0]; coord=c[co]
        if coord and coord!="NA" and "-" in coord:
            a,b=coord.split("-"); out.setdefault(contig,[]).append((int(a),int(b)))
    return out
def load_crispr(p):
    out={}
    if not Path(p).exists(): return out
    for line in open(p):
        if line.startswith("#") or "\t" not in line: continue
        f=line.rstrip("\n").split("\t")
        if len(f)<5: continue
        try: out.setdefault(f[0],[]).append((int(f[3])+int(f[4]))//2)
        except ValueError: pass
    return out
def gc_tracks(seq):
    """GC deviation and GC skew (G-C)/(G+C) per window, windows wrapped across the ends.
    5 kb windows with 1 kb steps above 500 kb, 2 kb windows with 400 bp steps otherwise."""
    seq=seq.upper(); L=len(seq)
    window,step=(5000,1000) if L>500000 else (2000,400)
    window=min(window,L); mean=gc_fraction(seq); ext=seq+seq[:window]
    pos=[];dev=[];skew=[]
    for i in range(0,L,step):
        sub=ext[i:i+window]; g=sub.count("G"); c=sub.count("C")
        dev.append(gc_fraction(sub)-mean); skew.append((g-c)/((g+c) or 1)); pos.append((i+window/2.0)%L)
    o=np.argsort(pos)
    return np.array(pos)[o],np.array(dev)[o],np.array(skew)[o]

def draw(ax,cx,cy,R,contig,klass,name,length,seq,data,small,cds=()):
    amr,defn,conj,bgc,vir,crispr=data
    base=CLASS_COLOR[klass]; light=CLASS_LIGHT[klass]
    ang=lambda p:90-360.0*(p/length)
    r_f,r_r,r_c,r_gc,r_sk=R*0.95,R*0.86,R*0.76,R*0.55,R*0.30; w=R*0.06
    ax.add_patch(Wedge((cx,cy),r_f+w/2,0,360,width=w,facecolor=RING_BG,edgecolor="none",zorder=2))
    ax.add_patch(Wedge((cx,cy),r_r+w/2,0,360,width=w,facecolor=RING_BG,edgecolor="none",zorder=2))
    for s_,e_,st_,lt_,gn_,pr_ in cds:
        rr_,col_=(r_f,base) if st_=="+" else (r_r,light)
        ax.add_patch(Wedge((cx,cy),rr_+w/2,ang(e_),ang(s_-1),width=w,facecolor=col_,edgecolor="none",zorder=3))
    step=CLASS_STEP[klass]; roff=RULER_OFF_SM if small else RULER_OFF_BIG; rlab=R+roff
    fs_r=FS_RULER_SM if small else FS_RULER_BIG; lblh=LBL_H_SM if small else LBL_H_BIG
    lowest_label_y=cy-R-roff
    # origin marker at 12 o'clock (each replicon reoriented to dnaA / repA)
    a0=math.radians(90.0)
    ax.plot([cx+R*0.985*math.cos(a0),cx+R*1.03*math.cos(a0)],
            [cy+R*0.985*math.sin(a0),cy+R*1.03*math.sin(a0)],color="#444",lw=1.3,zorder=6)
    ax.text(cx+rlab*math.cos(a0),cy+rlab*math.sin(a0),"0",ha="center",va="center",
            fontsize=fs_r,color="#555",fontweight="medium",zorder=6)
    for p in range(step,length,step):
        a=math.radians(ang(p))
        ax.plot([cx+R*0.985*math.cos(a),cx+R*1.025*math.cos(a)],
                [cy+R*0.985*math.sin(a),cy+R*1.025*math.sin(a)],color="#666",lw=0.9,zorder=6)
        lx=cx+rlab*math.cos(a); ly=cy+rlab*math.sin(a)
        lab=f"{p/1000:.0f}" if klass in ("plasmid","chromidlike") else f"{p/1e6:.1f}"
        ax.text(lx,ly,lab,ha="center",va="center",fontsize=fs_r,color="#888",zorder=6)
        lowest_label_y=min(lowest_label_y, ly-lblh)
    def ticks(ps,col):
        h=R*0.075
        for p in ps:
            if isinstance(p,tuple): p=(p[0]+p[1])//2
            a=math.radians(ang(p))
            ax.plot([cx+(r_c-h)*math.cos(a),cx+(r_c+h)*math.cos(a)],
                    [cy+(r_c-h)*math.sin(a),cy+(r_c+h)*math.sin(a)],
                    color=col,lw=2.6,solid_capstyle="butt",zorder=5)
    ticks(amr.get(contig,[]),CARGO_COLOR["AMR"]); ticks(defn.get(contig,[]),CARGO_COLOR["Defense"])
    ticks(bgc.get(contig,[]),CARGO_COLOR["BGC"]); ticks(conj.get(contig,[]),CARGO_COLOR["Conjugation"])
    ticks(vir.get(contig,[]),CARGO_COLOR["Provirus"]); ticks(crispr.get(contig,[]),CARGO_COLOR["CRISPR-Cas"])
    pos,dev,skew=gc_tracks(str(seq))
    if len(pos):
        gn=np.clip(dev/(np.max(np.abs(dev)) or 1),-1,1); xs=[];ys=[]
        for p,gg in zip(pos,gn):
            a=math.radians(ang(p)); rr=r_gc+gg*(R*0.13); xs.append(cx+rr*math.cos(a)); ys.append(cy+rr*math.sin(a))
        xs.append(xs[0]); ys.append(ys[0]); ax.plot(xs,ys,color="#333",lw=0.55,zorder=4)
        th=np.linspace(0,2*math.pi,361)
        ax.plot(cx+r_sk*np.cos(th),cy+r_sk*np.sin(th),color="#9A9A9A",lw=0.35,zorder=3)
        sn=np.clip(skew/SKEW_MAX[0],-1,1); segp=[];segn=[]
        for p,gg in zip(pos,sn):
            a=math.radians(ang(p)); rr=r_sk+gg*(R*0.13)
            seg=[(cx+r_sk*math.cos(a),cy+r_sk*math.sin(a)),(cx+rr*math.cos(a),cy+rr*math.sin(a))]
            (segp if gg>=0 else segn).append(seg)
        lw_s=max(0.25,min(0.9,72*8.0/100*2*math.pi*r_sk/max(len(pos),1)*1.15))
        ax.add_collection(LineCollection(segp,colors=SKEW_POS,linewidths=lw_s,zorder=4))
        ax.add_collection(LineCollection(segn,colors=SKEW_NEG,linewidths=lw_s,zorder=4))
    lbl=f"{length/1e6:.2f} Mb" if length>=1000000 else f"{length/1000:.0f} kb"
    fs_n=FS_NAME_SM if small else FS_NAME_BIG; fs_s=FS_SIZE_SM if small else FS_SIZE_BIG
    name_min=NAME_MIN_SM if small else NAME_MIN_BIG
    yn=min(cy-R-name_min, lowest_label_y-name_min)
    ax.text(cx,yn,name,ha="center",va="top",fontsize=fs_n,fontweight="medium",zorder=7)
    ax.text(cx,yn-SIZE_GAP,lbl,ha="center",va="top",fontsize=fs_s,color="#555",zorder=7)

def sqrt_radii(lengths,maxR):
    sq=[math.sqrt(x) for x in lengths]; mx=max(sq)
    return [max(maxR*(s/mx),MIN_R) for s in sq]

def worst_bottom(R,roff,lblh,name_min,name_h,size_gap,size_h):
    return (R+roff+lblh) + name_min + name_h + size_gap + size_h

def layout(lengths,steps,prow_gap,names=()):
    r=sqrt_radii(lengths,MAXR)
    chrom_R=r[0]; chromid_R=r[1]; plas=r[2:]; n=len(plas)
    UNIT=72*8.0/100; left_pad=3.0; GAPX=1.2
    chrom_cx=left_pad+RULER_OFF_BIG+chrom_R
    col_cx=chrom_cx+chrom_R+RULER_OFF_BIG+GAPX+RULER_OFF_BIG+chromid_R
    chromid_cy=0.0
    LBc=worst_bottom(chrom_R,RULER_OFF_BIG,LBL_H_BIG,NAME_MIN_BIG,3.2,SIZE_GAP,2.8)
    LBd=worst_bottom(chromid_R,RULER_OFF_BIG,LBL_H_BIG,NAME_MIN_BIG,3.2,SIZE_GAP,2.8)
    def top(cy,rr,sm): return cy+rr+(RULER_OFF_SM if sm else RULER_OFF_BIG)+RULER_PAD
    tops=[top(0,chrom_R,False),top(chromid_cy,chromid_R,False)]
    bots=[-LBc, chromid_cy-LBd]
    lefts=[chrom_cx-chrom_R-RULER_OFF_BIG]; rights=[col_cx+chromid_R+RULER_OFF_BIG]
    cells=[]
    if n:
        nw=[0.56*len(str(s))*FS_NAME_SM/UNIT for s in names[2:]] if len(names)==n+2 else [12.0]*n
        ncol=1 if n==1 else 2; nrow=(n+ncol-1)//ncol
        colws=[max([max(nw[j]+2.3, 2*(plas[j]+RULER_OFF_SM)+0.6) for j in range(n) if j%ncol==c]) for c in range(ncol)]
        up=max(plas)+RULER_OFF_SM+LBL_H_SM+0.6
        down=worst_bottom(max(plas),RULER_OFF_SM,LBL_H_SM,NAME_MIN_SM,2.6,SIZE_GAP,2.4)
        cellh=up+down+1.0
        xl=col_cx+chromid_R+RULER_OFF_BIG+GAPX; xc=[xl+sum(colws[:c])+colws[c]/2 for c in range(ncol)]
        ytop=(nrow*cellh)/2.0
        for j,x in enumerate(plas):
            row,col=divmod(j,ncol)
            cy=ytop-row*cellh-up-0.5
            cells.append((xc[col],cy,x))
            tops.append(cy+up); bots.append(cy-down)
            rights.append(xc[col]+colws[col]/2)
    return dict(chrom_cx=chrom_cx,chrom_R=chrom_R,col_cx=col_cx,chromid_cy=chromid_cy,
                chromid_R=chromid_R,plas=cells,
                top=max(tops),bot=min(bots),left=min(lefts),right=max(rights))

def build():
    keys=list(STRAINS); Ls={}; allskew=[]
    for k in keys:
        cfg=STRAINS[k]; g=parse_gff(cfg["gff"])
        seqs={r.id:r.seq for r in SeqIO.parse(cfg["genome"],"fasta")}
        if "extra_genome" in cfg:
            ex={r.id:r.seq for r in SeqIO.parse(cfg["extra_genome"],"fasta")}
            gx=parse_gff(cfg["extra_gff"]); reps=[]
            for c,kl,nm in cfg["replicons"]:
                if c.startswith("@"):
                    hit=[i for i,q in ex.items() if len(q)==int(c[1:])]
                    assert len(hit)==1, "small plasmid of %s bp not found in %s" % (c[1:],cfg["extra_genome"])
                    c=hit[0]; seqs[c]=ex[c]
                    gm=[d for d in gx.values() if d["length"]==len(ex[c])]
                    assert len(gm)==1, "no annotation record of %d bp in %s" % (len(ex[c]),cfg["extra_gff"])
                    g[c]=gm[0]
                reps.append((c,kl,nm))
            cfg["replicons"]=reps
        for c,_,_ in cfg["replicons"]:
            g[c]["length"]=len(seqs[c])
            allskew.append(float(np.max(np.abs(gc_tracks(str(seqs[c]))[2]))))
        cfg["_g"]=g; cfg["_seqs"]=seqs
        Ls[k]=[g[c]["length"] for c,_,_ in cfg["replicons"]]
    SKEW_MAX[0]=max(allskew); print("common GC skew scale: +/- %.3f" % SKEW_MAX[0])
    want={"J17J1":[2736,672,154],"J31B2":[3137,951,198,120,13,11]}
    for k in keys:
        got=[len(STRAINS[k]["_g"][c]["cds"]) for c,_,_ in STRAINS[k]["replicons"]]
        print("%s  %s CDS drawn per replicon %s, Table 1 says %s" % ("PASS" if got==want[k] else "FAIL",k,got,want[k]))
        for c,_,nm in STRAINS[k]["replicons"]:
            for a_,b_ in sorted(load_bgc(STRAINS[k]["as_dir"]).get(c,[])): print("   %s %s BGC region %d to %d" % (k,nm,a_,b_))
    lay={k:layout(Ls[k],None,PGAP[i],[nm for _,_,nm in STRAINS[k]["replicons"]]) for i,k in enumerate(keys)}
    MARGIN=3; GUTTER=5.2; LEGEND=25
    h0=(lay[keys[0]]["top"]-lay[keys[0]]["bot"])+TITLE_STRIP
    h1=(lay[keys[1]]["top"]-lay[keys[1]]["bot"])+TITLE_STRIP
    YMAX=MARGIN+h0+GUTTER+h1+LEGEND
    box0_top=YMAX-MARGIN
    cy0=box0_top-TITLE_STRIP-lay[keys[0]]["top"]
    box0_bot=cy0+lay[keys[0]]["bot"]
    box1_top=box0_bot-GUTTER
    cy1=box1_top-TITLE_STRIP-lay[keys[1]]["top"]
    CY={keys[0]:cy0,keys[1]:cy1}
    figH=YMAX/(100/8.0)
    fig=plt.figure(figsize=(8.0,figH),dpi=600); fig.patch.set_facecolor("white")
    ax=fig.add_axes([0.01,0.0,0.98,1.0]); ax.set_xlim(0,100); ax.set_ylim(0,YMAX)
    ax.set_aspect("equal"); ax.axis("off")
    box_centers=[]
    for i,k in enumerate(keys):
        cfg=STRAINS[k]; g=cfg["_g"]; L=lay[k]; cy=CY[k]
        lut=locus_lut(g); seqs=cfg["_seqs"]
        data=(load_amr(cfg["amr"]),load_defense(cfg["defense"],lut),load_conj(g),
              load_bgc(cfg["as_dir"]),load_virus(cfg["virus"]),load_crispr(cfg["crispr"]))
        reps=cfg["replicons"]
        (c,kl,nm)=reps[0]; draw(ax,L["chrom_cx"],cy,L["chrom_R"],c,kl,nm,g[c]["length"],seqs[c],data,False,g[c]["cds"])
        (c,kl,nm)=reps[1]; draw(ax,L["col_cx"],cy+L["chromid_cy"],L["chromid_R"],c,kl,nm,g[c]["length"],seqs[c],data,False,g[c]["cds"])
        for (c,kl,nm),(pcx,prow_cy,rr) in zip(reps[2:],L["plas"]):
            draw(ax,pcx,cy+prow_cy,rr,c,kl,nm,g[c]["length"],seqs[c],data,True,g[c]["cds"])
        PAD=2.6
        bx=0.6; rx=99.4
        print(k,"right edge of the maps %.1f of 99.4" % L["right"])
        assert L["right"]+0.2<=rx, "row of replicons is wider than the box: %.1f" % L["right"]
        by=cy+L["bot"]-PAD; bt=cy+L["top"]+TITLE_STRIP+PAD
        ax.add_patch(FancyBboxPatch((bx,by),rx-bx,bt-by,boxstyle="square,pad=0",
                     facecolor="none",edgecolor="#bbbbbb",lw=1.2,zorder=1))
        ax.text((bx+rx)/2, bt-2.0, cfg["species"], ha="center", va="top",
                fontsize=FS_TITLE, fontweight="medium", zorder=7)
        ax.text(bx+2.0, bt-2.0, "AB"[i], ha="left", va="top", fontsize=FS_TITLE+3, fontweight="bold", zorder=7)
        box_centers.append((bx+rx)/2)
    cx_data=sum(box_centers)/len(box_centers)
    cx_fig=ax.transData.transform((cx_data,0))[0]/fig.bbox.width
    rep=[Patch(facecolor=CLASS_COLOR[k],label=l) for k,l in (("chromosome","Chromosome"),("chromid","Chromid"),("chromidlike","Chromid-like replicon"),("plasmid","Plasmid"))]
    rep+=[Patch(facecolor=SKEW_POS,label="GC skew > 0"),Patch(facecolor=SKEW_NEG,label="GC skew < 0")]
    car=[Line2D([0],[0],color=c,lw=4.0,label=k,solid_capstyle="butt") for k,c in CARGO_COLOR.items()]
    fig.legend(handles=rep,loc="lower center",ncol=3,bbox_to_anchor=(cx_fig,0.062),frameon=False,fontsize=FS_LEGEND,handlelength=1.3,columnspacing=1.6)
    fig.legend(handles=car,loc="lower center",ncol=3,bbox_to_anchor=(cx_fig,0.006),frameon=False,fontsize=FS_LEGEND,handlelength=1.7,columnspacing=1.6)
    return fig

def save(fig):
    for base in (STEM,):
        for ext in ("png","svg","pdf"):
            fig.savefig(OUTDIR/f"{base}.{ext}",dpi=int(os.environ.get("FIG_DPI","600")),bbox_inches="tight",facecolor="white")
    print("  wrote png, svg, pdf")

if __name__=="__main__":
    print("OUTDIR =",OUTDIR)
    f=build(); save(f); plt.close(f)
    (OUTDIR/f"{STEM}_caption.txt").write_text(
"Fig. 3. Genome architecture and functional cargo of the two type strains.\n\n"
"Each replicon of A. marinus JCM 17680^T (top) and A. confluentis JCM 31536^T (bottom) is drawn as a separate circular map "
"within a per-strain panel: the chromosome at left, and the chromid (lower right) with the other replicons in a row above it. "
"Circle size is scaled to the square root of replicon length; Plasmids 3 and 4 (asterisks; 12,280 bp and 8,983 bp) are drawn "
"at a fixed minimum radius and are not to scale. Each replicon is oriented to its coordinate origin (0) at the top, and ruler "
"ticks are spaced at a uniform interval per replicon class (0.5 Mb chromosome, 0.2 Mb chromid, 50 kb for the other replicons). "
"From the outermost ring inward: coding sequences on the forward strand and on the reverse strand (lighter), colored by "
"replicon class (gray, chromosome; green, chromid; teal, chromid-like replicon; blue, plasmid); a functional-cargo track "
"marking antimicrobial-resistance genes, anti-phage defense systems, biosynthetic gene clusters, type IV secretion and "
"conjugation genes, CRISPR-Cas, and proviruses (legend); GC content (deviation from the replicon mean, black); and GC skew, "
"calculated as (G-C)/(G+C) in sliding windows and drawn around a zero line with positive and negative values in two colors, "
"on one scale for all replicons.\n\n"
"Methodology: GC content and GC skew in windows of 5 kb with 1 kb steps for replicons larger than 500 kb and 2 kb with 400 bp "
"steps for smaller replicons, with windows wrapped across the ends of each circular sequence. Features from Bakta (CDS), "
"AMRFinderPlus, DefenseFinder, antiSMASH, geNomad and minced.\n")
    print("  wrote caption"); print("DONE")
