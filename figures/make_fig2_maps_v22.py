#!/usr/bin/env python3
"""Writes fig2_maps_v22.py from fig3_v21.py (17 Dec 2026). Changes only the look:
larger text, the two species boxes at one width with a small gap, more room between the
small plasmids, legend in two rows of three. No data step is changed."""
import sys
NEW_LAYOUT = """def layout(lengths,steps,prow_gap,names=()):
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
"""
src=open(sys.argv[1]).read()
def rep(a,b,n=1):
    global src
    assert src.count(a)==n, "expected %d of: %s (found %d)" % (n,a[:60],src.count(a))
    src=src.replace(a,b)
rep('STEM = "Figure_3_genome_architecture"','STEM = "Figure_2_genome_architecture_v22"')
rep('MAXR=22.0','MAXR=15.5')
rep('RULER_OFF_BIG=3.0; RULER_OFF_SM=2.4','RULER_OFF_BIG=3.9; RULER_OFF_SM=3.2')
rep('SIZE_GAP=2.8; RULER_PAD=2.6','SIZE_GAP=4.0; RULER_PAD=3.2')
rep('LBL_H_BIG=1.0; LBL_H_SM=0.9','LBL_H_BIG=1.5; LBL_H_SM=1.3')
rep('NAME_MIN_BIG=1.8; NAME_MIN_SM=1.5','NAME_MIN_BIG=2.4; NAME_MIN_SM=2.0')
rep('PGAP={0:4.0,1:5.0}','PGAP={0:5.0,1:6.0}')
rep('TITLE_STRIP=7.0','TITLE_STRIP=9.0')
rep('FS_RULER_BIG=8.0; FS_RULER_SM=6.8','FS_RULER_BIG=12.5; FS_RULER_SM=10.5')
rep('FS_NAME_BIG=11.0; FS_NAME_SM=9.5','FS_NAME_BIG=17.0; FS_NAME_SM=12.5')
rep('FS_SIZE_BIG=9.5;  FS_SIZE_SM=8.0','FS_SIZE_BIG=14.5;  FS_SIZE_SM=12.0')
rep('FS_TITLE=14.0; FS_LEGEND=12.0','FS_TITLE=21.0; FS_LEGEND=16.0')
# room under each map for the larger labels
rep('worst_bottom(max_plas,RULER_OFF_SM,LBL_H_SM,NAME_MIN_SM,1.7,SIZE_GAP,1.5)','worst_bottom(max_plas,RULER_OFF_SM,LBL_H_SM,NAME_MIN_SM,2.6,SIZE_GAP,2.4)')
rep('NAME_MIN_BIG,2.0,SIZE_GAP,1.8)','NAME_MIN_BIG,3.2,SIZE_GAP,2.8)',2)
# new layout: chromosome, then chromid, then the small replicons in a grid of two columns
a=src.index("def layout(lengths,steps,prow_gap):"); b=src.index("def build():")
src=src[:a]+NEW_LAYOUT+"\n"+src[b:]
rep('    lay={k:layout(Ls[k],None,PGAP[i]) for i,k in enumerate(keys)}','    lay={k:layout(Ls[k],None,PGAP[i],[nm for _,_,nm in STRAINS[k]["replicons"]]) for i,k in enumerate(keys)}')
# boxes: one width, small gap, more room for a two-row legend
rep('MARGIN=4; GUTTER=10; LEGEND=15','MARGIN=3; GUTTER=7.5; LEGEND=25')
rep('        bx=max(L["left"]-PAD,0.6); rx=min(L["right"]+PAD,99.4)','        bx=0.6; rx=99.4\n        assert L["right"]+0.2<=rx, "row of replicons is wider than the box: %.1f" % L["right"]')
rep('ncol=6,bbox_to_anchor=(cx_fig,0.032),frameon=False,fontsize=FS_LEGEND-2.5,handlelength=1.3,columnspacing=1.1)',
    'ncol=3,bbox_to_anchor=(cx_fig,0.062),frameon=False,fontsize=FS_LEGEND,handlelength=1.3,columnspacing=1.6)')
rep('ncol=6,bbox_to_anchor=(cx_fig,0.009),frameon=False,fontsize=FS_LEGEND-1,handlelength=1.7,columnspacing=1.3)',
    'ncol=3,bbox_to_anchor=(cx_fig,0.006),frameon=False,fontsize=FS_LEGEND,handlelength=1.7,columnspacing=1.6)')
rep('fig.savefig(OUTDIR/f"{base}.{ext}",dpi=600,','fig.savefig(OUTDIR/f"{base}.{ext}",dpi=int(os.environ.get("FIG_DPI","600")),')
rep('for base in (STEM,STEM+"_notitle"):','for base in (STEM,):')
rep('        bx=0.6; rx=99.4\n','        bx=0.6; rx=99.4\n        print(k,"right edge of the maps %.1f of 99.4" % L["right"])\n')
rep('print("  wrote all 6 files")','print("  wrote png, svg, pdf")')
open(sys.argv[2],"w").write(src); print("wrote",sys.argv[2])
