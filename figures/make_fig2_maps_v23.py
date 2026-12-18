#!/usr/bin/env python3
"""Writes fig2_maps_v23.py from fig2_maps_v22.py (17 Dec 2026). Look only:
no asterisks on Plasmids 3 and 4; the two panels share one border line; panel letters A and B."""
import sys
src=open(sys.argv[1]).read()
def rep(a,b,n=1):
    global src
    assert src.count(a)==n, "expected %d of: %s (found %d)" % (n,a[:60],src.count(a))
    src=src.replace(a,b)
rep('"Figure_2_genome_architecture_v22"','"Figure_2_genome_architecture_v23"')
rep('("@12280","plasmid","Plasmid 3*")','("@12280","plasmid","Plasmid 3")')
rep('("@8983","plasmid","Plasmid 4*")','("@8983","plasmid","Plasmid 4")')
rep('MARGIN=3; GUTTER=7.5; LEGEND=25','MARGIN=3; GUTTER=5.2; LEGEND=25')
rep('boxstyle="round,pad=0,rounding_size=2.0"','boxstyle="square,pad=0"')
rep('        box_centers.append((bx+rx)/2)','        ax.text(bx+2.0, bt-2.0, "AB"[i], ha="left", va="top", fontsize=FS_TITLE+3, fontweight="bold", zorder=7)\n        box_centers.append((bx+rx)/2)')
open(sys.argv[2],"w").write(src); print("wrote",sys.argv[2])
