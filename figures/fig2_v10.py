#!/usr/bin/env python3
"""Figure 2 v10 (v9 with the final Bakta annotation of Plasmids 3 and 4, job 15) (data part identical to v5; large text, plain background, r in the lower right) (BMC revision, 16 Dec 2026). Was Figure 4 (fig4_v4.py).
Changes from v4: Plasmids 3 and 4 of A. confluentis are added (CDS from the Bakta run in
job12_v1/bakta_small); every codon usage panel shows its number of codons; for Plasmids 3
and 4 the range of r from 2,000 random sets of chromosomal genes with the same number of
codons is given; one row of panels per species. Data and RSCU calculation of the large
replicons are unchanged from v4."""
import sys, os, re, glob
from pathlib import Path
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from Bio import SeqIO
from Bio.Data.CodonTable import standard_dna_table

mpl.rcParams['svg.fonttype'] = 'none'
mpl.rcParams['mathtext.fontset'] = 'custom'
mpl.rcParams['mathtext.rm'] = 'serif:bold'
mpl.rcParams['mathtext.it'] = 'serif:italic:bold'
mpl.rcParams['mathtext.bf'] = 'serif:bold'

PROJECT_ROOT = Path(os.environ["PROJECT_ROOT"])
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("Figure_2_v5.png")
SMALL_DIR = Path("/work/tohamy/bmc_revision_v1/job15_v1/bakta_small_v2")
SMALL_BY_LEN = {12280: "Plasmid 3", 8983: "Plasmid 4"}
N_NULL = 2000
rng = np.random.default_rng(20261216)

COLORS = {"Chromosome": "#999999", "Chromid": "#117733", "Chromid-like replicon": "#44AA99",
          "Plasmid 1": "#0072B2", "Plasmid 2": "#88CCEE", "Plasmid 3": "#CC6677",
          "Plasmid 4": "#DDCC77", "diagonal": "#666666"}

ORTHO_TSV = PROJECT_ROOT / "12_comparative/pangenome/results/Results_May09/Orthogroups/Orthogroups.tsv"
SCO_LIST = PROJECT_ROOT / "12_comparative/pangenome/results/Results_May09/Orthogroups/Orthogroups_SingleCopyOrthologues.txt"

STRAINS = {
    "J17J1": {"species_label": r"$\mathit{A.\ marinus}$", "plain": "A. marinus",
              "ffn": PROJECT_ROOT / "09_annotation/J17J1/bakta/J17J1.ffn",
              "gff": PROJECT_ROOT / "09_annotation/J17J1/bakta/J17J1.gff3",
              "replicons": [("cluster_001_consensus", "Chromosome"), ("cluster_002_consensus", "Chromid"),
                            ("cluster_005_flye_direct", "Chromid-like replicon")]},
    "J31B2": {"species_label": r"$\mathit{A.\ confluentis}$", "plain": "A. confluentis",
              "ffn": PROJECT_ROOT / "09_annotation/J31B2/bakta/J31B2.ffn",
              "gff": PROJECT_ROOT / "09_annotation/J31B2/bakta/J31B2.gff3",
              "replicons": [("cluster_001_consensus", "Chromosome"), ("cluster_002_consensus", "Chromid"),
                            ("cluster_005_consensus", "Plasmid 1"), ("cluster_006_consensus", "Plasmid 2")]},
}

groups = defaultdict(list)
for codon, aa in standard_dna_table.forward_table.items():
    groups[aa].append(codon)
ALL = sorted(c for syn in groups.values() for c in syn)
IDX = {c: i for i, c in enumerate(ALL)}
GROUPS = [[IDX[c] for c in syn] for syn in groups.values()]
THIRD_GC = np.array([1.0 if c[2] in "GC" else 0.0 for c in ALL])

def count_vec(rec):
    v = np.zeros(len(ALL))
    seq = str(rec.seq).upper()
    if len(seq) % 3 != 0:
        return v
    for i in range(0, len(seq) - 2, 3):
        j = IDX.get(seq[i:i+3])
        if j is not None:
            v[j] += 1
    return v

def rscu_vec(cnt):
    out = np.zeros(len(ALL))
    for g in GROUPS:
        tot = cnt[g].sum()
        if tot > 0:
            out[g] = cnt[g] * len(g) / tot
    return out

def locus_to_contig(gff):
    d = {}
    with open(gff) as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            m = re.search(r"locus_tag=([^;]+)", p[8])
            if m:
                d[m.group(1)] = p[0]
    return d

def load_small():
    gffs = sorted(glob.glob(str(SMALL_DIR / "**/*.gff3"), recursive=True))
    ffns = sorted(glob.glob(str(SMALL_DIR / "**/*.ffn"), recursive=True))
    print("Small plasmid files:")
    for x in gffs + ffns:
        print("   ", x)
    tag2rep, seen_len = {}, {}
    for g in gffs:
        length = {}
        with open(g) as f:
            for line in f:
                if line.startswith("##sequence-region"):
                    p = line.split()
                    length[p[1]] = int(p[3])
                    seen_len[p[1]] = int(p[3])
                    continue
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9 or p[2] != "CDS":
                    continue
                m = re.search(r"locus_tag=([^;]+)", p[8])
                if m and length.get(p[0]) in SMALL_BY_LEN:
                    tag2rep[m.group(1)] = SMALL_BY_LEN[length[p[0]]]
    print("   contig lengths found:", seen_len)
    recs, done = defaultdict(list), set()
    for f in ffns:
        for rec in SeqIO.parse(f, "fasta"):
            rep = tag2rep.get(rec.id)
            if rep and rec.id not in done:
                recs[rep].append(rec)
                done.add(rec.id)
    for rep in SMALL_BY_LEN.values():
        if not recs.get(rep):
            sys.exit(f"STOP: no CDS found for {rep}. Check the contig lengths printed above.")
    return recs, set(tag2rep)

print("PROJECT_ROOT =", PROJECT_ROOT)
small_recs, small_tags = load_small()

rows = []
for sid, cfg in STRAINS.items():
    cfg["locus_to_contig"] = locus_to_contig(cfg["gff"])
    cfg["contig_to_repl"] = dict(cfg["replicons"])
    by = defaultdict(list)
    for rec in SeqIO.parse(cfg["ffn"], "fasta"):
        rep = cfg["contig_to_repl"].get(cfg["locus_to_contig"].get(rec.id))
        if rep:
            by[rep].append(rec)
    cfg["order"] = [r for _, r in cfg["replicons"]]
    if sid == "J31B2":
        for rep in ("Plasmid 3", "Plasmid 4"):
            by[rep] = small_recs[rep]
            cfg["order"].append(rep)
    cfg["ncds"] = {r: len(by[r]) for r in cfg["order"]}
    vecs = {r: np.array([count_vec(x) for x in by[r]]) for r in cfg["order"]}
    cfg["cnt"] = {r: vecs[r].sum(axis=0) for r in cfg["order"]}
    cfg["rscu"] = {r: rscu_vec(cfg["cnt"][r]) for r in cfg["order"]}
    chrom = cfg["rscu"]["Chromosome"]
    cfg["r"], cfg["null"] = {}, {}
    cv = vecs["Chromosome"]
    per_gene = cv.sum(axis=1)
    for r in cfg["order"]:
        ncod = int(cfg["cnt"][r].sum())
        gc3 = 100 * float((cfg["cnt"][r] * THIRD_GC).sum()) / ncod
        if r == "Chromosome":
            rows.append([cfg["plain"], r, cfg["ncds"][r], ncod, f"{gc3:.2f}", "1", "", "", ""])
            continue
        rr = float(np.corrcoef(chrom, cfg["rscu"][r])[0, 1])
        cfg["r"][r] = rr
        lo = hi = pct = ""
        if r in ("Plasmid 3", "Plasmid 4"):
            vals = np.empty(N_NULL)
            for k in range(N_NULL):
                order = rng.permutation(len(per_gene))
                cs = np.cumsum(per_gene[order])
                n = int(np.searchsorted(cs, ncod)) + 1
                vals[k] = np.corrcoef(chrom, rscu_vec(cv[order[:n]].sum(axis=0)))[0, 1]
            lo, hi = np.percentile(vals, [2.5, 97.5])
            pct = 100 * float((vals <= rr).mean())
            cfg["null"][r] = (lo, hi, pct, float(vals.min()))
            lo, hi, pct = f"{lo:.4f}", f"{hi:.4f}", f"{pct:.2f}"
        rows.append([cfg["plain"], r, cfg["ncds"][r], ncod, f"{gc3:.2f}", f"{rr:.4f}", lo, hi, pct])

print("\nCODON USAGE TABLE (r must match v4 for the five large replicons)")
head = ["Strain", "Replicon", "CDS", "Codons", "GC3 (%)", "RSCU r with chromosome",
        "Null r 2.5%", "Null r 97.5%", "Percent of null sets at or below the replicon r"]
tsv = OUT.with_name("fig2_v10_codon_usage_table.tsv")
with open(tsv, "w") as f:
    f.write("\t".join(head) + "\n")
    for row in rows:
        f.write("\t".join(str(x) for x in row) + "\n")
        print("   " + " | ".join(str(x) for x in row))
for r, (lo, hi, pct, mn) in STRAINS["J31B2"]["null"].items():
    print(f"   {r}: lowest r among {N_NULL} same-size chromosome sets = {mn:.4f}")

# single-copy orthologs by replicon (first OrthoFinder run, as in v4)
sco_ids = {l.strip() for l in open(SCO_LIST) if l.strip()}
sco_counts = {s: defaultdict(int) for s in STRAINS}
npairs = 0
with open(ORTHO_TSV) as f:
    h = f.readline().rstrip("\n").split("\t")
    a, b = h.index("J17J1"), h.index("J31B2")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[0] not in sco_ids:
            continue
        g1 = [x.strip() for x in p[a].split(",") if x.strip()]
        g2 = [x.strip() for x in p[b].split(",") if x.strip()]
        if len(g1) == 1 and len(g2) == 1:
            npairs += 1
            for sid, g in (("J17J1", g1[0]), ("J31B2", g2[0])):
                rep = STRAINS[sid]["contig_to_repl"].get(STRAINS[sid]["locus_to_contig"].get(g))
                if rep:
                    sco_counts[sid][rep] += 1
print(f"\nSINGLE-COPY ORTHOLOGS (first run): {npairs} pairs")
for sid in STRAINS:
    print("   ", STRAINS[sid]["plain"], dict(sco_counts[sid]))

# check of Plasmids 3 and 4 in any later OrthoFinder run
print("\nCHECK: single-copy orthologs on Plasmids 3 and 4 in other OrthoFinder runs")
small_sco = None
for path in [x for x in os.environ.get("ORTHO_TSVS", "").split(":") if x]:
    n_any = n_sc = 0
    with open(path) as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            cols = [[x.strip() for x in c.split(",") if x.strip()] for c in p[1:]]
            flat = [g for c in cols for g in c]
            if not any(g in small_tags for g in flat):
                continue
            n_any += 1
            filled = [c for c in cols if c]
            is_sc = len(filled) >= 2 and all(len(c) == 1 for c in filled)
            n_sc += is_sc
            print(f"      {p[0]}  members per column {[len(c) for c in cols]}  single-copy pair: {is_sc}")
    print(f"   {path}\n      orthogroups with a Plasmid 3 or 4 gene: {n_any}; single-copy in both genomes: {n_sc}")
    if n_any:
        small_sco = n_sc if small_sco is None else max(small_sco, n_sc)
if small_sco is None:
    print("   WARNING: no OrthoFinder run with Plasmid 3 and 4 genes was found. The zero is NOT written on panel A.")

from matplotlib.gridspec import GridSpecFromSubplotSpec
# figure (v9: r value in the lower right of each panel so no label touches a point; large text; plain background)
fig = plt.figure(figsize=(11.0, 8.2))
gs = GridSpec(2, 1, height_ratios=[1.30, 1.0], hspace=0.46,
              top=0.94, bottom=0.08, left=0.085, right=0.985)
top = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0], width_ratios=[3.3, 2.0], wspace=0.24)
gs_b = GridSpecFromSubplotSpec(1, 2, subplot_spec=top[1], wspace=0.12)
gs_c = GridSpecFromSubplotSpec(1, 5, subplot_spec=gs[1], wspace=0.12)
ax_a = fig.add_subplot(top[0])
bw = 1.10
xpos = {"J17J1": 0.0, "J31B2": 2.95}
totals = {s: sum(sco_counts[s].values()) for s in STRAINS}
mx = max(totals.values())
sep = mx * 0.105
for sid, cfg in STRAINS.items():
    i = xpos[sid]
    bottom, last = 0, -1e18
    for rep in cfg["order"]:
        c = sco_counts[sid].get(rep, 0)
        if c == 0:
            continue
        ax_a.bar(i, c, bw, bottom=bottom, color=COLORS[rep], edgecolor="black", linewidth=0.7, zorder=3)
        if c >= 150:
            ax_a.text(i, bottom + c/2, f"{rep}\n{c:,}", ha="center", va="center", fontsize=11.5, color="white",
                      fontweight="bold", path_effects=[pe.withStroke(linewidth=1.8, foreground="black")], zorder=4)
        else:
            ty = max(bottom + c/2, last + sep)
            ax_a.annotate(f"{rep}: {c}".replace("like replicon", "like\nreplicon"),
                          xy=(i + bw/2 - 0.02, bottom + c/2), xytext=(i + bw/2 + 0.14, ty), fontsize=12.5,
                          fontweight="bold", color=COLORS[rep], va="center", ha="left",
                          arrowprops=dict(arrowstyle="-", color=COLORS[rep], lw=1.0), zorder=5)
            last = ty
        bottom += c
    if sid == "J31B2" and small_sco == 0:
        ax_a.text(i + bw/2 + 0.14, last + sep, "Plasmids 3 and 4: 0", fontsize=12.5, fontweight="bold",
                  color="#333333", va="center", ha="left", zorder=5)
    ax_a.text(i, totals[sid] + mx*0.03, f"n = {totals[sid]:,}", ha="center", va="bottom", fontsize=13.5, fontweight="bold")
ax_a.set_xticks([xpos["J17J1"], xpos["J31B2"]])
ax_a.set_xticklabels([STRAINS["J17J1"]["species_label"], STRAINS["J31B2"]["species_label"]], fontsize=15.0)
ax_a.set_ylabel("Single-copy orthologs", fontsize=14.0, fontweight="bold", labelpad=8)
ax_a.set_title("A.  Shared single-copy orthologs", loc="left", fontsize=16.0, fontweight="bold", pad=12)
for sp in ("top", "right"):
    ax_a.spines[sp].set_visible(False)
ax_a.grid(False)
ax_a.set_xlim(-0.70, 5.95)
ax_a.set_ylim(0, mx * 1.36)
ax_a.tick_params(labelsize=12.0)

vmax = 1.08 * max(float(cfg["rscu"][r].max()) for cfg in STRAINS.values() for r in cfg["order"])
slots = {"J17J1": [gs_b[0, 0], gs_b[0, 1]], "J31B2": [gs_c[0, q] for q in range(5)]}
for sid, cfg in STRAINS.items():
    reps = [r for r in cfg["order"] if r != "Chromosome"]
    x = cfg["rscu"]["Chromosome"]
    for q, rep in enumerate(reps):
        ax = fig.add_subplot(slots[sid][q])
        y = cfg["rscu"][rep]
        slope, icpt = np.polyfit(x, y, 1)
        ax.plot([0, vmax], [0, vmax], color="#9a9a9a", linestyle="-", linewidth=1.0, zorder=1)
        ax.plot([0, vmax], [icpt, icpt + slope * vmax], color=COLORS[rep], linewidth=2.0, zorder=2)
        ax.scatter(x, y, s=30, c=COLORS[rep], edgecolors="black", linewidths=0.5, alpha=0.85, zorder=3)
        lab = rep.replace("like replicon", "like\nreplicon")
        ax.text(0.04, 0.98, lab, transform=ax.transAxes, ha="left", va="top",
                fontsize=11.5 if "\n" in lab else 12.5, fontweight="bold", linespacing=1.2)
        ax.text(0.97, 0.05, f"$r$ = {cfg['r'][rep]:.4f}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=12.5, fontweight="bold")
        ax.set_xlim(0, vmax); ax.set_ylim(0, vmax); ax.set_aspect("equal")
        ax.set_anchor("S" if sid == "J17J1" else "C")
        ax.set_xticks([0, 1, 2, 3]); ax.set_yticks([0, 1, 2, 3])
        ax.tick_params(labelsize=12.0)
        ax.grid(False)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if q == 0:
            ax.set_ylabel("Replicon RSCU", fontsize=14.0, fontweight="bold", labelpad=6)
            ax.set_title(f"{'B' if sid == 'J17J1' else 'C'}.  {cfg['species_label']}  codon usage", loc="left",
                         fontsize=16.0, fontweight="bold", pad=12)
        else:
            ax.set_yticklabels([])
        if q == (len(reps) - 1) // 2:
            ax.set_xlabel("Chromosome RSCU", fontsize=14.0, fontweight="bold")
            ax.xaxis.set_label_coords(0.5 if len(reps) % 2 else 1.06, -0.20)

plt.savefig(OUT, dpi=600, bbox_inches="tight", facecolor="white")
plt.savefig(OUT.with_suffix(".svg"), format="svg", bbox_inches="tight", facecolor="white")
print(f"\nSaved {OUT} and {OUT.with_suffix('.svg')}")
print(f"Saved {tsv}")
