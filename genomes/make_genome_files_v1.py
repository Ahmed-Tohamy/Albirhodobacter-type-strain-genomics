import re, hashlib
P = "/work/tohamy/albirhodobacter_genomes_2026"
W = "/work/tohamy/bmc_revision_v1"
LIN = ("            Bacteria; Pseudomonadati; Pseudomonadota; Alphaproteobacteria;\n"
       "            Rhodobacterales; Paracoccaceae; Albirhodobacter.\n")
SETS = [
 dict(org="Albirhodobacter marinus", strain="JCM 17680", out="Albirhodobacter_marinus_JCM17680",
      gb=[P + "/09_annotation/J17J1/bakta/J17J1.gbff"],
      ref=P + "/ncbi_submission/genome_fasta/Albirhodobacter_marinus_JCM17680.fsa",
      total=3779645, cds=3562,
      recs=[(2873276, "Amar_chromosome", "chromosome", None),
            (739025, "Amar_chromid", "chromid", '/note="chromid"'),
            (167344, "Amar_chromidlike", "chromid-like replicon", '/note="chromid-like replicon"')]),
 dict(org="Albirhodobacter confluentis", strain="JCM 31536", out="Albirhodobacter_confluentis_JCM31536",
      gb=[P + "/09_annotation/J31B2/bakta/J31B2.gbff", W + "/ncbi_plasmid_update_v1/Aconfluentis_plasmids_3_4.gbff"],
      ref=W + "/ncbi_plasmid_update_v1/Aconfluentis_six_replicons.fsa",
      total=4595702, cds=4430,
      recs=[(3230926, "Acon_chromosome", "chromosome", None),
            (1050841, "Acon_chromid", "chromid", '/note="chromid"'),
            (194491, "Acon_plasmid1", "plasmid 1", '/plasmid="Plasmid 1"'),
            (98181, "Acon_plasmid2", "plasmid 2", '/plasmid="Plasmid 2"'),
            (12280, "Acon_plasmid3", "plasmid 3", '/plasmid="Plasmid 3"'),
            (8983, "Acon_plasmid4", "plasmid 4", '/plasmid="Plasmid 4"')]),
]
OLD = ["Paenirhodobacter", "Rhodobacteraceae sp", "megaplasmid", "small_plasmid", "plasmid_2", "plasmid_3",
       "unnamed", "cluster_0", '"J17J1"', '"J31B2"']

def md5(s): return hashlib.md5(s.upper().encode()).hexdigest()
def wrap(s): return "\n".join(s[i:i+80] for i in range(0, len(s), 80))
def read_fa(path):
    out, s = [], None
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if s is not None: out.append("".join(s))
            s = []
        elif line: s.append(line)
    out.append("".join(s)); return out
def seq_of(rec): return re.sub(r"[\d\s/]", "", rec.split("\nORIGIN", 1)[1]).upper()

def fix(rec, sid, label, qual, org, strain):
    f = rec.split("\n", 1)[0].split()
    length, date = int(f[2]), f[-1]
    rec = "LOCUS       %-16s %11d bp    DNA     circular BCT %s" % (sid, length, date) + rec[rec.index("\n"):]
    rec = re.sub(r"DEFINITION  .*?\n(?=ACCESSION)",
                 "DEFINITION  %s strain %s %s,\n            complete sequence.\n" % (org, strain, label), rec, count=1, flags=re.S)
    rec = re.sub(r"ACCESSION   [^\n]*\n", "ACCESSION   %s\n" % sid, rec, count=1)
    rec = re.sub(r"VERSION     [^\n]*\n", "VERSION     %s\n" % sid, rec, count=1)
    rec = re.sub(r"SOURCE      [^\n]*\n", "SOURCE      %s\n" % org, rec, count=1)
    rec = re.sub(r"  ORGANISM  [^\n]*\n(?:            [^\n]*\n)*", "  ORGANISM  %s\n%s" % (org, LIN), rec, count=1)
    m = re.search(r"     source          [^\n]*\n", rec)
    s = m.end()
    e = s + re.search(r"\n     [A-Za-z_]", "\n" + rec[s:]).start()
    keep = [l for l in rec[s:e].splitlines() if not re.match(r"\s+/(organism|strain|plasmid|chromosome|mol_type|note)=", l)]
    new = ['/organism="%s"' % org, '/mol_type="genomic DNA"', '/strain="%s"' % strain] + ([qual] if qual else [])
    block = "".join(" " * 21 + q + "\n" for q in new) + "".join(l + "\n" for l in keep)
    return rec[:s] + block + rec[e:]

allok = True
for S in SETS:
    by_len = {}
    for path in S["gb"]:
        for r in open(path).read().split("//\n"):
            if r.strip(): by_len[int(r.split("\n", 1)[0].split()[2])] = r + "//\n"
    gb_out, fa_out, seqs = [], [], []
    for length, sid, label, qual in S["recs"]:
        rec = fix(by_len[length], sid, label, qual, S["org"], S["strain"])
        sq = seq_of(rec); seqs.append(sq)
        gb_out.append(rec)
        fa_out.append(">%s %s strain %s %s, complete sequence\n%s\n" % (sid, S["org"], S["strain"], label, wrap(sq)))
    gb = "".join(gb_out)
    open(S["out"] + ".gbff", "w").write(gb)
    open(S["out"] + ".fasta", "w").write("".join(fa_out))
    refm = set(md5(x) for x in read_fa(S["ref"]))
    c1 = [len(x) for x in seqs] == [r[0] for r in S["recs"]]
    c2 = sum(len(x) for x in seqs) == S["total"]
    c3 = all(md5(x) in refm for x in seqs) and len(refm) == len(seqs)
    c4 = gb.count("\n     CDS  ") == S["cds"]
    left = {o: gb.count(o) for o in OLD if gb.count(o)}
    print("=====", S["org"], S["strain"])
    print("replicon lengths as expected:", "PASS" if c1 else "FAIL")
    print("genome total %d bp:" % sum(len(x) for x in seqs), "PASS" if c2 else "FAIL")
    print("every sequence identical to the file sent to NCBI:", "PASS" if c3 else "FAIL, tell Claude")
    print("protein-coding genes %d:" % gb.count("\n     CDS  "), "PASS" if c4 else "FAIL")
    print("old names left:", left if left else "none, PASS")
    allok = allok and c1 and c2 and c3 and c4 and not left
print("\nALL CONTROLS:", "PASS" if allok else "FAIL")
