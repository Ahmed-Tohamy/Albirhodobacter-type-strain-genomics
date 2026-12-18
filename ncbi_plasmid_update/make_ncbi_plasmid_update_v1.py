import re, hashlib, glob
P = "/work/tohamy/albirhodobacter_genomes_2026"
JULY = P + "/ncbi_submission/genome_fasta/Albirhodobacter_confluentis_JCM31536.fsa"
SMALL = "/work/tohamy/bmc_revision_v1/job15_v1/bakta_small_v2/small_v2"
POL = glob.glob(P + "/06_reoriented/J31B2/*_polished_reoriented.fasta")

def read_fa(path):
    recs, h, s = [], None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if h is not None: recs.append((h, "".join(s)))
            h, s = line[1:], []
        elif line: s.append(line)
    if h is not None: recs.append((h, "".join(s)))
    return recs

def wrap(seq): return "\n".join(seq[i:i+80] for i in range(0, len(seq), 80))
def md5(seq): return hashlib.md5(seq.upper().encode()).hexdigest()

july = read_fa(JULY)
small = read_fa(SMALL + ".fna")
print("== July headers (kept unchanged)")
for h, s in july: print("  >" + h, "|", len(s), "bp")

# plasmid naming: continue the July pattern if there is one
names = [m.group(1) for h, s in july for m in [re.search(r"\[plasmid-name=([^\]]+)\]", h)] if m]
pat = [re.match(r"^(.*?)(\d+)$", n) for n in names]
if names and all(pat) and len(set(p.group(1) for p in pat)) == 1:
    pre = pat[0].group(1); top = max(int(p.group(2)) for p in pat)
    new_names = [pre + str(top + 1), pre + str(top + 2)]
    print("== July plasmid names:", names, "-> new names:", new_names)
else:
    new_names = ["unnamed1", "unnamed2"]
    print("== WARNING: no numbered plasmid names in the July headers:", names, "-> using", new_names)

extra = " ".join(re.findall(r"\[(?:organism|strain)=[^\]]+\]", july[0][0]))
ids = ["J31B2_p3", "J31B2_p4"]
assert not any(h.split()[0] in ids for h, s in july)
new = []
for (h, s), sid, nm in zip(small, ids, new_names):
    hd = sid + (" " + extra if extra else "") + " [plasmid-name=%s] [topology=circular] [completeness=complete]" % nm
    new.append((hd, s))

with open("Aconfluentis_plasmids_3_4.fsa", "w") as f:
    for h, s in new: f.write(">" + h + "\n" + wrap(s) + "\n")
with open("Aconfluentis_six_replicons.fsa", "w") as f:
    for h, s in july + new: f.write(">" + h + "\n" + wrap(s) + "\n")
gb = open(SMALL + ".gbff").read().replace("contig_1", ids[0]).replace("contig_2", ids[1])
open("Aconfluentis_plasmids_3_4.gbff", "w").write(gb)

label = {3230926: "chromosome", 1050841: "chromid", 194491: "Plasmid 1", 98181: "Plasmid 2", 12280: "Plasmid 3", 8983: "Plasmid 4"}
with open("replicon_table.txt", "w") as f:
    f.write("SeqID\tReplicon\tLength (bp)\tTopology\tStatus\tMD5 of sequence\n")
    for h, s in july: f.write("%s\t%s\t%d\tcircular\tunchanged from SUB16315221\t%s\n" % (h.split()[0], label.get(len(s), "?"), len(s), md5(s)))
    for h, s in new: f.write("%s\t%s\t%d\tcircular\tnew\t%s\n" % (h.split()[0], label.get(len(s), "?"), len(s), md5(s)))

print("== CONTROLS")
ok = sorted(len(s) for h, s in july) == [98181, 194491, 1050841, 3230926]
print("July file has the four expected replicon lengths:", "PASS" if ok else "FAIL")
ok2 = [len(s) for h, s in new] == [12280, 8983]
print("New plasmids are 12,280 and 8,983 bp:", "PASS" if ok2 else "FAIL")
tot = sum(len(s) for h, s in july + new)
print("Total of six replicons:", tot, "PASS" if tot == 4595702 else "FAIL")
bad = sum(len(re.sub("[ACGTacgt]", "", s)) for h, s in july + new)
print("Bases other than A, C, G, T:", bad, "PASS" if bad == 0 else "CHECK")
if POL:
    pm = set(md5(s) for h, s in read_fa(POL[0]))
    same = sum(md5(s) in pm for h, s in july)
    print("July replicons identical to the polished reoriented assembly:", same, "of 4", "PASS" if same == 4 else "DIFFERENT START OR SEQUENCE, tell Claude")
print("GenBank records:", gb.count("\nLOCUS") + gb.startswith("LOCUS"), "| CDS features:", gb.count("  CDS  "))
