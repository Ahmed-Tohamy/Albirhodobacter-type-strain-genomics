f = "Aconfluentis_plasmids_3_4.gbff"
t = open(f).read()
recs = t.split("//\n")
names = ["unnamed4", "unnamed5"]
out = []
for rec, old, new in zip(recs[:2], ["unnamed1", "unnamed2"], names):
    rec = rec.replace("DEFINITION  plasmid %s, complete sequence." % old,
                      "DEFINITION  Albirhodobacter confluentis strain JCM 31536 plasmid %s,\n            complete sequence." % new)
    rec = rec.replace("SOURCE      None\n  ORGANISM  .\n            .",
                      "SOURCE      Albirhodobacter confluentis\n  ORGANISM  Albirhodobacter confluentis\n            Bacteria; Pseudomonadati; Pseudomonadota; Alphaproteobacteria;\n            Rhodobacterales; Paracoccaceae; Albirhodobacter.")
    rec = rec.replace('/mol_type="genomic DNA"\n                     /plasmid="%s"' % old,
                      '/organism="Albirhodobacter confluentis"\n                     /mol_type="genomic DNA"\n                     /strain="JCM 31536"\n                     /plasmid="%s"' % new)
    out.append(rec)
new_t = "//\n".join(out) + "//\n"
open(f, "w").write(new_t)
ok = all(x in new_t for x in ['/plasmid="unnamed4"', '/plasmid="unnamed5"', '/strain="JCM 31536"']) and "unnamed1" not in new_t and "unnamed2" not in new_t and "ORGANISM  ." not in new_t
print("CDS features:", new_t.count("     CDS  "), "(expected 24)")
print("Header fix:", "PASS" if ok and new_t.count("     CDS  ") == 24 else "FAIL")
