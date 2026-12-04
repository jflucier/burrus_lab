#!/usr/bin/env python3
"""gb2gff.py -- convertit un GenBank (SnapGene, NCBI...) en GFF3 utilisable par
annotate_IS91.py.

  gb2gff.py sequences/pCP7.gb > sequences/pCP7.gff
  gb2gff.py sequences/pCP7.gb --seqid pCP7 --drop primer_bind,protein_bind

Points d'attention :
  - Le seqid du GFF doit etre identique au nom de sequence du FASTA
    correspondant (premier mot de l'en-tete '>'), sinon annotate_IS91.py
    n'appariera pas les deux.  Par defaut on prend le nom du LOCUS ; verifiez-le
    avec --seqid si vos deux fichiers divergent.
  - primer_bind est exclu par defaut : un plasmide SnapGene en contient des
    dizaines et ils masqueraient les vrais genes dans la recherche du plus
    proche voisin.
  - Les locations join(...) sont ecrites en un segment par ligne (meme ID), ce
    qui reste correct pour une feature qui chevauche l'origine du plasmide
    circulaire.
  - Les valeurs sont echappees (%3B %3D %2C %26) pour ne pas casser la colonne 9.
"""
import sys, re, argparse

DROP_DEFAULT = "primer_bind,source,protein_bind"
ESC = {"%": "%25", ";": "%3B", "=": "%3D", ",": "%2C", "&": "%26", "\t": "%09", "\n": " "}
def esc(v):
    for k, r in ESC.items(): v = v.replace(k, r)
    return v.strip()

def parse_gb(path):
    """Renvoie (locus, [ (type, [(start,end)], strand, {qualifiers}) ])."""
    locus, feats, inf = None, [], False
    key = loc = None; quals = []
    def flush():
        if key: feats.append((key, loc, quals[:]))
    for raw in open(path, encoding="utf-8", errors="replace"):
        line = raw.rstrip("\n")
        if line.startswith("LOCUS"):
            p = line.split()
            if len(p) > 1: locus = p[1]
            continue
        if line.startswith("FEATURES"): inf = True; continue
        if line.startswith("ORIGIN") or line.startswith("//"):
            if inf: flush(); key, loc, quals = None, None, []
            inf = False; continue
        if not inf or not line.strip(): continue
        if len(line) > 5 and line[5] != " " and not line[:5].strip():
            flush(); key, loc, quals = None, None, []
            p = line[5:].split(None, 1)
            key = p[0]; loc = p[1].strip() if len(p) > 1 else ""
        elif line.strip().startswith("/"):
            quals.append(line.strip())
        elif key is not None:
            if quals: quals[-1] += (" " if quals[-1].rstrip().endswith(",") is False else "") + line.strip()
            elif loc is not None: loc += line.strip()
    flush()
    out = []
    for key, loc, quals in feats:
        if key is None: continue
        strand = "-" if "complement" in (loc or "") else "+"
        segs = [(int(a), int(b)) for a, b in re.findall(r"(\d+)\.\.>?<?(\d+)", loc or "")]
        if not segs:
            m = re.findall(r"(\d+)", loc or "")
            if m: segs = [(int(m[0]), int(m[0]))]
        q = {}
        for s in quals:
            m = re.match(r"/([^=]+)=?(.*)", s)
            if not m: continue
            k, v = m.group(1), m.group(2).strip()
            if v.startswith('"'): v = v.strip('"')
            q.setdefault(k, v or "true")
        out.append((key, segs, strand, q))
    return locus, out

ap = argparse.ArgumentParser()
ap.add_argument("gb"); ap.add_argument("--seqid", default=None)
ap.add_argument("--drop", default=DROP_DEFAULT, help=f"types a exclure (defaut: {DROP_DEFAULT})")
a = ap.parse_args()
drop = {x.strip() for x in a.drop.split(",") if x.strip()}

locus, feats = parse_gb(a.gb)
seqid = a.seqid or locus or "unknown"
end = max((e for _, segs, _, _ in feats for _, e in segs), default=0)
print("##gff-version 3")
print(f"##sequence-region {seqid} 1 {end}")
n = 0
for i, (key, segs, strand, q) in enumerate(feats, 1):
    if key in drop or not segs: continue
    name = q.get("gene") or q.get("label") or q.get("locus_tag") or q.get("product") or key
    prod = q.get("product") or q.get("note") or q.get("label") or key
    at = [f"ID={key}-{i}", f"Name={esc(name)}", f"gene={esc(name)}", f"product={esc(prod)}"]
    if "locus_tag" in q: at.append(f"locus_tag={esc(q['locus_tag'])}")
    if "bound_moiety" in q: at.append(f"bound_moiety={esc(q['bound_moiety'])}")
    for s, e in segs:
        print("\t".join([seqid, "gb2gff", key, str(s), str(e), ".", strand,
                         "0" if key == "CDS" else ".", ";".join(at)]))
        n += 1
sys.stderr.write(f"{seqid}: {n} lignes GFF ecrites ({len(feats)} features lues, exclus: {','.join(sorted(drop))})\n")
