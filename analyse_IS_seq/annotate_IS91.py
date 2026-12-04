#!/usr/bin/env python3
"""annotate_IS91.py -- post-traitement de IS91_insertions.tsv.

Fait, dans cet ordre :
  1. Reconstruit le site d'insertion sur la reference et NORMALISE le
     tetranucleotide cible.  Corrige le decalage d'1 nt (ref_gap=3 / 'GAA' ->
     site reel GTTC) qui creait une fausse classe 'TTCA'.
  2. Reclasse les evenements :
       - donor_intact          : plasmide donneur non excise (ref_gap ~ expected)
       - cointegrate           : ori_side_donor + OET du meme contig partageant
                                 les bornes de l'IS dans le donneur = UNE structure
       - assembly_redundant    : meme reseau replique sur plusieurs contigs d'un
                                 assemblage fragmente (meme barcode, meme flanc,
                                 meme architecture)
       - low_mapping_quality   : flanc cartographie sur < IS91_MIN_SEEDS amorces
  3. Replichore et brin avance/retarde, a partir du biais GC cumule (ou de
     coordonnees oriC/ter fournies).
  4. Annotation des genes a partir du GFF (gene chevauchant, ou gene le plus
     proche si intergenique).

Usage:
  annotate_IS91.py analysis/IS91_insertions.tsv sequences/ analysis/IS91_insertions_annot.tsv \
      [--gff sequences/GCF_056501015.1_ASM5650101v1_genomic.gff] \
      [--oric POS] [--ter POS]

Colonnes de brin :
  leading_strand            brin dont la sequence est celle du brin avance neosynthetise.
                            C'est le MEME brin physique que la matrice du brin retarde,
                            donc l'ADN transitoirement simple brin de la fourche.
  target_on_lagging_template  le motif GTTC/CTTG est-il porte par ce brin.
  dist_to_oriC              distance circulaire signee a oriC (negatif = en amont).

Convention replichore : R1 = d'oriC vers ter dans le sens des coordonnees
croissantes (brin + = brin avance) ; R2 = l'autre.  Verifiez le sens avec
--oric/--ter si votre assemblage n'est pas dans l'orientation standard.
"""
import sys, os, csv, re, argparse
from collections import defaultdict, Counter

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]
CANON = ("GTTC", "CTTG")
MIN_SEEDS = int(os.environ.get("IS91_MIN_SEEDS", "20"))
LABEL2FILE = {"CHR": "GCF_056501015.1_ASM5650101v1_genomic.fna", "POX38": "pOX38Km.fa",
              "pCP54": "pCP54.fa", "pCP55": "pCP55.fa", "pCP7": "pCP7.fa", "MU": "Mu.fa"}
MAPRE = re.compile(r"^(\w+):([\w.]+):(\d+)\(([+-]),(\d+)s,(\d+)loci\)$")

def parse_map(m):
    x = MAPRE.match(m or "")
    if not x: return None
    return dict(label=x.group(1), ref=x.group(2), pos=int(x.group(3)),
                strand=x.group(4), nseeds=int(x.group(5)), nloci=int(x.group(6)))

def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n is not None: d[n].append(l)
    return {k: "".join(v).upper() for k, v in d.items()}

# ---------- 1. site cible normalise ----------
def target_site(fw, lpos, gap, strand):
    """Cherche GTTC/CTTG a la jonction, en tolerant +/-1 nt de decalage d'alignement.
    Renvoie (motif, position 1-based du 1er nt du motif, brin, decalage applique)."""
    if fw is None or gap == "NA": return ("NA", "NA", "NA", "NA")
    try: gap = int(gap)
    except ValueError: return ("NA", "NA", "NA", "NA")
    if not (0 <= gap <= 6): return ("NA", "NA", "NA", "NA")
    RL = len(fw); ext = fw + fw
    best = None
    for off in (0, 1, -1, 2, -2):
        if strand == "+": s0 = lpos + off          # 0-based du 1er nt du motif candidat
        else:             s0 = lpos - 1 - gap - off
        if s0 < 0: s0 += RL
        w = ext[s0:s0 + 4]
        if len(w) < 4: continue
        for brin, seqm in (("+", w), ("-", rc(w))):
            if seqm in CANON:
                score = abs(off)
                if best is None or score < best[0]:
                    best = (score, seqm, s0 % RL + 1, brin, off)
    if best is None: return ("non_canonique", "NA", "NA", "NA")
    return (best[1], best[2], best[3], best[4])

# ---------- 3. replichore ----------
DNAA_BOX = ["TTATCCACA", "TGTGGATAA", "TTATCCAAA", "TTTGGATAA", "TTATACACA", "TGTGTATAA"]

def find_oric(seq, nmin=4, win=500):
    """oriC = l'unique grappe dense de boites DnaA. Beaucoup plus precis que le
    biais GC (centaine de bases contre dizaines de kb). Renvoie (centre, n, lo, hi)
    pour la meilleure grappe, ou None."""
    L = len(seq); ext = seq + seq[:win * 4]
    hits = sorted({m.start() + 1 for b in DNAA_BOX for m in re.finditer(b, ext) if m.start() < L})
    best = None
    for i, h in enumerate(hits):
        grp = [x for x in hits[i:] if x - h < win]
        if len(grp) >= nmin and (best is None or len(grp) > best[1]):
            best = ((h + grp[-1]) // 2, len(grp), h, grp[-1])
    return best

def gc_skew_landmarks(seq, win=10000):
    """oriC ~ minimum du biais GC cumule, terminus ~ maximum.
    Renvoie (None, ter) si le cumul ne descend jamais sous sa valeur de depart :
    dans ce cas le minimum n'est pas localise, il coincide avec le point de depart
    et la fonction ne peut pas le distinguer d'une absence de signal."""
    cum, lo, hi, lop, hip = 0, 0, 0, 0, 0
    for i in range(0, len(seq) - win + 1, win):
        w = seq[i:i + win]
        cum += w.count("G") - w.count("C")
        if cum < lo: lo, lop = cum, i + win // 2
        if cum > hi: hi, hip = cum, i + win // 2
    return (lop + 1 if lo < 0 else None), hip + 1

def replichore(pos, oric, term, RL):
    """R1 = d'oriC vers ter en coordonnees croissantes."""
    d1 = (pos - oric) % RL          # distance d'oriC en avant
    d2 = (term - oric) % RL
    return ("R1", "+") if d1 <= d2 else ("R2", "-")   # (replichore, brin avance)

# ---------- 4. annotation GFF ----------
def unesc(v):
    return re.sub(r"%([0-9A-Fa-f]{2})", lambda m: chr(int(m.group(1), 16)), v)

def load_gff(path):
    feats = defaultdict(list)
    if not path or not os.path.exists(path): return feats
    want = {"gene", "pseudogene", "CDS", "tRNA", "rRNA", "ncRNA", "misc_feature",
            "rep_origin", "promoter", "mobile_element", "regulatory", "oriT"}
    for l in open(path):
        if l.startswith("##FASTA"): break
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in want: continue
        at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        feats[f[0]].append((int(f[3]), int(f[4]), f[6], f[2],
                            at.get("gene") or at.get("Name") or at.get("locus_tag") or "NA",
                            at.get("locus_tag", "NA"),
                            unesc(at.get("product", at.get("gene_biotype", "NA")))))
    for k in feats: feats[k].sort()
    return feats

def annotate(feats, ref, pos):
    fl = feats.get(ref) or feats.get(ref.split(".")[0])
    if not fl: return ("NA",) * 6
    over = [f for f in fl if f[0] <= pos <= f[1]]
    if over:
        pri = [f for f in over if f[3] in ("CDS", "tRNA", "rRNA", "ncRNA")] or over
        f = pri[0]
        return (f[4], f[5], f[6], f[2], "genique", 0)
    best, bd = None, None
    for f in fl:
        d = 0 if f[0] <= pos <= f[1] else min(abs(f[0] - pos), abs(f[1] - pos))
        if bd is None or d < bd: best, bd = f, d
    return (best[4], best[5], best[6], best[2], "intergenique", bd)

# ---------- main ----------
ap = argparse.ArgumentParser()
ap.add_argument("ins"); ap.add_argument("seqdir"); ap.add_argument("out")
ap.add_argument("--gff", default=None, help="un ou plusieurs GFF separes par des virgules (chromosome, pOX38Km, pCP7...)")
ap.add_argument("--oric", type=int, default=None); ap.add_argument("--ter", type=int, default=None)
a = ap.parse_args()

REFSEQ = {}
for lab, fn in LABEL2FILE.items():
    p = os.path.join(a.seqdir, fn)
    if os.path.exists(p):
        for n, s in read_fasta(p).items(): REFSEQ[(lab, n)] = s
    else:
        sys.stderr.write(f"note: reference absente {p}\n")
feats = defaultdict(list)
for g in (a.gff or "").split(","):
    for k, v in load_gff(g.strip()).items(): feats[k].extend(v)
for k in feats: feats[k].sort()

# bornes de l'element (ter -> ori) dans chaque replicon donneur, pour delimiter
# le segment de donneur emporte dans un cointegrat
def locate(sub, fw):
    for q, st in ((sub, "+"), (rc(sub), "-")):
        i = fw.find(q[:40])
        if i >= 0: return i, st
    return None, None
ELEM = {}
try:
    TER = list(read_fasta(os.path.join(a.seqdir, "ter.fa")).values())[0]
    ORI = list(read_fasta(os.path.join(a.seqdir, "ori.fa")).values())[0]
    for (lab, nm), fw in REFSEQ.items():
        if lab not in ("pCP54", "pCP55", "pCP7"): continue
        ts, tst = locate(TER, fw); os_, ost = locate(ORI, fw)
        if ts is None or os_ is None: continue
        if tst == "+": lo, hi = ts + 1, os_ + len(ORI)
        else:          lo, hi = os_ + 1, ts + len(TER)
        ln = (hi - lo) % len(fw)
        # l'element doit etre un segment plausible ET laisser de la place au
        # squelette : chez pCP54/pCP55 il fait tout le plasmide -> rejete
        if 300 <= ln < 0.9 * len(fw): ELEM[lab] = (lo, hi)
except (IndexError, FileNotFoundError, OSError):
    sys.stderr.write("note: ter.fa/ori.fa introuvables -> pas de calcul du segment donneur\n")
if ELEM: sys.stderr.write("element localise: " + ", ".join(f"{k} {v[0]}-{v[1]}" for k, v in ELEM.items()) + "\n")

CHR = next(((k, v) for k, v in REFSEQ.items() if k[0] == "CHR"), None)
ORIC = TERM = None
NEAR_ORIC = int(os.environ.get("IS91_NEAR_ORIC", "2000"))   # zone ou le replichore est indefini
if CHR:
    skew_oric, TERM = gc_skew_landmarks(CHR[1])
    box = find_oric(CHR[1])
    if box:
        ORIC, src = box[0], f"grappe de {box[1]} boites DnaA {box[2]}-{box[3]}"
    elif skew_oric:
        ORIC, src = skew_oric, "minimum du biais GC cumule"
    else:
        src = "AUCUNE"
        sys.stderr.write("ATTENTION: oriC non localise (aucune grappe de boites DnaA, et le biais GC\n"
                         "           cumule ne descend jamais sous sa valeur de depart). Les colonnes\n"
                         "           replichore / leading_strand / target_on_lagging_template seront NA.\n"
                         "           Fournissez --oric pour les calculer.\n")
    if a.oric: ORIC, src = a.oric, "fourni par --oric"
    if a.ter: TERM = a.ter
    if ORIC and skew_oric and abs(((skew_oric - ORIC + len(CHR[1]) // 2) % len(CHR[1])) - len(CHR[1]) // 2) > 50000:
        sys.stderr.write(f"ATTENTION: les deux estimations d'oriC divergent ({ORIC} vs {skew_oric} par biais GC)\n")
    sys.stderr.write(f"chromosome {CHR[0][1]} {len(CHR[1])} bp | oriC={ORIC} ({src}) | ter~{TERM}"
                     f" | zone indefinie +/-{NEAR_ORIC} bp\n")

rows = list(csv.DictReader(open(a.ins), delimiter="\t"))
IN = rows[0].keys() if rows else []
NEW = ["event_class_v2", "flag", "target_site", "target_site_pos", "target_site_strand", "site_offset",
       "site_ref", "site_pos", "dist_to_oriC", "near_oriC", "replichore", "leading_strand", "target_on_lagging_template",
       "gene", "locus_tag", "product", "gene_strand", "location", "dist_to_gene",
       "left_ref", "left_gene", "left_location", "left_dist",
       "right_ref", "right_gene", "right_location", "right_dist",
       "coint_donor", "coint_junctions", "coint_span", "coint_genes", "event_uid"]

arrays = {}
for r in rows:
    if r["event_class"] in ("ori_only", "ter_only") or r["event_class"].startswith("partial_"): continue
    if r["copy_index"] != "1": continue
    arrays[(r["barcode"], r["contig"], r["array_id"])] = r

# -- 2a-0. donneur intact : ref_gap ~ expected entre deux flancs donneur (PAS un evenement) --
DONOR_INTACT_TOL = 20
intact = set()
for k, r in arrays.items():
    if r["event_class"] not in ("donor_both_sides", "donor_intact"): continue
    try: g, e = int(r["ref_gap"]), int(r["expected_len"])
    except (ValueError, KeyError): continue
    if abs(g - e) <= DONOR_INTACT_TOL: intact.add(k)

# -- 2a. cointegrats : ori_side_donor + OET du meme contig partageant les bornes du donneur --
coint = {}
by_contig = defaultdict(list)
for k, r in arrays.items(): by_contig[(r["barcode"], r["contig"])].append((k, r))
for kc, lst in by_contig.items():
    don = defaultdict(list)
    for k, r in lst:
        if k in intact: continue
        for side in ("left_map", "right_map"):
            m = parse_map(r[side])
            if m and m["label"].startswith("pCP"): don[(m["label"], m["pos"])].append(k)
    # deux reseaux differents partageant une meme borne du donneur = une seule structure
    groups = defaultdict(set)
    for (lab, pos), ks in don.items():
        for k in ks: groups[lab].add(k)
    for lab, ks in groups.items():
        cls = {arrays[k]["event_class"] for k in ks}
        if len(ks) >= 2 and cls & {"OET"} and cls & {"ori_side_donor", "donor_both_sides"}:
            uid = f"COINT:{kc[0]}:{kc[1]}:{lab}"
            for k in ks: coint[k] = uid

# -- 2a-bis. segment de donneur emporte par chaque cointegrat --
coint_info = {}
members = defaultdict(list)
for k, uid in coint.items(): members[uid].append(k)
for uid, ks in members.items():
    byl = defaultdict(set)
    for k in ks:
        for sd in ("left_map", "right_map"):
            m = parse_map(arrays[k][sd])
            if m and m["label"] in ELEM: byl[(m["label"], m["ref"])].add(m["pos"])
    for (lab, nm), ps in byl.items():
        if len(ps) < 2: continue
        fw = REFSEQ[(lab, nm)]; RL = len(fw); elo, ehi = ELEM[lab]
        a_, b_ = max(ps), min(ps)
        span = (b_ - a_) % RL
        mid = (elo + ((ehi - elo) % RL) // 2 - 1) % RL + 1     # milieu de l'element
        if ((mid - a_) % RL) <= span:                           # mauvais arc : prendre l'autre
            a_, b_ = b_, a_; span = (b_ - a_) % RL
        gl = sorted({f[4] for f in feats.get(nm, [])
                     if ((f[0] - a_) % RL) <= span and ((f[1] - a_) % RL) <= span
                     and not (elo <= f[0] <= ehi)})
        coint_info[uid] = (f"{lab}:{nm}", f"{a_}>{b_}", span, ",".join(gl) or "NA")
        break

# -- 2b. redondance d'assemblage : meme barcode, meme flanc cartographie, meme architecture --
sig = defaultdict(list)
for k, r in arrays.items():
    m = parse_map(r["left_map"]) or parse_map(r["right_map"])
    if not m: continue
    if r["assignation"] != "partiel_chimere": continue      # ne vise que les assemblages fragmentes
    sig[(r["barcode"], m["label"], m["ref"], m["pos"] // 50, r.get("array_arch", "NA"))].append(k)
redundant = {}
for s, ks in sig.items():
    if len(ks) < 2: continue
    ks.sort(key=lambda k: (-int(arrays[k]["n_copies"]), arrays[k]["contig"]))
    for k in ks[1:]: redundant[k] = f"REDUND:{ks[0][0]}:{ks[0][1]}:{ks[0][2]}"

out = csv.writer(open(a.out, "w", newline=""), delimiter="\t")
out.writerow(list(IN) + NEW)
stats = Counter()
for r in rows:
    key = (r["barcode"], r["contig"], r["array_id"])
    ec, flag, uid = r["event_class"], "", f"{r['barcode']}:{r['contig']}:{r['array_id']}"
    lm, rm = parse_map(r["left_map"]), parse_map(r["right_map"])
    seeds = [x["nseeds"] for x in (lm, rm) if x]
    if ec not in ("ori_only", "ter_only") and not ec.startswith("partial_"):
        if key in intact:    ec, flag = "donor_intact", "plasmide donneur non excise : pas un evenement"
        elif key in redundant: ec, flag, uid = "assembly_redundant", "redondance d'assemblage", redundant[key]
        elif key in coint:   ec, flag, uid = "cointegrate", "jonctions fusionnees", coint[key]
        elif seeds and min(seeds) < MIN_SEEDS: flag = "cartographie faible"
        if r["assignation"] == "partiel_chimere" and ec != "assembly_redundant":
            flag = (flag + "; " if flag else "") + "contig chimerique"
    site = ("NA",) * 4; sref = spos = "NA"
    rep = lead = lag = doric = near = "NA"
    ann = ("NA",) * 6
    side = []
    for m in (lm, rm):                      # annotation des DEUX flancs
        if m:
            g = annotate(feats, m["ref"], m["pos"])
            side += [f"{m['label']}:{m['ref']}:{m['pos']}", g[0], g[4], g[5]]
        else:
            side += ["NA"] * 4
    hm = lm or rm
    if hm and (hm["label"], hm["ref"]) in REFSEQ and r["ref_gap"] not in ("NA", ""):
        fw = REFSEQ[(hm["label"], hm["ref"])]
        if lm and rm and lm["ref"] == rm["ref"]:
            site = target_site(fw, lm["pos"], r["ref_gap"], lm["strand"])
        sref, spos = f"{hm['label']}:{hm['ref']}", hm["pos"]
        if hm["label"] == "CHR" and ORIC and TERM:
            RL = len(fw)
            rep, lead = replichore(hm["pos"], ORIC, TERM, RL)
            d = (hm["pos"] - ORIC) % RL                 # distance signee a oriC (circulaire)
            doric = d if d <= RL // 2 else d - RL
            # lead = brin dont la sequence est celle du brin avance ; c'est le meme brin
            # physique que la matrice du brin retarde (ADN transitoirement simple brin).
            # Le motif cible porte l'information : target_site_strand == lead  =>  motif
            # sur la matrice du brin retarde.  Repli sur ins_strand_on_ref si pas de motif.
            near = "yes" if abs(doric) <= NEAR_ORIC else "no"
            if near == "yes":
                # a l'interieur de la region d'initiation les deux fourches coexistent :
                # le replichore n'a pas de sens, ne pas compter ces sites comme preuve
                rep = lead = lag = "indefini"
            else:
                ts = site[2] if site[2] in ("+", "-") else None
                if ts: lag = "yes" if ts == lead else "no"
                else:
                    ins = r.get("ins_strand_on_ref", "NA")
                    if ins in ("plus", "minus"):
                        lag = "yes" if ("+" if ins == "plus" else "-") != lead else "no"
        ann = annotate(feats, hm["ref"], hm["pos"])
    elif hm:
        sref, spos = f"{hm['label']}:{hm['ref']}", hm["pos"]
        ann = annotate(feats, hm["ref"], hm["pos"])
    stats[ec] += 1
    out.writerow([r[c] for c in IN] + [ec, flag, site[0], site[1], site[2], site[3],
                                       sref, spos, doric, near, rep, lead, lag] + list(ann) + side
                 + list(coint_info.get(uid, ("NA", "NA", "NA", "NA"))) + [uid])
sys.stderr.write("classes apres reclassification:\n")
for k, v in stats.most_common(): sys.stderr.write(f"  {k:24s}{v:5d}\n")
