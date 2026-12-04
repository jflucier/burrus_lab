#!/usr/bin/env python3
"""summarize_IS91.py v2 -- a lancer sur la table ANNOTEE (annotate_IS91.py).

Corrections v1 -> v2
  - Table par EVENEMENT (IS91_events.tsv) : v1 ne gardait qu'un evenement par
    clone, ce qui rendait impossible la question "nouveaux evenements vs
    expansion clonale".
  - Denominateurs coherents : les pourcentages sont calcules sur les evenements
    retenus (QC), plus un comptage separe des clones.
  - Les non-evenements sont exclus des frequences : donor_intact (plasmide
    donneur non excise), assembly_redundant (meme reseau sur plusieurs contigs),
    cartographie faible, contigs chimeriques.  Ils restent comptes a part.
  - Utilise target_site (tetranucleotide normalise) et non target_4nt, qui pour
    une copie interne de tandem contient la jonction terIS-oriIS (CTCG).
  - Nouvelles sorties : sites (hotspots), architecture des tandems, genes.

Usage: summarize_IS91.py analysis/IS91_insertions_annot.tsv analysis/samples.tsv analysis/ [analysis/IS91_mu.tsv]
"""
import csv, sys, os
from collections import defaultdict, Counter

ev_f, samp_f, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
mu_f = sys.argv[4] if len(sys.argv) > 4 else None
TMAP = {"pxo38km": "pOX38Km", "ecoli_chr": "chromosome"}
# classes qui representent un evenement d'insertion reel
REAL = {"simple", "tandem", "OET", "OET_candidate", "cointegrate", "ori_side_donor",
        "donor_both_sides", "rearranged_junction", "repeat_site", "mu_junction", "other_junction"}
# classes exclues des frequences (artefacts / non-evenements)
EXCL = {"donor_intact", "assembly_redundant", "ori_only", "ter_only"}

def w(path, header, lines):
    with open(os.path.join(outdir, path), "w") as fh:
        fh.write("\t".join(header) + "\n")
        for l in lines: fh.write("\t".join(str(x) for x in l) + "\n")

samples = {r["sample"].strip(): r for r in csv.DictReader(open(samp_f, encoding="utf-8-sig"), delimiter="\t")}
rows = list(csv.DictReader(open(ev_f), delimiter="\t"))

# ---------- une ligne par evenement ----------
events, dropped = [], []
for r in rows:
    if r["copy_index"] != "1": continue
    ec = r.get("event_class_v2", r["event_class"])
    if ec.startswith("partial_"): continue
    rec = dict(r); rec["ec"] = ec
    qc_ok = (ec in REAL and ec not in EXCL
             and "cartographie faible" not in r.get("flag", "")
             and "chimerique" not in r.get("flag", ""))
    rec["qc"] = "pass" if qc_ok else "fail"
    (events if ec not in EXCL else dropped).append(rec)

# dedoublonne les evenements fusionnes (cointegrats) par event_uid
byuid = defaultdict(list)
for e in events:
    byuid[e.get("event_uid") or f"{e['barcode']}:{e['contig']}:{e['array_id']}"].append(e)
uniq = []
for u, ms in byuid.items():
    e = dict(ms[0])
    e["n_junctions"] = len(ms)
    e["junctions"] = ";".join(f"{m['left_ref']}>{m['right_ref']}" for m in ms)
    uniq.append(e)
events = uniq

ECOLS = ["barcode", "is_type", "exp_target", "passage", "bio_rep", "clone", "contig", "assignation",
         "ec", "qc", "flag", "n_copies", "array_arch", "junction_types", "array_open", "strand",
         "arr_start", "arr_end", "len_vs_expected", "target_site", "target_site_pos", "target_site_strand",
         "site_ref", "site_pos", "dist_to_oriC", "near_oriC", "ins_strand_on_ref", "replichore", "leading_strand",
         "target_on_lagging_template", "gene", "locus_tag", "product", "location", "dist_to_gene",
         "left_ref", "left_gene", "left_location", "right_ref", "right_gene", "right_location",
         "n_junctions", "junctions", "coint_donor", "coint_junctions", "coint_span", "coint_genes",
         "left_map", "right_map", "ref_gap", "on_target", "event_uid"]
w("IS91_events.tsv", ECOLS, [[e.get(c, "NA") for c in ECOLS] for e in
                             sorted(events, key=lambda e: (e["barcode"], e["contig"], e["array_id"]))])

K = [e for e in events if e["qc"] == "pass"]       # evenements retenus

# ---------- table par clone ----------
by_bc = defaultdict(list)
for e in events: by_bc[e["barcode"]].append(e)
mu = defaultdict(list)
if mu_f and os.path.exists(mu_f):
    for r in csv.DictReader(open(mu_f), delimiter="\t"): mu[r["barcode"]].append(r)

CCOLS = ["barcode", "is_type", "exp_target", "passage", "bio_rep", "clone", "n_events", "n_events_qc",
         "n_on_target", "max_copies", "archs", "classes", "target_sites", "genes",
         "mu_present", "mu_n", "mu_states", "n_excluded"]
clones = []
for bc, s in sorted(samples.items()):
    ev = by_bc.get(bc, []); k = [e for e in ev if e["qc"] == "pass"]
    m = mu.get(bc, [])
    nex = sum(1 for d in dropped if d["barcode"] == bc)
    clones.append([bc, s["type_IS"], TMAP.get(s["cible_IS"].lower(), s["cible_IS"]), s["passage"],
                   s["N_biol"], s["clone"], len(ev), len(k),
                   sum(e["on_target"] == "yes" for e in ev),
                   max([int(e["n_copies"]) for e in k] or [0]),
                   ";".join(sorted({e.get("array_arch", "NA") for e in k})) or "NA",
                   ";".join(f"{a}={b}" for a, b in Counter(e["ec"] for e in ev).most_common()) or "none_detected",
                   ";".join(sorted({e.get("target_site", "NA") for e in k} - {"NA"})) or "NA",
                   ";".join(sorted({e.get("gene", "NA") for e in k} - {"NA"})) or "NA",
                   "yes" if m else "no", len(m),
                   "+".join(sorted({x["state"] for x in m})) or "NA", nex])
w("IS91_per_clone.tsv", CCOLS, clones)

# ---------- frequences ----------
def freq(keys, fn):
    g = defaultdict(list); gc = defaultdict(set)
    for e in K: g[tuple(e[k] for k in keys)].append(e)
    for c in clones:
        d = dict(zip(CCOLS, c))
        gc[tuple(d[{"is_type": "is_type", "exp_target": "exp_target", "passage": "passage",
                     "bio_rep": "bio_rep"}[k]] for k in keys)].add(d["barcode"])
    hdr = keys + ["n_clones", "n_clones_avec_evt", "n_events_qc", "n_simple", "n_tandem", "n_cointegrate",
                  "n_OET", "n_autre", "pct_tandem_evt", "pct_cointegrate_evt",
                  "copies_moy_tandem", "copies_max", "pct_HT", "pct_inverse", "n_mu_clones"]
    lines = []
    for key in sorted(set(list(g) + list(gc))):
        ev = g.get(key, []); bcs = gc.get(key, set())
        n = len(ev) or 0
        c = Counter(e["ec"] for e in ev)
        tand = [e for e in ev if int(e["n_copies"]) > 1]
        cop = [int(e["n_copies"]) for e in tand]
        arch = Counter(e.get("array_arch", "NA") for e in ev if int(e["n_copies"]) > 1)
        nht = arch.get("head_to_tail", 0); ninv = sum(v for a, v in arch.items() if a.startswith("inverted"))
        mus = sum(1 for cl in clones if dict(zip(CCOLS, cl))["mu_present"] == "yes"
                  and tuple(dict(zip(CCOLS, cl))[k] for k in keys) == key)
        lines.append(list(key) + [len(bcs), len({e["barcode"] for e in ev}), n,
                     c["simple"], c["tandem"], c["cointegrate"], c["OET"] + c["OET_candidate"],
                     n - c["simple"] - c["tandem"] - c["cointegrate"] - c["OET"] - c["OET_candidate"],
                     f"{100*len(tand)/n:.1f}" if n else "NA",
                     f"{100*c['cointegrate']/n:.1f}" if n else "NA",
                     f"{sum(cop)/len(cop):.2f}" if cop else "NA", max(cop) if cop else 0,
                     f"{100*nht/(nht+ninv):.1f}" if nht + ninv else "NA",
                     f"{100*ninv/(nht+ninv):.1f}" if nht + ninv else "NA", mus])
    w(fn, hdr, lines)

freq(["is_type", "exp_target", "passage"], "IS91_freq_by_passage.tsv")
freq(["is_type", "exp_target", "passage", "bio_rep"], "IS91_freq_by_rep.tsv")

# ---------- sites : hotspots ----------
sites = defaultdict(list)
for e in K:
    if e.get("site_pos", "NA") in ("NA", ""): continue
    tp = e.get("target_site_pos", "NA")
    sites[(e["is_type"], e["site_ref"], tp if tp not in ("NA", "") else e["site_pos"])].append(e)
SC = ["is_type", "site_ref", "site_pos", "target_site", "target_site_strand", "n_events", "n_clones",
      "n_bio_reps", "passages", "ins_strand_on_ref", "replichore", "dist_to_oriC", "near_oriC", "target_on_lagging_template",
      "copies_min", "copies_max", "gene", "locus_tag", "product", "location", "barcodes"]
w("IS91_sites.tsv", SC, [[k[0], k[1], k[2], e0.get("target_site", "NA"), e0.get("target_site_strand", "NA"),
                          len(v), len({e["barcode"] for e in v}), len({e["bio_rep"] for e in v}),
                          ",".join(sorted({e["passage"] for e in v})),
                          ",".join(sorted({e["ins_strand_on_ref"] for e in v})),
                          e0.get("replichore", "NA"), e0.get("dist_to_oriC", "NA"), e0.get("near_oriC", "NA"),
                          ",".join(sorted({e.get("target_on_lagging_template", "NA") for e in v})),
                          min(int(e["n_copies"]) for e in v), max(int(e["n_copies"]) for e in v),
                          e0.get("gene", "NA"), e0.get("locus_tag", "NA"), e0.get("product", "NA"),
                          e0.get("location", "NA"), ",".join(sorted({e["barcode"] for e in v}))]
                         for k, v in sorted(sites.items(), key=lambda x: -len(x[1])) for e0 in [v[0]]])

# ---------- genes touches ----------
genes = defaultdict(list)
for e in K:
    if e.get("gene", "NA") not in ("NA", ""): genes[(e["is_type"], e["gene"], e.get("location", "NA"))].append(e)
w("IS91_genes.tsv", ["is_type", "gene", "location", "locus_tag", "product", "n_events", "n_clones", "sites"],
  [[k[0], k[1], k[2], v[0].get("locus_tag", "NA"), v[0].get("product", "NA"), len(v),
    len({e["barcode"] for e in v}), ",".join(sorted({str(e.get("site_pos", "NA")) for e in v}))]
   for k, v in sorted(genes.items(), key=lambda x: -len(x[1]))])

sys.stderr.write(f"{len(events)} evenements ({len(K)} retenus QC), {len(dropped)} non-evenements exclus\n")
sys.stderr.write("ecrit: IS91_events.tsv IS91_per_clone.tsv IS91_freq_by_passage.tsv "
                 "IS91_freq_by_rep.tsv IS91_sites.tsv IS91_genes.tsv\n")
