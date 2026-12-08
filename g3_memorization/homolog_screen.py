#!/usr/bin/env python3
"""
G3 homolog screen (committee-mandated, load-bearing).

Blocking coordinate-recall of a receptor's own post-cutoff alternate state is NOT
enough: a stereotyped family motion can transfer from a homolog whose alternate
state was deposited pre-cutoff. For each post-cutoff candidate pair (receptor R,
alternate state S released after the strict cutoff), we find the closest OTHER
receptor R' that has state S solved PRE-cutoff and report max sequence identity.
Candidate is 'memorization-suspect' if that identity >= threshold (we report 25/30/40/50%).

Honest limits (as the committee stressed):
  * identity < 30% does NOT prove clean if the activation MECHANISM is shared across
    the family (conformational transfer can exceed what identity predicts).
  * this does not address MSA/template leakage at inference (templates must be
    date-filtered and frozen for any downstream generation claim).
  * so the output is 'identity-leakage-controlled candidates', an UPPER bound on clean.
"""
import json, sys, time
from pathlib import Path
from collections import defaultdict
import requests
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
STRICT = "2023-06-01"       # Boltz-2 cutoff (corrected)
AF2    = "2018-04-30"

_al = PairwiseAligner()
_al.substitution_matrix = substitution_matrices.load("BLOSUM62")
_al.open_gap_score = -11; _al.extend_gap_score = -1
_al.target_end_gap_score = 0.0; _al.query_end_gap_score = 0.0

SEQCACHE = DATA / "seqs.json"
_seqs = json.loads(SEQCACHE.read_text()) if SEQCACHE.exists() else {}

def seq_of(prot):
    if prot in _seqs: return _seqs[prot]
    gcache = DATA / f"gn_{prot}.json"
    try:
        if gcache.exists():
            d = json.loads(gcache.read_text())
        else:
            d = requests.get(f"https://gpcrdb.org/services/residues/extended/{prot}/", timeout=60).json()
        s = "".join(r["amino_acid"] for r in d if r.get("amino_acid"))
    except Exception:
        s = ""
    _seqs[prot] = s
    return s

def identity(a, b):
    if not a or not b: return 0.0
    aln = _al.align(a, b)[0]
    ti, qi = aln.indices
    m = sum(1 for t, q in zip(ti, qi) if t >= 0 and q >= 0 and a[t] == b[q])
    return 100.0 * m / min(len(a), len(b))

def main():
    allstructs = json.loads((DATA/"structures_all.json").read_text())
    dates = json.loads((DATA/"rcsb_dates.json").read_text())
    by_rec = defaultdict(list)
    for s in allstructs: by_rec[s["protein"]].append(s)

    def release(pdb): return (dates.get(pdb, {}) or {}).get("release", "") or ""

    # per receptor: earliest release per state
    earliest = {}  # (rec,state) -> release
    for rec, structs in by_rec.items():
        for st in ("Active", "Inactive"):
            rels = [release(x["pdb_code"]) for x in structs if x["state"] == st and release(x["pdb_code"])]
            if rels: earliest[(rec, st)] = min(rels)

    # receptors having state S PRE-cutoff (the leakage donors)
    donors = {"Active": [], "Inactive": []}
    for (rec, st), rel in earliest.items():
        if rel <= STRICT:
            donors[st].append(rec)

    # rebuild post-cutoff candidate pairs at STRICT=2023-06-01
    cands = []
    for rec, structs in by_rec.items():
        if (rec,"Active") in earliest and (rec,"Inactive") in earliest:
            ra, ri = earliest[(rec,"Active")], earliest[(rec,"Inactive")]
            later_state, later_rel = ("Active", ra) if ra > ri else ("Inactive", ri)
            if later_rel > STRICT:
                cands.append((rec, structs[0]["class"], later_state, later_rel,
                              min(ra,ri), ra, ri))

    rows = []
    for rec, cls, S, later_rel, earlier_rel, ra, ri in cands:
        rseq = seq_of(rec)
        best = (0.0, None)
        for donor in donors[S]:
            if donor == rec: continue
            idn = identity(rseq, seq_of(donor))
            if idn > best[0]: best = (idn, donor)
        both_post = earlier_rel > STRICT
        rows.append({"receptor": rec, "class": cls, "alt_state": S, "alt_release": later_rel,
                     "both_states_post_cutoff": both_post,
                     "closest_precutoff_homolog_in_altstate": best[1],
                     "max_identity_pct": round(best[0],1)})
        print(f"{rec:14s} {cls[:14]:14s} alt={S:8s} {later_rel}  "
              f"closest_precut_{S}_homolog={best[1]} id={best[0]:.1f}%  "
              f"{'BOTH_POST' if both_post else ''}", flush=True)

    SEQCACHE.write_text(json.dumps(_seqs))
    rows.sort(key=lambda r: r["max_identity_pct"])
    out = {"strict_cutoff": STRICT, "n_candidates": len(rows)}
    for thr in (25,30,40,50):
        out[f"clean_below_{thr}pct"] = [r for r in rows if r["max_identity_pct"] < thr]
    out["all"] = rows
    (DATA/"g3_homolog_screen.json").write_text(json.dumps(out, indent=2))

    rep = ["# G3 homolog screen (identity-leakage control)",
           f"Generated {time.strftime('%Y-%m-%d')}   strict cutoff (Boltz-2) = {STRICT}",
           f"- post-cutoff candidate pairs at {STRICT}: **{len(rows)}**",
           f"- survive <25% identity to any pre-cutoff alt-state homolog: **{len(out['clean_below_25pct'])}**",
           f"- survive <30%: **{len(out['clean_below_30pct'])}**",
           f"- survive <40%: **{len(out['clean_below_40pct'])}**",
           f"- survive <50%: **{len(out['clean_below_50pct'])}**",
           "", "## candidates surviving the <30% identity screen (the real shortlist)"]
    for r in out["clean_below_30pct"]:
        rep.append(f"- {r['receptor']} [{r['class']}] alt={r['alt_state']} {r['alt_release']} "
                   f"closest={r['closest_precutoff_homolog_in_altstate']} id={r['max_identity_pct']}% "
                   f"{'BOTH-POST' if r['both_states_post_cutoff'] else ''}")
    if not out["clean_below_30pct"]:
        rep.append("- NONE — every candidate has a >=30% pre-cutoff homolog in the alternate state.")
    rep += ["", "## full ranked table (lowest identity = cleanest first)"]
    for r in rows:
        rep.append(f"- {r['max_identity_pct']:5.1f}%  {r['receptor']} alt={r['alt_state']} "
                   f"<- {r['closest_precutoff_homolog_in_altstate']}")
    (DATA/"g3_homolog_report.md").write_text("\n".join(rep))
    print("\n" + "\n".join(rep[:12]))

if __name__ == "__main__":
    main()
