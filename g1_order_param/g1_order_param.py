#!/usr/bin/env python3
"""
G1 — GPCR state order parameter (CryoDynamics, ported to GPCRs).

The canonical class-A activation signature is the outward swing of TM6 at the
cytoplasmic face, which opens the transducer cavity. We measure it as the Ca-Ca
distance between two conserved GPCRdb generic positions:
    TM3  3.50x50  (the DRY-motif Arg, the TM3 cytoplasmic anchor)
    TM6  6.30x30  (the cytoplasmic end of TM6, the mobile element)

Why this satisfies the plan's design constraints:
  * cheap, training-free, all-atom: one interatomic distance.
  * scored by SEQUENCE ALIGNMENT, not residue index: generic numbers are assigned
    by aligning each PDB chain to the UniProt receptor sequence (immune to the
    construct renumbering / BRIL-T4L fusions that corrupt residue-indexed scoring).
  * signed so active/inactive take opposite values: Omega = d - D0, with a FIXED
    pre-registered convention constant D0 (NOT fit to the data), so active (TM6 out,
    large d) is positive and inactive (small d) is negative.
  * superposition-free: an internal Ca-Ca distance is invariant to superposition,
    removing a whole class of alignment pitfalls the transporter parameter had.

Validation (the legitimate, non-circular claim): across the two-state panel, does
Omega take opposite signs / separate the experimental active vs inactive pair?
This is measured directly on experimental structures (no generated models, no
second geometric label) -> NOT subject to the circularity trap.

Scope limit (stated, as in the reliability paper): this parameter is for the
canonical TM6 activation switch. Receptors whose functional states differ by
another motion are out of scope until shown otherwise. Class C/F activation also
involves TM6 at the cytoplasmic face but geometry differs; we report per-class so
generalisation is measured, not assumed.
"""
import requests, json, sys, io, gzip, time
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.Align import PairwiseAligner, substitution_matrices
import warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
CIF  = DATA / "cif"; CIF.mkdir(parents=True, exist_ok=True)
OUT  = ROOT / "g1_order_param"; OUT.mkdir(exist_ok=True)

D0 = 10.0          # fixed signed-convention constant (Angstrom); pre-registered, not fit
GN_TM3 = "3.50x50"
GN_TM6 = "6.30x30"

THREE2ONE = {
 'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
 'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
 'THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','SEP':'S','TPO':'T','PTR':'Y',
 'HID':'H','HIE':'H','HIP':'H','CSO':'C','CME':'C'}

_aligner = PairwiseAligner()
_aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
_aligner.open_gap_score = -11
_aligner.extend_gap_score = -1
_aligner.target_end_gap_score = 0.0
_aligner.query_end_gap_score = 0.0

def get_generic_map(protein):
    """protein entry_name -> {uniprot_seqnum: (aa, generic_or_None)} and full seq string."""
    cache = DATA / f"gn_{protein}.json"
    if cache.exists():
        d = json.loads(cache.read_text())
    else:
        r = requests.get(f"https://gpcrdb.org/services/residues/extended/{protein}/", timeout=90)
        if r.status_code != 200:
            return None, None
        d = r.json(); cache.write_text(json.dumps(d))
    seq = {}; gn = {}
    for res in d:
        n = res["sequence_number"]; seq[n] = res["amino_acid"]
        g = res.get("display_generic_number")
        if g: gn[n] = g
    return seq, gn

def fetch_cif(pdb):
    p = CIF / f"{pdb}.cif"
    if p.exists() and p.stat().st_size > 0:
        return p
    r = requests.get(f"https://files.rcsb.org/download/{pdb}.cif", timeout=120)
    if r.status_code != 200:
        return None
    p.write_text(r.text); return p

def chain_residues(cifpath, chain_id):
    """ordered [(auth_seqnum, one_letter, CA_coord or None)] for the receptor chain."""
    st = MMCIFParser(QUIET=True).get_structure("s", str(cifpath))
    model = next(iter(st))
    if chain_id not in [c.id for c in model]:
        # fall back to first polypeptide chain
        chain_id = next(iter(model)).id
    chain = model[chain_id]
    out = []
    for res in chain:
        if res.id[0] != " ":          # skip hetero/water
            continue
        rn = res.resname.strip()
        aa = THREE2ONE.get(rn)
        if aa is None:
            continue
        ca = res["CA"].coord if "CA" in res else None
        out.append((res.id[1], aa, ca))
    return out, chain_id

def map_generic_to_structure(uni_seq, uni_gn, pdb_res):
    """Align PDB chain seq to UniProt receptor seq; return {generic: CA_coord}.

    Fusion guard: a generic-number assignment is accepted ONLY if the aligned PDB
    residue's amino acid matches the UniProt reference at that position. BRIL/T4L
    fusion inserts in ICL3 (author numbering in the 900s-1100s) otherwise spuriously
    align onto TM6 generic positions and produce garbage distances. Verified: this
    gate is exactly what distinguished the 4 false 'inversions' (fusion residue, aa
    mismatch) from true receptor residues."""
    maxn = max(uni_seq); target = "".join(uni_seq.get(i, "X") for i in range(1, maxn+1))
    query = "".join(aa for (_, aa, _) in pdb_res)
    if len(query) < 30:
        return {}
    aln = _aligner.align(target, query)[0]
    tgt_idx, qry_idx = aln.indices  # arrays, -1 for gaps (Biopython >=1.80)
    q2uni = {}
    for t, q in zip(tgt_idx, qry_idx):
        if t >= 0 and q >= 0:
            q2uni[q] = t + 1
    # pdb index k -> aa, for neighbor-consistency check
    k_aa = {k: aa for k, (_, aa, _) in enumerate(pdb_res)}
    def in_contiguous_block(k, uni):
        """Accept only if k sits in a contiguous, correctly-aligned receptor segment:
        neighbours +-1,+-2 must map to uni+-1,+-2 with matching identity (<=1 miss).
        Defeats a fusion residue that coincidentally matches the reference aa (e.g.
        opsb 9QP4 auth948 Glu == uni241 Glu) but has no consistent neighbourhood."""
        miss = 0; checked = 0
        for off in (-2, -1, 1, 2):
            kn = k + off
            if kn not in k_aa:  # chain terminus
                continue
            checked += 1
            if q2uni.get(kn) != uni + off or k_aa[kn] != uni_seq.get(uni + off):
                miss += 1
        return checked >= 2 and miss <= 1
    out = {}; rejected = []
    for k, (auth, aa, ca) in enumerate(pdb_res):
        uni = q2uni.get(k)
        if uni is None: continue
        g = uni_gn.get(uni)
        if not g or ca is None: continue
        if uni_seq.get(uni) != aa or not in_contiguous_block(k, uni):  # fusion/misalignment guard
            rejected.append((g, auth, aa, uni_seq.get(uni)))
            continue
        out[g] = np.asarray(ca, float)
    out["_rejected"] = rejected
    return out

def best_struct_per_state(structs, state):
    ss = [x for x in structs if x["state"] == state and x.get("resolution")]
    if not ss: return None
    return min(ss, key=lambda x: x["resolution"])

def omega_for(pdb, chain, uni_seq, uni_gn):
    cif = fetch_cif(pdb)
    if cif is None: return None, "no_cif"
    try:
        pdb_res, used = chain_residues(cif, chain)
    except Exception as e:
        return None, f"parse_err:{str(e)[:30]}"
    gmap = map_generic_to_structure(uni_seq, uni_gn, pdb_res)
    rej = {g for (g,_,_,_) in gmap.get("_rejected", [])}
    if GN_TM3 not in gmap or GN_TM6 not in gmap:
        tag = "+fusion_rejected" if (GN_TM6 in rej or GN_TM3 in rej) else ""
        return None, f"missing_gn(tm3={GN_TM3 in gmap},tm6={GN_TM6 in gmap}){tag}"
    d = float(np.linalg.norm(gmap[GN_TM3] - gmap[GN_TM6]))
    return {"d": round(d,2), "omega": round(d-D0,2), "chain": used}, "ok"

def main():
    scan = json.loads((DATA/"g3_memorization_scan.json").read_text())
    allstructs = json.loads((DATA/"structures_all.json").read_text())
    from collections import defaultdict
    by_rec = defaultdict(list)
    for s in allstructs: by_rec[s["protein"]].append(s)

    # panel = all two-state receptors (both pre- and post-cutoff pairs)
    two_state = [e["receptor"] for e in scan["pre_cutoff_pairs"]] + \
                [e["receptor"] for e in scan["post_cutoff_pairs_candidates"]]
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else len(two_state)
    two_state = two_state[:limit]

    rows = []
    for i, rec in enumerate(sorted(set(two_state))):
        structs = by_rec[rec]; cls = structs[0]["class"]
        uni_seq, uni_gn = get_generic_map(rec)
        if uni_seq is None:
            rows.append({"receptor":rec,"class":cls,"status":"no_gpcrdb_residues"}); continue
        a = best_struct_per_state(structs, "Active")
        inact = best_struct_per_state(structs, "Inactive")
        if not a or not inact:
            rows.append({"receptor":rec,"class":cls,"status":"missing_state"}); continue
        ra, sa = omega_for(a["pdb_code"], a.get("preferred_chain","A"), uni_seq, uni_gn)
        ri, si = omega_for(inact["pdb_code"], inact.get("preferred_chain","A"), uni_seq, uni_gn)
        row = {"receptor":rec,"class":cls,
               "active_pdb":a["pdb_code"],"active_res":a["resolution"],
               "inactive_pdb":inact["pdb_code"],"inactive_res":inact["resolution"],
               "active":ra,"active_status":sa,"inactive":ri,"inactive_status":si}
        if ra and ri:
            da, di = ra["d"], ri["d"]
            row["delta_d"] = round(da-di,2)
            row["separates"] = bool(ra["omega"] > 0 > ri["omega"])  # strict opposite sign
            row["active_gt_inactive"] = bool(da > di)
            row["status"]="ok"
        else:
            row["status"]="geom_fail"
        rows.append(row)
        print(f"[{i+1}] {rec:14s} {cls[:12]:12s} "
              f"A({a['pdb_code']}):{ra['d'] if ra else sa}  "
              f"I({inact['pdb_code']}):{ri['d'] if ri else si}  "
              f"{'SEP' if row.get('separates') else ''}", flush=True)

    (OUT/"g1_results.json").write_text(json.dumps(rows, indent=2))
    # summary
    ok = [r for r in rows if r.get("status")=="ok"]
    sep = [r for r in ok if r["separates"]]
    agt = [r for r in ok if r["active_gt_inactive"]]
    by_class = defaultdict(lambda:[0,0])
    for r in ok:
        by_class[r["class"]][0]+=1
        if r["active_gt_inactive"]: by_class[r["class"]][1]+=1
    rep = ["# G1 order parameter — TM3(3.50x50)-TM6(6.30x30) cytoplasmic opening",
           f"Generated {time.strftime('%Y-%m-%d')}   D0(signed convention)={D0} A",
           f"- panel two-state receptors attempted: {len(rows)}",
           f"- geometry computed (both states): {len(ok)}",
           f"- active TM6-opening > inactive (correct direction): {len(agt)}/{len(ok)}",
           f"- strict opposite-sign separation (Omega): {len(sep)}/{len(ok)}",
           "", "## direction-correct fraction per class (correct/total)"]
    for c in sorted(by_class):
        t=by_class[c]; rep.append(f"- {c}: {t[1]}/{t[0]}")
    # honest failure listing
    inv = [r for r in ok if not r["active_gt_inactive"]]
    rep += ["", "## INVERSIONS (active NOT > inactive) — the fold-dependence to report honestly"]
    for r in inv:
        rep.append(f"- {r['receptor']} [{r['class']}] A({r['active_pdb']})={r['active']['d']} "
                   f"I({r['inactive_pdb']})={r['inactive']['d']} dd={r['delta_d']}")
    fails = [r for r in rows if r.get("status") not in ("ok",)]
    rep += ["", f"## geometry/data failures: {len(fails)}"]
    for r in fails[:40]:
        rep.append(f"- {r['receptor']}: {r.get('status')} a={r.get('active_status')} i={r.get('inactive_status')}")
    if ok:
        das=[r['active']['d'] for r in ok]; dis=[r['inactive']['d'] for r in ok]
        rep += ["", "## distance distributions (Angstrom)",
                f"- active  d: mean {np.mean(das):.1f}  sd {np.std(das):.1f}  range {min(das):.1f}-{max(das):.1f}",
                f"- inactive d: mean {np.mean(dis):.1f}  sd {np.std(dis):.1f}  range {min(dis):.1f}-{max(dis):.1f}"]
    (OUT/"g1_report.md").write_text("\n".join(rep))
    print("\n".join(rep))

if __name__ == "__main__":
    main()
