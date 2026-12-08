#!/usr/bin/env python3
"""
TM-core homolog screen (committee refinement of the full-sequence screen).

Identity is measured over the 7TM core only, using GPCRdb generic numbering as the
common coordinate: for receptors R and D, identity_TM = (# generic positions in TM1-TM7
where BOTH resolve a residue AND the residues are identical) / (# shared TM generic
positions). This removes divergent N/C termini and ICL3 (incl. fusion scars) and is the
principled GPCR-native identity. Expectation: TM-core identity >= full-sequence identity,
so borderline sub-30% survivors should move ABOVE threshold, strengthening "no clean pair".
"""
import json, time
from pathlib import Path
from collections import defaultdict
import requests

DATA = Path(__file__).resolve().parents[1] / "data"
STRICT = "2023-06-01"
TM_SEGS = {"TM1","TM2","TM3","TM4","TM5","TM6","TM7"}

def residues(prot):
    """return {generic_number: amino_acid} over TM1-7 only."""
    gcache = DATA / f"gn_{prot}.json"
    try:
        if gcache.exists():
            d = json.loads(gcache.read_text())
        else:
            d = requests.get(f"https://gpcrdb.org/services/residues/extended/{prot}/", timeout=60).json()
            gcache.write_text(json.dumps(d))
    except Exception:
        return {}
    out = {}
    for r in d:
        g = r.get("display_generic_number"); seg = r.get("protein_segment")
        if g and seg in TM_SEGS and r.get("amino_acid"):
            out[g] = r["amino_acid"]
    return out

_cache = {}
def tm_of(prot):
    if prot not in _cache: _cache[prot] = residues(prot)
    return _cache[prot]

def tm_identity(a, b):
    ta, tb = tm_of(a), tm_of(b)
    shared = set(ta) & set(tb)
    if len(shared) < 50: return None, len(shared)
    m = sum(1 for g in shared if ta[g] == tb[g])
    return 100.0 * m / len(shared), len(shared)

def main():
    allstructs = json.loads((DATA/"structures_all.json").read_text())
    dates = json.loads((DATA/"rcsb_dates.json").read_text())
    by_rec = defaultdict(list)
    for s in allstructs: by_rec[s["protein"]].append(s)
    def rel(pdb): return (dates.get(pdb, {}) or {}).get("release","") or ""

    earliest = {}
    for rec, structs in by_rec.items():
        for st in ("Active","Inactive"):
            rs = [rel(x["pdb_code"]) for x in structs if x["state"]==st and rel(x["pdb_code"])]
            if rs: earliest[(rec,st)] = min(rs)
    donors = {"Active":[], "Inactive":[]}
    for (rec,st),r in earliest.items():
        if r <= STRICT: donors[st].append(rec)

    cands = []
    for rec, structs in by_rec.items():
        if (rec,"Active") in earliest and (rec,"Inactive") in earliest:
            ra, ri = earliest[(rec,"Active")], earliest[(rec,"Inactive")]
            later = ("Active",ra) if ra>ri else ("Inactive",ri)
            if later[1] > STRICT:
                cands.append((rec, structs[0]["class"], later[0], later[1]))

    # also pull the full-seq screen for comparison
    full = {r["receptor"]: r for r in json.loads((DATA/"g3_homolog_screen.json").read_text())["all"]}
    rows = []
    for rec, cls, S, later_rel in cands:
        best = (0.0, None, 0)
        for d in donors[S]:
            if d == rec: continue
            idt, nsh = tm_identity(rec, d)
            if idt is not None and idt > best[0]: best = (idt, d, nsh)
        fullid = full.get(rec, {}).get("max_identity_pct")
        rows.append({"receptor":rec,"class":cls,"alt_state":S,
                     "tm_identity_pct":round(best[0],1),"closest":best[1],"n_shared":best[2],
                     "full_identity_pct":fullid})
        print(f"{rec:13s} {cls[:12]:12s} TMid={best[0]:5.1f}% (full {fullid})  <- {best[1]} (n={best[2]})", flush=True)

    rows.sort(key=lambda r:r["tm_identity_pct"])
    out = {"metric":"TM-core generic-position identity","strict_cutoff":STRICT,"n":len(rows)}
    for t in (25,30,40,50):
        out[f"survive_below_{t}"] = [r for r in rows if r["tm_identity_pct"]<t]
    out["all"]=rows
    (DATA/"g3_tm_homolog_screen.json").write_text(json.dumps(out,indent=2))
    rep=["# TM-core homolog screen",
         f"Generated {time.strftime('%Y-%m-%d')}  strict={STRICT}  metric=shared-TM-generic-position identity",
         f"- candidates: {len(rows)}",
         f"- survive <25%: {len(out['survive_below_25'])}   <30%: {len(out['survive_below_30'])}   "
         f"<40%: {len(out['survive_below_40'])}   <50%: {len(out['survive_below_50'])}","",
         "## survivors <30% (TM-core)"]
    for r in out["survive_below_30"]:
        rep.append(f"- {r['receptor']} [{r['class']}] TMid={r['tm_identity_pct']}% "
                   f"(full {r['full_identity_pct']}%) <- {r['closest']}")
    if not out["survive_below_30"]:
        rep.append("- NONE")
    rep += ["","## full vs TM-core for the 6 full-seq survivors"]
    fs = json.loads((DATA/"g3_homolog_screen.json").read_text())["clean_below_30pct"]
    for s in fs:
        rr = next((x for x in rows if x["receptor"]==s["receptor"]), None)
        rep.append(f"- {s['receptor']}: full {s['max_identity_pct']}% -> TM-core "
                   f"{rr['tm_identity_pct'] if rr else '?'}%")
    (DATA/"g3_tm_homolog_report.md").write_text("\n".join(rep))
    print("\n"+"\n".join(rep))

if __name__=="__main__":
    main()
