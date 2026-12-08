#!/usr/bin/env python3
"""
GPCR CryoDynamics — foundational structure table + G3 memorization scan (first pass).

Pulls the full GPCRdb structure service, groups by receptor, determines per-receptor
state coverage, enriches the earliest structure of each (receptor,state) with RCSB
deposition + initial-release dates, and keys everything to generator training cutoffs.

Outputs (data/):
  structures_all.json        raw GPCRdb records (cache)
  receptor_state_table.tsv   one row per (receptor) with state coverage + earliest dates
  g3_memorization_scan.json  the three lists the plan asks for
  g3_report.md               human-readable summary

Design notes / honesty:
  * "state" field from GPCRdb: Active / Inactive / Intermediate / Other.
  * Memorization-safe requires release AFTER every generator's training cutoff.
    - AF2 (AFsample2, del-Alamo depth, sequence-prompting are all AF2-based): 2018-04-30
    - Boltz-2 diffusion:                                                        2021-09-30
    The STRICT post-cutoff threshold is the LATEST (Boltz-2, 2021-09-30); we also
    report against AF2's 2018 cutoff so the scan is interpretable per generator.
  * Deposition vs release: we fetch both from RCSB. Training sees RELEASED coords,
    so initial_release_date is the binding one; deposit_date reported alongside.
  * Homolog-clean is a FIRST-PASS proxy here (same GPCRdb family code sharing a state
    pre-cutoff = flagged confound). Rigorous sequence-identity screen is the follow-up.
"""
import requests, json, sys, time
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"
DATA.mkdir(exist_ok=True)

AF2_CUTOFF   = "2018-04-30"   # AlphaFold2 PDB training cutoff (also AFsample2, del Alamo, seq-prompt)
BOLTZ2_CUTOFF= "2023-06-01"   # Boltz-2 PDB training cutoff (approx; the permissive bound of the scatter)
STRICT_CUTOFF= BOLTZ2_CUTOFF  # post-cutoff for ALL generators => must beat the latest

def fetch_structures():
    cache = DATA / "structures_all.json"
    if cache.exists():
        return json.loads(cache.read_text())
    print("fetching GPCRdb structure service ...", file=sys.stderr)
    r = requests.get("https://gpcrdb.org/services/structure/", timeout=120)
    r.raise_for_status()
    d = r.json()
    cache.write_text(json.dumps(d))
    print(f"  cached {len(d)} structures", file=sys.stderr)
    return d

def rcsb_dates(pdb_ids):
    """Return {pdb: {deposit, release}} via RCSB data API (batched one-by-one, cached)."""
    cache = DATA / "rcsb_dates.json"
    out = json.loads(cache.read_text()) if cache.exists() else {}
    todo = [p for p in pdb_ids if p not in out]
    print(f"RCSB dates: {len(out)} cached, {len(todo)} to fetch", file=sys.stderr)
    for i, pdb in enumerate(todo):
        try:
            rr = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", timeout=30)
            if rr.status_code == 200:
                j = rr.json()
                ai = j.get("rcsb_accession_info", {})
                out[pdb] = {
                    "deposit": ai.get("deposit_date", "")[:10],
                    "release": ai.get("initial_release_date", "")[:10],
                }
            else:
                out[pdb] = {"deposit": "", "release": "", "err": rr.status_code}
        except Exception as e:
            out[pdb] = {"deposit": "", "release": "", "err": str(e)[:40]}
        if (i+1) % 50 == 0:
            cache.write_text(json.dumps(out)); print(f"  {i+1}/{len(todo)}", file=sys.stderr)
    cache.write_text(json.dumps(out))
    return out

def main():
    d = fetch_structures()
    # group by receptor protein (human only for the core scan; note others)
    by_rec = defaultdict(list)
    for s in d:
        by_rec[s["protein"]].append(s)

    # For each receptor: earliest structure per state (by publication_date as a first key;
    # RCSB release date refines the memorization call).
    recs = {}
    need_pdbs = set()
    for rec, structs in by_rec.items():
        cls = structs[0]["class"]; fam = structs[0]["family"]
        species = structs[0]["species"]
        per_state = {}
        for st in ("Active", "Inactive", "Intermediate"):
            ss = [x for x in structs if x["state"] == st]
            if not ss:
                continue
            # earliest by GPCRdb publication_date
            earliest = min(ss, key=lambda x: x.get("publication_date") or "9999")
            per_state[st] = {
                "pdb": earliest["pdb_code"], "gpcrdb_date": earliest.get("publication_date"),
                "resolution": earliest.get("resolution"), "type": earliest.get("type"),
                "n": len(ss),
            }
            need_pdbs.add(earliest["pdb_code"])
        recs[rec] = {"class": cls, "family": fam, "species": species,
                     "n_struct": len(structs), "states": per_state}

    dates = rcsb_dates(sorted(need_pdbs))
    # attach release dates
    for rec, info in recs.items():
        for st, meta in info["states"].items():
            dd = dates.get(meta["pdb"], {})
            meta["release"] = dd.get("release", "")
            meta["deposit"] = dd.get("deposit", "")

    # ---- classify receptors ----
    two_state, single_state = [], []
    for rec, info in recs.items():
        has_a = "Active" in info["states"]; has_i = "Inactive" in info["states"]
        if has_a and has_i:
            two_state.append(rec)
        elif has_a ^ has_i:
            single_state.append(rec)
    # family -> set of states seen pre-cutoff (for homolog-clean proxy)
    fam_prestate = defaultdict(set)
    for rec, info in recs.items():
        for st, meta in info["states"].items():
            rel = meta.get("release") or ""
            if rel and rel <= STRICT_CUTOFF:
                fam_prestate[info["family"]].add(st)

    # ---- G3 three lists ----
    pre_cutoff_pairs = []     # both states released <= strict cutoff -> clean pipeline validation (memorizable)
    post_cutoff_pairs = []    # the SECOND state released > strict cutoff -> candidate reasoning test
    for rec in two_state:
        info = recs[rec]
        a, i = info["states"]["Active"], info["states"]["Inactive"]
        ra, ri = a.get("release") or "", i.get("release") or ""
        if not (ra and ri):
            continue
        both_pre = ra <= STRICT_CUTOFF and ri <= STRICT_CUTOFF
        # which state is the "second" (later) one, and is it post-cutoff?
        later_state, later_rel = ("Active", ra) if ra > ri else ("Inactive", ri)
        earlier_rel = min(ra, ri)
        entry = {"receptor": rec, "class": info["class"], "family": info["family"],
                 "active_pdb": a["pdb"], "active_release": ra,
                 "inactive_pdb": i["pdb"], "inactive_release": ri,
                 "later_state": later_state, "later_release": later_rel,
                 "earlier_release": earlier_rel}
        if both_pre:
            pre_cutoff_pairs.append(entry)
        elif later_rel > STRICT_CUTOFF:
            # homolog-clean proxy: does any SAME-FAMILY receptor have `later_state` pre-cutoff?
            fam_has = later_state in fam_prestate.get(info["family"], set())
            entry["homolog_confound_same_family_prestate"] = fam_has
            entry["af2_post"] = later_rel > AF2_CUTOFF
            post_cutoff_pairs.append(entry)

    single_list = []
    for rec in single_state:
        info = recs[rec]
        st = "Active" if "Active" in info["states"] else "Inactive"
        m = info["states"][st]
        single_list.append({"receptor": rec, "class": info["class"], "family": info["family"],
                            "solved_state": st, "pdb": m["pdb"], "release": m.get("release"),
                            "resolution": m.get("resolution"), "n_struct": info["n_struct"]})

    out = {
        "cutoffs": {"AF2": AF2_CUTOFF, "Boltz2": BOLTZ2_CUTOFF, "strict": STRICT_CUTOFF},
        "n_receptors": len(recs),
        "n_two_state": len(two_state),
        "n_single_state": len(single_state),
        "pre_cutoff_pairs": sorted(pre_cutoff_pairs, key=lambda x: x["receptor"]),
        "post_cutoff_pairs_candidates": sorted(post_cutoff_pairs, key=lambda x: x["later_release"], reverse=True),
        "single_state_candidates": sorted(single_list, key=lambda x: x["receptor"]),
    }
    (DATA / "g3_memorization_scan.json").write_text(json.dumps(out, indent=2))

    # receptor_state_table.tsv
    lines = ["receptor\tclass\tfamily\tn_struct\tactive_pdb\tactive_release\tinactive_pdb\tinactive_release\tintermediate_pdb"]
    for rec in sorted(recs):
        info = recs[rec]; s = info["states"]
        def g(st, k): return str(s.get(st, {}).get(k, "")) if st in s else ""
        lines.append("\t".join([rec, info["class"], info["family"], str(info["n_struct"]),
                                 g("Active","pdb"), g("Active","release"),
                                 g("Inactive","pdb"), g("Inactive","release"),
                                 g("Intermediate","pdb")]))
    (DATA / "receptor_state_table.tsv").write_text("\n".join(lines))

    # report
    by_class = defaultdict(lambda: [0,0,0])
    for rec in recs:
        c = recs[rec]["class"]
        has_a = "Active" in recs[rec]["states"]; has_i = "Inactive" in recs[rec]["states"]
        if has_a and has_i: by_class[c][0]+=1
        elif has_a ^ has_i: by_class[c][1]+=1
        by_class[c][2]+=1
    rep = ["# G3 memorization scan — first pass",
           f"Generated {time.strftime('%Y-%m-%d')}",
           f"Cutoffs: AF2={AF2_CUTOFF}  Boltz-2={BOLTZ2_CUTOFF}  strict(post-cutoff for all)={STRICT_CUTOFF}",
           "",
           f"- Receptors with structures: **{len(recs)}**",
           f"- Two-state (Active+Inactive): **{len(two_state)}**",
           f"- Single-state: **{len(single_state)}**",
           f"- Pre-cutoff two-state pairs (memorizable, pipeline-validation): **{len(pre_cutoff_pairs)}**",
           f"- Post-cutoff pair CANDIDATES (second state > {STRICT_CUTOFF}): **{len(post_cutoff_pairs)}**",
           "", "## Per-class (two_state / single_state / total)"]
    for c in sorted(by_class):
        t = by_class[c]; rep.append(f"- {c}: {t[0]} / {t[1]} / {t[2]}")
    rep += ["", "## Post-cutoff pair candidates (the reasoning-test shortlist)"]
    if post_cutoff_pairs:
        for e in out["post_cutoff_pairs_candidates"]:
            flag = "CONFOUND(same-family pre-cutoff)" if e.get("homolog_confound_same_family_prestate") else "clean(first-pass)"
            rep.append(f"- {e['receptor']} [{e['class']}] later={e['later_state']} {e['later_release']} "
                       f"(A:{e['active_pdb']}/{e['active_release']} I:{e['inactive_pdb']}/{e['inactive_release']}) -> {flag}")
    else:
        rep.append("- none")
    (DATA / "g3_report.md").write_text("\n".join(rep))
    print("\n".join(rep))

if __name__ == "__main__":
    main()
