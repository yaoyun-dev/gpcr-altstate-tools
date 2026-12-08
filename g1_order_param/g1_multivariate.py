#!/usr/bin/env python3
"""
G1 v2 — multivariate, baseline-corrected state parameter (committee response).

Adds orthogonal microswitches and a receptor-baseline-free form so the parameter can
act as a STANDALONE single-structure classifier (the D0=10A single-distance form failed
globally on 48/61 because the raw TM3-TM6 distance carries a receptor-specific offset).

Features per structure (all Ca, all on conserved GPCRdb generic positions):
  f1 open   = d(3.50x50, 6.30x30)              TM3-TM6 cytoplasmic opening (UP on activation)
  f2 npxxy  = d(5.58x58, 7.53x53)              Y5.58-Y7.53 NPxxY contact (DOWN on activation)
  f3 tilt   = angle(6.30x30 - 6.48x48 - 3.50x50)  TM6 swing angle at the W6.48 pivot (UP)
  f4 openBC = d(3.50x50,6.30x30) - d(3.50x50,6.48x48)   baseline-corrected opening: subtract
              the near-invariant upper-TM6 reference to remove receptor-specific register.

Evaluation = CONSTRUCT validity on experimental pairs ONLY (honest framing per committee):
  - within-receptor paired Delta (robust signal, not a classifier claim)
  - cross-receptor AUC (active vs inactive) + best GLOBAL threshold accuracy per feature
  - leave-one-family-out accuracy for the best feature (does the global threshold generalise?)
This is NOT the reliability calibration and uses no generated models / no 2nd geometric label
of the same structure.
"""
import json, sys, time
from pathlib import Path
from collections import defaultdict
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from g1_order_param import (get_generic_map, fetch_cif, chain_residues,
                            map_generic_to_structure)
import warnings; warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]; DATA = ROOT/"data"; OUT = ROOT/"g1_order_param"
P = {"tm3":"3.50x50","tm6c":"6.30x30","y558":"5.58x58","y753":"7.53x53","w648":"6.48x48"}

def feats(pdb, chain, uni_seq, uni_gn):
    cif = fetch_cif(pdb)
    if cif is None: return None
    try: pdb_res,_ = chain_residues(cif, chain)
    except Exception: return None
    g = map_generic_to_structure(uni_seq, uni_gn, pdb_res)
    need = [P["tm3"],P["tm6c"],P["w648"]]
    if any(p not in g for p in need): return None
    A=g[P["tm3"]]; B=g[P["tm6c"]]; W=g[P["w648"]]
    f1=float(np.linalg.norm(A-B))
    f4=f1-float(np.linalg.norm(A-W))
    # angle at W (vertex) between ->tm6c and ->tm3
    u=B-W; v=A-W
    cos=float(np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)+1e-9))
    f3=float(np.degrees(np.arccos(max(-1,min(1,cos)))))
    f2=None
    if P["y558"] in g and P["y753"] in g:
        f2=float(np.linalg.norm(g[P["y558"]]-g[P["y753"]]))
    return {"open":round(f1,2),"npxxy":None if f2 is None else round(f2,2),
            "tilt":round(f3,1),"openBC":round(f4,2)}

def best_struct(structs, state):
    ss=[x for x in structs if x["state"]==state and x.get("resolution")]
    return min(ss,key=lambda x:x["resolution"]) if ss else None

def auc(pos, neg):   # P(pos>neg); pos should be higher if feature up-on-activation
    if not pos or not neg: return None
    c=sum((p>n)+0.5*(p==n) for p in pos for n in neg)
    return c/(len(pos)*len(neg))

def best_threshold(pos, neg):
    """global threshold maximising balanced accuracy; returns (thr, acc)."""
    vals=sorted(set(pos+neg)); best=(None,0)
    for t in vals:
        tp=sum(p>=t for p in pos); tn=sum(n<t for n in neg)
        acc=0.5*(tp/len(pos)+tn/len(neg))
        if acc>best[1]: best=(t,acc)
    return best

def main():
    scan=json.loads((DATA/"g3_memorization_scan.json").read_text())
    allstructs=json.loads((DATA/"structures_all.json").read_text())
    by_rec=defaultdict(list)
    for s in allstructs: by_rec[s["protein"]].append(s)
    recs=sorted({e["receptor"] for e in scan["pre_cutoff_pairs"]}|
                {e["receptor"] for e in scan["post_cutoff_pairs_candidates"]})
    rows=[]
    for rec in recs:
        structs=by_rec[rec]; cls=structs[0]["class"]; fam=structs[0]["family"]
        us,ug=get_generic_map(rec)
        if us is None: continue
        a=best_struct(structs,"Active"); i=best_struct(structs,"Inactive")
        if not a or not i: continue
        fa=feats(a["pdb_code"], a.get("preferred_chain","A"), us, ug)
        fi=feats(i["pdb_code"], i.get("preferred_chain","A"), us, ug)
        if not fa or not fi: continue
        rows.append({"receptor":rec,"class":cls,"family":fam,
                     "active_pdb":a["pdb_code"],"inactive_pdb":i["pdb_code"],
                     "A":fa,"I":fi})
        print(f"{rec:13s} {cls[:11]:11s} open A{fa['open']}/I{fi['open']} "
              f"npxxy A{fa['npxxy']}/I{fi['npxxy']} tilt A{fa['tilt']}/I{fi['tilt']} "
              f"openBC A{fa['openBC']}/I{fi['openBC']}", flush=True)
    (OUT/"g1_multivariate.json").write_text(json.dumps(rows,indent=2))

    # per-feature analysis. direction: open/tilt/openBC UP on activation; npxxy DOWN.
    feat_dir={"open":+1,"tilt":+1,"openBC":+1,"npxxy":-1}
    rep=["# G1 v2 — multivariate / baseline-corrected (construct validity on experimental pairs)",
         f"Generated {time.strftime('%Y-%m-%d')}  n_receptors(both states, positions resolved)={len(rows)}",
         "", "feature | within-rcpt correct | AUC | best-global-thr | global-thr acc",
         "---|---|---|---|---"]
    classifiers={}
    for f in ("open","npxxy","tilt","openBC"):
        pairs=[(r["A"][f],r["I"][f]) for r in rows if r["A"][f] is not None and r["I"][f] is not None]
        d=feat_dir[f]
        wc=sum(1 for a,i in pairs if d*(a-i)>0)   # within-receptor correct direction
        act=[a for a,i in pairs]; ina=[i for a,i in pairs]
        # orient so "higher score" = active
        act_o=[d*x for x in act]; ina_o=[d*x for x in ina]
        A=auc(act_o,ina_o); thr,acc=best_threshold(act_o,ina_o)
        classifiers[f]=(d,thr,acc,A)
        rep.append(f"{f} | {wc}/{len(pairs)} | {A:.3f} | {d}*x>={thr:.2f} | {acc:.3f}")
    # leave-one-family-out for the best global-threshold feature
    bestf=max(classifiers,key=lambda k:classifiers[k][2])
    d,_,_,_=classifiers[bestf]
    byfam=defaultdict(list)
    for r in rows:
        if r["A"][bestf] is not None and r["I"][bestf] is not None:
            byfam[r["family"]].append((d*r["A"][bestf], d*r["I"][bestf]))
    fams=list(byfam)
    lofo_correct=lofo_total=0
    for held in fams:
        train=[p for fm in fams if fm!=held for p in byfam[fm]]
        thr,_=best_threshold([a for a,i in train],[i for a,i in train])
        for a,i in byfam[held]:
            lofo_correct += (a>=thr)+(i<thr); lofo_total+=2
    rep+=["", f"## best global-threshold feature = **{bestf}**",
          f"leave-one-family-out accuracy (global threshold generalisation): "
          f"**{lofo_correct}/{lofo_total} = {lofo_correct/lofo_total:.3f}** over {len(fams)} families",
          "", "## honest reading",
          "- within-receptor Delta is the robust signal; a global single-structure classifier",
          "  is only as good as the baseline-corrected/angle features' AUC + LOFO above.",
          "- this is CONSTRUCT validity on experimental pairs (GPCRdb annotates state from the",
          "  same motion); it does NOT validate scoring of generated models or reliability."]
    (OUT/"g1_multivariate_report.md").write_text("\n".join(rep))
    print("\n"+"\n".join(rep))

if __name__=="__main__":
    main()
