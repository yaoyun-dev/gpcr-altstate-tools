# GPCR alternate-state tools

Three standalone, public-data tools accompanying *"A sequence-anchored state discriminator
for G-protein-coupled receptors, and why no memorization-clean benchmark for alternate-state
prediction yet exists."* No model weights, no private data; everything runs from the GPCRdb
structure/residue services and RCSB.

## Tools

### 1. State discriminator — `g1_order_param/`
A training-free, superposition-free, sequence-anchored classifier of GPCR activation state.
- `g1_order_param.py` — the TM3(3.50x50)–TM6(6.30x30) opening with the fusion/renumbering guard.
- `g1_multivariate.py` — multivariate features (opening, NPxxY Y5.58–Y7.53, **TM6 swing angle
  at W6.48**, baseline-corrected opening) with AUC, global-threshold and leave-one-family-out.
  The **TM6 swing angle** is the recommended single-structure classifier
  (AUC 0.970; global threshold 24°; LOFO 0.959 over 58 families).

Generic (Ballesteros–Weinstein/GPCRdb) numbers are mapped to every structure by aligning the
modelled chain to the UniProt reference, with an identity + neighbour-consistency guard that
rejects T4L/BRIL fusion inserts. Fails closed: ambiguous mappings are dropped, not guessed.

### 2. Memorization scan — `g3_memorization/build_master_table.py`
Keys every GPCRdb structure to its RCSB release date and to generator training cutoffs
(AF2 2018-04-30, Boltz-2 2023-06-01). Emits, per receptor:
- pre-cutoff two-state pairs (memorizable → pipeline validation),
- post-cutoff candidate pairs (alternate state released after the strict cutoff),
- single-state receptors (prospective-prediction candidates).

### 3. Homolog screen — `g3_memorization/homolog_screen.py` (+ `tm_homolog_screen.py`)
For each post-cutoff candidate, the maximum sequence identity to the closest receptor solved
in the same alternate state *before* the cutoff — the test of whether a close relative's state
was already available to be memorized. Full-sequence and TM-core (shared 7TM generic-position)
variants; they agree. **Result: 0/46 survive below 25% identity, 6 below 30%, none a
mainstream human Class A drug target.**

## Reproduce
```
bash reproduce.sh      # regenerates everything under data/ and the g1 reports
```
Requires Python 3 with numpy, scipy, biopython, requests (no GPU). First run fetches ~2,600
GPCRdb records + RCSB dates (cached in data/); subsequent runs are fast.

## Outputs (data/)
- `receptor_state_table.tsv`, `g3_memorization_scan.json`, `g3_report.md`
- `g3_homolog_screen.json`, `g3_homolog_report.md`, `g3_tm_homolog_report.md`
- `g1_order_param/g1_results.json`, `g1_multivariate_report.md`

## Scope / honesty
These tools provide a validated state **discriminator** and a **leakage audit**. They do not
perform generation, do not emit a calibrated per-prediction reliability, and the discriminator
is construct-validated on experimental pairs (GPCRdb annotates state from the same motion).
The discriminator is defined for the canonical TM6 activation switch (Classes A, B1, F); Class C
is out of scope (6.30x30 undefined). See the manuscript for full limitations.
