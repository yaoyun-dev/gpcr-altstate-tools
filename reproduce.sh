#!/bin/bash
# Regenerate all GPCR alternate-state artifacts from public data (no GPU).
set -e
cd "$(dirname "$0")"
echo "[1/5] memorization scan (GPCRdb + RCSB dates)";  python3 g3_memorization/build_master_table.py
echo "[2/5] homolog screen (full-sequence)";           python3 g3_memorization/homolog_screen.py
echo "[3/5] homolog screen (TM-core)";                 python3 g3_memorization/tm_homolog_screen.py
echo "[4/5] state discriminator (TM3-TM6 + guard)";    python3 g1_order_param/g1_order_param.py
echo "[5/5] multivariate discriminator (tilt, NPxxY)"; python3 g1_order_param/g1_multivariate.py
echo "DONE — see data/ and g1_order_param/*.md"
