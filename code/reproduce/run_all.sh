#!/bin/bash
# Reproduces the numbers, tables and figures of the paper from the files in ../data (a few hours on 4 cores).
set -e
cd "$(dirname "$0")"
python3 01_search.py primary
python3 02_excess_noise_orbit.py
for m in orb fixed none; do python3 01_search.py $m; done
python3 03_select.py
python3 06_heldout.py
python3 07_table1.py
python3 07b_table1b.py
python3 05_inject.py && python3 05b_inject_summary.py
for s in $(seq 1 20); do python3 04_null.py $s; done
python3 04b_null_summary.py
python3 08_posteriors.py base 24000
LONG=3946438125929224320,256898937624567680,6616413852680821248,3129978174541780992,513697884112730752,4476675856094634752,6584132367384597632
python3 08_posteriors.py base 96000 $LONG
python3 -c "import pickle; B=pickle.load(open('../results/posterior_base.pkl','rb')); L={r['sid']:r for r in pickle.load(open('../results/posterior_base_long.pkl','rb'))}; pickle.dump([L.get(r['sid'],r) for r in B],open('../results/posterior_base.pkl','wb'))"
IDS=$(python3 -c "import pandas as pd; print(','.join(str(s) for s in pd.read_csv('../data/prior_test_ids.csv').source_id))")
python3 08_posteriors.py pmax10k 16000 $IDS
python3 08_posteriors.py ekipping 16000 $IDS
python3 09_candidate_table.py
python3 11_figure1.py && python3 10_figure2.py && python3 12_figure3.py
