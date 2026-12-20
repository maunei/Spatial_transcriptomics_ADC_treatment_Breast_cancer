# Codex | 2026-12-20 18:46 Montréal | Check which columns are needed, after step 03.
"""Repeat the pathway fit with no effect sizes or gene p-values in its input."""
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / 'scripts'))
import study
from inputs import data

def restricted_rows():
    # The workbook reader parses the whole sheet. Only these fields leave this loader.
    return pd.DataFrame([dict(s3_row=i, group=r['H'], gene=study.symbol(r), t=float(r['D']))
                         for i, r in study.sheet(4)])

def main():
    results = Path(os.environ.get('RESULTS_DIR', root / 'results')) / '03_pathways'
    for path in (data/'mmc4.xlsx', data/'progeny.csv', results/'pathways.csv'):
        if not path.is_file():
            raise SystemExit(f'Run steps 00–03 first. Missing {path.name}')
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with patch.object(study, 'out', work), patch.object(study, 'expression', restricted_rows):
            study.pathways()
        # The reference values enter only after all fits finish.
        for name, keys in [('pathways.csv', ['group','pathway']),
                           ('egfr_coordinates.csv', ['group','gene'])]:
            def table(folder):
                return pd.read_csv(folder/name).set_index(keys,verify_integrity=True).sort_index()
            check = table(work)
            original = table(results)
            pd.testing.assert_frame_equal(check, original, rtol=1e-10, atol=1e-12)
            print(name, len(check), 'rows agree. Maximum absolute difference',
                  np.abs(check.values-original.values).max())
    print('PASS restricted S3 inputs')

if __name__ == '__main__':
    main()
