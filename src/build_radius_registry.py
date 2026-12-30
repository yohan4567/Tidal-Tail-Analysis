"""Reproduce the radius fits for the pinned escape MF donors from CMC histories."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from cmc_calibration import radius_fit
from cmc_snapshot_cache import parser_matches
from cmc_transfer import WINDOW
from project_paths import ROOT
from provenance import sha256_file


def fit(cache, candidate):
    model = int(candidate['model'])
    with np.load(cache / f'model_{model}.npz', allow_pickle=False) as f:
        if (int(f['model']) != model or str(f['sha']) != candidate['sha']
                or not parser_matches(str(f['parser']))):
            raise ValueError(f'Incorrect CMC archive or parser for {model}')
        epoch = float(candidate['age'])
        i = list(f['names']).index(candidate['snapshot'])
        if f['times'][i] != epoch:
            raise ValueError('Snapshot time changed')
        history = f['history']
    restarts = np.flatnonzero(np.diff(history[:, 0]) < 0)
    if len(restarts):
        history = history[restarts[-1]+1:]
    t, mass, radius = history[:, [0, 2, 3]].T
    record = radius_fit(t, mass, radius, epoch, WINDOW)
    for key, field in [('radius_eta','eta'), ('log_radius_rms','log_radius_rms'),
                       ('log_mass_span','log_mass_span')]:
        if not math.isclose(record[key], float(candidate[field]), abs_tol=1e-12):
            raise ValueError(f'Radius fit mismatch for {model}: {key}')
    x = np.log(np.interp(np.linspace(epoch-WINDOW, epoch, 101), t, mass) / record['mass_msun'])
    record.update(model=model, age_myr=epoch, snapshot=candidate['snapshot'],
                  source_sha256=candidate['sha'], window_myr=WINDOW,
                  max_log_mass_ratio=float(x.max()), min_log_mass_ratio=float(x.min()),
                  history_samples=int(((t >= epoch-WINDOW) & (t <= epoch)).sum()))
    return record


def build(registry, candidates, cache):
    data = json.loads(registry.read_text(encoding='utf-8'))
    with candidates.open(encoding='utf-8-sig') as f:
        samples = [r for r in csv.DictReader(f) if r['version']=='registry']
    records = {}
    for cluster,row in data['clusters'].items():
        donors = [row['diagnostic']] if 'diagnostic' in row else row.get('cmc', [])
        for model, age, gc, esc, delta in donors:
            match, = [r for r in samples if r['cluster']==cluster and int(r['model'])==model
                      and float(r['age'])==age]
            if (match['structure_ok']!='True' or (match['age_ok']=='True') != ('diagnostic' not in row)
                    or not np.allclose([gc,esc,delta], [float(match[k]) for k in ('alpha_gc','alpha_esc','delta')],
                                       rtol=0, atol=1e-12)):
                raise ValueError(f'Donor mismatch: {cluster} / {model}')
            record = fit(cache, match)
            key = f"{model}/{match['snapshot']}"
            if records.setdefault(key, record) != record:
                raise ValueError('Conflicting radius histories')
    return dict(version='paired_radius_v1', delta_registry_sha256=sha256_file(registry),
                candidates_sha256=sha256_file(candidates), fits=list(records.values()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,default=ROOT/'outputs/cmc16_v1/cache')
    parser.add_argument('--candidates',type=Path,default=ROOT/'outputs/cmc_mf_v2/study/candidates.csv')
    parser.add_argument('--out',type=Path,default=ROOT/'configs/mlr_radius_v1.json')
    args = parser.parse_args()
    result = build(ROOT/'configs/mlr_delta_v1.json', args.candidates, args.cache)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    print(len(result['fits']), 'verified model epochs')
