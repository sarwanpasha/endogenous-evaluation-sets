"""Head-to-head on the endpoint a screening campaign acts on.

A screen's output is a shortlist: the k pairs it carries forward to
confirmatory assay.  The hit rate at k is the fraction of that list which is
genuinely above the threshold, and it is what the deployed adaptive screens
report.  This script reads the records written by vy.py and, at each budget,
compares every design against the non-targeting control on that endpoint.

Two rankings are reported for each design.  hit* ranks the shortlist by the
fused posterior mean, which is what the earlier runs used.  hitz* ranks it by
the posterior probability that the well is above the threshold, which is the
Bayes rule for the expected number of true positives in a list of fixed length
and costs nothing extra to compute.

Intervals are a paired bootstrap over seeds: the same resampled seeds are used
for the design and for the control, so the pairing that makes the comparison
meaningful is kept.

Usage:
    python3 topk_compare.py vv_oneil_Y_svd_homo_t1.json --q 0.90 --b 0.30
"""
import argparse, json
import numpy as np

A = argparse.ArgumentParser()
A.add_argument('files', nargs='+')
A.add_argument('--q', type=float, default=0.90)
A.add_argument('--b', type=float, default=0.30)
A.add_argument('--ctrl', default='blind')
A.add_argument('--boot', type=int, default=4000)
A.add_argument('--seed', type=int, default=20270101)
A.add_argument('--metrics', default='hit100,hit500,hitpos,hitz100,hitz500,hitzpos')
A.add_argument('--arms', default='meas,blind,passive,band_hat,lse,ig,ucb,straddle,'
                                 'topk100,topk500,topkq,band_inf')
A.add_argument('--out', default='')
A = A.parse_args()

MET = A.metrics.split(',')
ARMS = A.arms.split(',')


def close(x, y):
    return abs(float(x) - y) < 1e-9


out = []
for path in A.files:
    rows = [r for r in json.load(open(path))
            if r.get('meth') != 'pairdenom' and close(r['q'], A.q) and close(r['b'], A.b)]
    if not rows:
        raise SystemExit('%s: nothing at q=%g b=%g' % (path, A.q, A.b))
    ds = rows[0]['ds']
    fracs = sorted({float(r['frac']) for r in rows})
    print('== %s  (%s)' % (path, ds), flush=True)
    for frac in fracs:
        at = [r for r in rows if close(r['frac'], frac)]
        seeds = sorted({int(r['seed']) for r in at})
        table = {(r['meth'], int(r['seed'])): r for r in at}
        rng = np.random.default_rng(A.seed)
        draw = rng.integers(0, len(seeds), size=(A.boot, len(seeds)))
        print('   T = %.4f N   (%d seeds)' % (frac, len(seeds)), flush=True)
        for met in MET:
            ref = np.array([table[(A.ctrl, s)].get(met, np.nan) for s in seeds], float)
            if not np.isfinite(ref).all():
                continue
            best, line = None, []
            for mt in ARMS:
                vals = [table.get((mt, s), {}).get(met) for s in seeds]
                if any(v is None for v in vals):
                    continue
                v = np.array(vals, float)
                point = float(v.mean())
                d = v - ref
                db = d[draw].mean(axis=1)
                lo, hi = np.percentile(db, [2.5, 97.5])
                row = {'file': path, 'ds': ds, 'frac': frac, 'metric': met, 'meth': mt,
                       'value': round(point, 5), 'delta': round(float(d.mean()), 5),
                       'lo': round(float(lo), 5), 'hi': round(float(hi), 5),
                       'beats_ctrl': bool(lo > 0), 'seeds': len(seeds)}
                out.append(row)
                if mt != 'band_inf' and (best is None or point > best[1]):
                    best = (mt, point)
                mark = '*' if row['beats_ctrl'] else (' ' if mt != A.ctrl else '.')
                line.append('%s%s %.4f [%+.4f,%+.4f]' % (mark, mt, point, lo, hi))
            print('      %-8s %s' % (met, ' | '.join(line)), flush=True)
            if best:
                print('      %-8s best feasible: %s (%.4f)' % ('', best[0], best[1]), flush=True)

if A.out:
    json.dump(out, open(A.out, 'w'), indent=1)
    print(json.dumps({'k': 'done', 'rows': len(out), 'out': A.out}), flush=True)
