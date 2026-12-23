"""Build vy.py from wy.py.

Three additions, all aimed at the endpoint a screening campaign actually acts
on, the shortlist it carries forward to confirmatory assay.

  1. A shortlist-aware design, TOPK.  A screen with confirmatory capacity k
     carries forward the k best-looking pairs, so the boundary that decides the
     shortlist is not the score threshold tau but the k-th largest posterior
     mean, which moves as measurements arrive.  TOPK spends its second stage
     where a well is most likely to sit on the wrong side of that moving cut,
     scoring by the posterior probability Phi(-|m(e) - theta_k| / s(e)).  Three
     capacities are run: 100, 500, and the capacity implied by the threshold
     quantile, (1-q)N, which the experimenter knows without seeing any withheld
     value.
  2. Hit rates for every budgeted arm.  wy.py recorded them only for the arms
     that carried a fused score, which left the information-gain, upper
     confidence bound and straddle designs out of the comparison on the one
     metric the deployed screens report.  Every arm now records them.
  3. Hit rates under a posterior-probability ranking.  Ranking the shortlist by
     the posterior mean ignores how certain each well is; ranking by
     P(F_e >= tau) is the Bayes rule for the number of true positives in the
     list.  Both are recorded, as hit* and hitz*, so a change in the ranking
     rule can be told apart from a change in the allocation.

Everything else, the random stream of the existing arms included, is untouched,
so every design that wy.py already carried reproduces its numbers exactly.
"""
import re, sys, os

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wy.py')
DST = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'vy.py')
s = open(SRC).read()
fails = []


def sub(pat, rep, n=1, flags=0):
    global s
    s2, k = re.subn(pat, rep, s, count=n, flags=flags)
    if k != n:
        fails.append(pat[:70])
    s = s2


# ------------------------------------------------------- the shortlist cut --
sub(r"def greedy\(rs, tau, Lh, vh, T, c0, s0, rounds, kind\):",
    "def greedy(rs, tau, Lh, vh, T, c0, s0, rounds, kind, kcut=0):")

sub(r"    'straddle' scores by 1\.96 s\(e\) - \|m\(e\) - tau\|\.\"\"\"",
    "    'straddle' scores by 1.96 s(e) - |m(e) - tau|; kind 'topk' scores by the\n"
    "    posterior probability that the well lies on the wrong side of the cut\n"
    "    that a shortlist of kcut wells would draw, which is the kcut-th largest\n"
    "    posterior mean and moves as measurements arrive.\"\"\"")

sub(r"        sc = mpost \+ 2\.0 \* t if kind == 'ucb' else 1\.96 \* t - np\.abs\(mpost - tau\)\n",
    "        if kind == 'ucb':\n"
    "            sc = mpost + 2.0 * t\n"
    "        elif kind == 'topk':\n"
    "            kk = int(min(max(kcut, 1), N - 1))\n"
    "            th = float(np.partition(mpost, -kk)[-kk])\n"
    "            sc = _nrm.cdf(-np.abs(mpost - th) / t)\n"
    "        else:\n"
    "            sc = 1.96 * t - np.abs(mpost - tau)\n")

# ------------------------------------------- hit rates under both rankings --
sub(r"def met\(pred, Ht, bm, tm, bal, hm=None, sc=None\):",
    "def met(pred, Ht, bm, tm, bal, hm=None, sc=None, scz=None):")

sub(r"(\n)(    )ii = tm & bm\n",
    r"\1\2if scz is not None:\n"
    r"\2    npos = int(Ht.sum())\n"
    r"\2    order = np.argsort(-scz, kind='stable')\n"
    r"\2    for kk in (100, 500, npos):\n"
    r"\2        if kk <= 0 or kk > scz.size: continue\n"
    r"\2        nm = 'hitzpos' if kk == npos else 'hitz%d' % kk\n"
    r"\2        o[nm] = round(float(Ht[order[:kk]].mean()), 5)\n"
    r"\1\2ii = tm & bm\n")

sub(r"                def rec\(mt, pred, extra=None, sc=None\):",
    "                def rec(mt, pred, extra=None, sc=None, scz=None):")

sub(r"                    row\.update\(met\(pred, Ht, bm, tm, bal, hm, sc\)\)",
    "                    row.update(met(pred, Ht, bm, tm, bal, hm, sc, scz))")

# ---------------------------------------- one entry point for scored arms ---
sub(r"(\n                )rec\('null0', np\.zeros\(K, dtype=bool\)\)",
    r"\1# Record a budgeted arm under both rankings of the fused score."
    r"\1def arm(mt, prior, s_, c_, extra=None):"
    r"\1    if DESIGNS is not None and mt not in DESIGNS: return"
    r"\1    sc_ = post(prior, s_, c_, SIGSC, sd)"
    r"\1    zp_ = postp(prior, s_, c_, SIGSC, sd, tau)"
    r"\1    rec(mt, sc_ >= tau, extra, sc=sc_, scz=zp_)"
    r"\1rec('null0', np.zeros(K, dtype=bool))")

# ----------------------------------------------------- the existing arms ----
sub(r"                rec\('blind', vb, sc=svb, extra=\{'lam': round\(lamB, 4\), 'pred': round\(pred_err\(MEANP, cn, tau, tm, SIGSC, lamB\), 5\)\}\)",
    "                arm('blind', MEANP, sm_, cn,\n"
    "                    {'lam': round(lamB, 4),\n"
    "                     'pred': round(pred_err(MEANP, cn, tau, tm, SIGSC, lamB), 5)})")

sub(r"                rec\('passive', vp, sc=svp, extra=\{'lam': round\(lamP, 4\), 'pred': round\(pred_err\(Lp, cn, tau, tm, SIGSC, lamP\), 5\)\}\)",
    "                arm('passive', Lp, sm_, cn,\n"
    "                    {'lam': round(lamP, 4),\n"
    "                     'pred': round(pred_err(Lp, cn, tau, tm, SIGSC, lamP), 5)})")

sub(r"                sbi = post\(Lv, si, ci, SIGSC, sd\)\n                rec\('band_inf', sbi >= tau, sc=sbi\)",
    "                arm('band_inf', Lv, si, ci)")

sub(r"                sbh = post\(Lh, st, ct, SIGSC, sd\)\n                rec\('band_hat', sbh >= tau, \{'Mhat': int\(arh\.size\)\}, sc=sbh\)",
    "                arm('band_hat', Lh, st, ct, {'Mhat': int(arh.size)})")

sub(r"                sls = post\(Lh, st, ct, SIGSC, sd\)\n                rec\('lse', sls >= tau, \{'Mhat': int\(arh\.size\)\}, sc=sls\)",
    "                arm('lse', Lh, st, ct, {'Mhat': int(arh.size)})")

sub(r"                    rec\('ig', post\(Lh, sg, cg, SIGSC, sd\) >= tau\)",
    "                    arm('ig', Lh, sg, cg)")

sub(r"                    rec\('ucb', post\(Lh, su2, cu2, SIGSC, sd\) >= tau\)",
    "                    arm('ucb', Lh, su2, cu2)")

# ------------------------------------------------- the shortlist-aware arm --
sub(r"                    rec\('straddle', post\(Lh, ss2, cs2, SIGSC, sd\) >= tau\)",
    "                    arm('straddle', Lh, ss2, cs2)\n"
    "                for _nm, _kc in (('topk100', 100), ('topk500', 500),\n"
    "                                 ('topkq', int(round((1.0 - q) * N)))):\n"
    "                    if DESIGNS is not None and _nm not in DESIGNS: continue\n"
    "                    if _kc < 1 or _kc >= N: continue\n"
    "                    _st, _ct = greedy(rs2, tau, Lh, vhat, T, c1, s1,\n"
    "                                      A.igrounds, 'topk', _kc)\n"
    "                    arm(_nm, Lh, _st, _ct, {'kcut': int(_kc)})")

# ------------------------------------------------------------ bookkeeping ---
sub(r"PAIRM = \('blind', 'passive', 'band_hat', 'lse', 'ig', 'band_inf', 'ucb',\n         'straddle'\)",
    "PAIRM = ('blind', 'passive', 'band_hat', 'lse', 'ig', 'band_inf', 'ucb',\n"
    "         'straddle', 'topk100', 'topk500', 'topkq')")

sub(r"OUTF = 'ww_", "OUTF = 'vv_")

open(DST, 'w').write(s)
if fails:
    print('FAILED:', fails)
    sys.exit(1)
import ast
ast.parse(s)
print('wrote %s, %d lines, parses clean' % (DST, s.count('\n') + 1))
