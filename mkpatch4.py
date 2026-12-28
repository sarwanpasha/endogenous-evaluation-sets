"""Build uy.py from vy.py.

One addition: a prior fitted for the head of the list.

Across both screens the only design that beats non-targeting uniform
measurement on hit discovery is STRUCT, which spends its budget uniformly and
carries a completion fitted to the wells it bought.  Four designs that instead
move the budget around -- information gain, upper confidence bound, straddle
and the shortlist-aware cut-straddle -- all lose to uniform measurement at
every budget on both screens.  The lever is therefore the prior, not the
allocation, and the obvious thing wrong with the prior is its objective: the
completion minimises squared error over every well, while a shortlist is
decided by the ranking of the few wells at the top.

HEAD keeps STRUCT's allocation exactly and changes only that objective.  The
hard-impute completion pulls each observed cell toward its data with weight
equal to its replicate count and toward the low-rank model with weight lambda,
so multiplying the count of a well by

    w(e) = 1 + gamma * Phi( (ybar_e - tau) / (kappa sigma_F) )

makes the fit follow the data more closely where the well looks like a hit and
leaves the bulk to the low-rank structure.  gamma = 0 recovers STRUCT exactly,
which is run as HEAD0 so that the claim can be checked rather than asserted.
"""
import re, sys, os

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'vy.py')
DST = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'uy.py')
s = open(SRC).read()
fails = []


def sub(pat, rep, n=1, flags=0):
    global s
    s2, k = re.subn(pat, rep, s, count=n, flags=flags)
    if k != n:
        fails.append(pat[:70])
    s = s2


# ------------------------------------------------------------------ options --
sub(r"ap\.add_argument\('--pairfrac', type=float, default=0\.32\)",
    "ap.add_argument('--pairfrac', type=float, default=0.32)\n"
    "ap.add_argument('--hgamma', default='0,3,9')   # head weights to run\n"
    "ap.add_argument('--hkappa', type=float, default=0.5)  # width of the head, x sigma_F")

sub(r"(DESIGNS = None if A\.designs == 'all' else set\(A\.designs\.split\(','\)\)\n)",
    r"\1HGAMMA = [float(x) for x in A.hgamma.split(',') if x != '']\n")

# ------------------------------------------------- the head-weighted prior --
sub(r"(\ndef prior_reg\(cn, sm_, seed\):)",
    "\n\ndef prior_head(cn, sm_, tau, gamma):\n"
    "    \"\"\"The completion of prior_spine, with each purchased well's weight\n"
    "    multiplied by 1 + gamma * Phi((ybar - tau) / (kappa sigma_F)), so the fit\n"
    "    follows the data where the well looks like a hit and leaves the bulk to\n"
    "    the low-rank structure.  gamma = 0 is prior_spine exactly.\"\"\"\n"
    "    ok = cn > 0\n"
    "    yb = np.where(ok, sm_ / np.maximum(cn, 1), 0.0)\n"
    "    w = np.ones(cn.size)\n"
    "    if gamma > 0:\n"
    "        w[ok] = 1.0 + gamma * _nrm.cdf((yb[ok] - tau) / (A.hkappa * sd))\n"
    "    Ym = np.zeros((P, m)); Cc = np.zeros((P, m))\n"
    "    Ym[vm] = yb; Cc[vm] = cn * w\n"
    "    return fit(Ym, Cc, r)[vm]\n"
    r"\1")

# --------------------------------------------------- fit one prior per head --
sub(r"(\n            )Lh = prior_fit\(c1, s1, 1000 \+ sdd, tau\)\n",
    r"\1Lh = prior_fit(c1, s1, 1000 + sdd, tau)"
    r"\1HEADP = {g: prior_head(cn, sm_, tau, g) for g in HGAMMA}\n")

# ------------------------------------------------------------- the new arms --
sub(r"                    arm\(_nm, Lh, _st, _ct, \{'kcut': int\(_kc\)\}\)",
    "                    arm(_nm, Lh, _st, _ct, {'kcut': int(_kc)})\n"
    "                for _g in HGAMMA:\n"
    "                    arm('head%g' % _g, HEADP[_g], sm_, cn, {'hgamma': _g})")

# ------------------------------------------------------------- output name ---
sub(r"OUTF = 'vv_", "OUTF = 'uu_")

open(DST, 'w').write(s)
if fails:
    print('FAILED:', fails)
    sys.exit(1)
import ast
ast.parse(s)
print('wrote %s, %d lines, parses clean' % (DST, s.count('\n') + 1))
