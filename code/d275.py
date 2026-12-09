import numpy as np, glob
A = np.vstack([np.load(f) for f in sorted(glob.glob('rc275_*.npy'))]); arm, eps, lad, kn, c, k, n, linked, ll, s6, cid, W = A.T
far = np.abs(n - W) > .5; sc = np.where(s6 < 6, 0, np.where(s6 < 12, 1, 2))
ids = np.unique(cid); ci = np.searchsorted(ids, cid); g = np.random.default_rng(11)
BW = [np.bincount(g.integers(0, len(ids), len(ids)), minlength=len(ids)).astype(float) for _ in range(1000)]
def ratio(num, base, w=None):
    w = np.ones(len(ids)) if w is None else w; W_ = w[ci]
    p = (W_ * (base & (arm == 0) & num)).sum() / max((W_ * (base & (arm == 0))).sum(), 1e-9); r = (W_ * (base & (arm == 1) & num)).sum() / max((W_ * (base & (arm == 1))).sum(), 1e-9)
    return p / max(r, 1e-9), p, r
def ci95(f): v = [f(w) for w in BW]; return np.percentile(v, [2.5, 97.5])
print('D table: far-threaded share, protein/R4')
for e in (.05, .1):
    for s in (0, 1, 2):
        out = 'eps %.2f s6class %d:' % (e, s)
        vals = {}
        for l, nm in ((1, 'par'), (2, 'anti')):
            b = (lad == l) & (eps == e) & (sc == s)
            if (b & (arm == 0)).sum() < 50 or (b & (arm == 1)).sum() < 100: out += ' %s thin;' % nm; continue
            v, p, r = ratio(far, b); lohi = ci95(lambda w: ratio(far, b, w)[0]); vals[l] = b
            out += ' %s %.3f vs %.3f = %.3f [%.3f,%.3f];' % (nm, p, r, v, *lohi)
        if len(vals) == 2:
            d = ci95(lambda w: ratio(far, vals[2], w)[0] - ratio(far, vals[1], w)[0]); out += ' anti-par %.3f [%.3f,%.3f]' % (ratio(far, vals[2])[0] - ratio(far, vals[1])[0], *d)
        print(out)
print('routes: knots per draw, protein/R4')
for e in (.05, .1):
    for l, nm in ((1, 'par'), (2, 'anti')):
        b = (lad == l) & (eps == e)
        for route, m in (('far', (kn == 1) & far), ('local', (kn == 1) & ~far), ('all', kn == 1)):
            v, p, r = ratio(m, b); lohi = ci95(lambda w: ratio(m, b, w)[0]); print('eps %.2f %-4s %-5s %.3f vs %.3f = %.3f [%.3f,%.3f]' % (e, nm, route, p, r, v, *lohi))
for l, nm in ((1, 'par'), (2, 'anti')):
    m = (lad == l) & (arm == 0) & (n != 0); print(nm, 'protein linked draws far-threaded', (m & far).sum(), 'of', m.sum())
    m = (lad == l) & (arm == 1) & (n != 0); print(nm, 'R4 linked far-threaded', (m & far).sum(), 'of', m.sum())
m = (lad == 2) & (arm == 0); print('D3 agreement', (far[m] == (n[m] != 0)).mean())
for e in (.05, .1):
    b = (lad == 1) & (eps == e); v, p, r = ratio(far, b); print('par far-threaded all s6, eps', e, round(v, 3), np.round(ci95(lambda w: ratio(far, b, w)[0]), 3))
