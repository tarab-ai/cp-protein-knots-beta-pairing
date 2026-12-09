import numpy as np, glob
A = np.vstack([np.load(f) for f in sorted(glob.glob('rc275_*.npy'))]); arm, eps, lad, kn, c, k, n, linked, ll, s6, cid = A.T
T = 2*n - k; g = np.random.default_rng(5); ids = np.unique(cid); idx = {v: q for q, v in enumerate(ids)}; ci = np.array([idx[v] for v in cid])
def boot(f, m):
    v = f(np.ones(len(ids))); B = []
    for _ in range(1000):
        w = np.bincount(g.integers(0, len(ids), len(ids)), minlength=len(ids)).astype(float); B.append(f(w))
    return v, np.percentile(B, [2.5, 97.5])
for e in (.05, .1):
  for lo, hi, nm in ((0, 6, '<6'), (6, 12, '6-12')):
    st = (lad == 1) & (eps == e) & (s6 >= lo) & (s6 < hi)
    def sh(w, cond, base, a): W = w[ci]; mb = st & base & (arm == a); return (W * (mb & cond)).sum() / max((W * mb).sum(), 1e-9)
    thr = np.abs(T) >= 3; un = np.abs(T) == 1; ks = T == k; allm = np.ones(len(A), bool)
    r1 = boot(lambda w: sh(w, thr, allm, 0) / sh(w, thr, allm, 1), None); r2 = boot(lambda w: sh(w, ks, un, 0) / sh(w, ks, un, 1), None); r3 = boot(lambda w: sh(w, kn == 1, allm, 0) / sh(w, kn == 1, allm, 1), None)
    pk = st & (arm == 0) & (kn == 1)
    print('eps %.2f s6 %-5s draws %d;%d thr %.3f vs %.3f ratio %.3f %s | knotting side ratio %.3f %s | yield ratio %.3f %s | prot knots |T|=1 %d of %d' % (e, nm, (st & (arm == 0)).sum(), (st & (arm == 1)).sum(), thr[st & (arm == 0)].mean(), thr[st & (arm == 1)].mean(), r1[0], np.round(r1[1], 3), r2[0], np.round(r2[1], 3), r3[0], np.round(r3[1], 3), (pk & un).sum(), pk.sum()))
