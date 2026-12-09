# Independent check of note 275 (twist count T, linking decides passage outcome).
# Linking numbers by signed crossings in a random projection (not the Gauss solid-angle sum the note uses).
import sys, csv, glob, zlib, numpy as np
from collections import defaultdict, Counter
ROOT = sys.argv[1]; part, nparts = int(sys.argv[2]), int(sys.argv[3]); ND = 15
def gauss_num(P, Q, n=20):            # crude numerical Gauss integral, only for calibrating the crossing sign
    def pts(C):
        C2 = np.vstack([C, C[:1]]); t = []
        for a, b in zip(C2[:-1], C2[1:]):
            s = (np.arange(n) + .5) / n; t.append(a + s[:, None] * (b - a))
        return np.vstack(t)
    p = pts(P); q = pts(Q); dp = np.roll(p, -1, 0) - p; dq = np.roll(q, -1, 0) - q
    r = p[:, None] - q[None]; return (np.einsum('ijk,ijk->ij', r, np.cross(dp[:, None], dq[None])) / np.linalg.norm(r, axis=2) ** 3).sum() / (4 * np.pi)
def crossings_lk(A, B, w):
    """lk of closed polygons A, B: sum of signs of crossings where A is over B, viewed along w."""
    w = w / np.linalg.norm(w); p = np.cross(w, [1, 0, 0] if abs(w[0]) < .9 else [0, 1, 0]); p /= np.linalg.norm(p); q = np.cross(w, p)
    a1, a2 = A, np.roll(A, -1, 0); b1, b2 = B, np.roll(B, -1, 0)
    P = lambda X: np.stack([X @ p, X @ q], -1)
    A1, A2, B1, B2 = P(a1)[:, None], P(a2)[:, None], P(b1)[None], P(b2)[None]
    da = A2 - A1; db = B2 - B1; den = da[..., 0] * db[..., 1] - da[..., 1] * db[..., 0]; d = B1 - A1
    with np.errstate(divide='ignore', invalid='ignore'):
        t = (d[..., 0] * db[..., 1] - d[..., 1] * db[..., 0]) / den; v = (d[..., 0] * da[..., 1] - d[..., 1] * da[..., 0]) / den
    m = (t >= 0) & (t < 1) & (v >= 0) & (v < 1) & (den != 0)
    I, J = np.nonzero(m); t = t[I, J]; v = v[I, J]
    ha = (a1[I] + t[:, None] * (a2[I] - a1[I])) @ w; hb = (b1[J] + v[:, None] * (b2[J] - b1[J])) @ w
    sgn = np.sign(np.cross(a2[I] - a1[I], b2[J] - b1[J]) @ w)
    return int(np.round((sgn * (ha > hb)).sum()))
# calibrate sign on a Hopf link
th = np.linspace(0, 2 * np.pi, 60, endpoint=False); H1 = np.stack([np.cos(th), np.sin(th), 0 * th], 1); H2 = np.stack([1 + np.cos(th), 0 * th, np.sin(th)], 1)
SG = 1 if crossings_lk(H1, H2, np.array([.3, .5, .81])) == round(gauss_num(H1, H2)) else -1
assert SG * crossings_lk(H1, H2, np.array([.3, .5, .81])) == round(gauss_num(H1, H2)) != 0
def seg_gauss(P1, P2, Q1, Q2):
    """Exact Gauss linking integral /4pi summed over all segment pairs (P1->P2) x (Q1->Q2), via the spherical-quadrilateral area."""
    a, b = P1[:, None], P2[:, None]; c, d = Q1[None], Q2[None]
    r13, r14, r23, r24 = c - a, d - a, c - b, d - b
    def nrm(x, y):
        z = np.cross(x, y); return z / np.maximum(np.linalg.norm(z, axis=-1, keepdims=True), 1e-300)
    n1, n2, n3, n4 = nrm(r13, r14), nrm(r14, r24), nrm(r24, r23), nrm(r23, r13)
    asn = lambda x, y: np.arcsin(np.clip((x * y).sum(-1), -1, 1))
    om = asn(n1, n2) + asn(n2, n3) + asn(n3, n4) + asn(n4, n1)
    sg = np.sign((np.cross(d - c, b - a) * r13).sum(-1))
    return (om * sg).sum() / (4 * np.pi)
def closest(p1, a, q1, e, lo=.1, hi=.9):
    S = np.linspace(lo, hi, 81); P = p1 + S[:, None] * a; Q = q1 + S[:, None] * e
    dd = ((P[:, None] - Q[None]) ** 2).sum(-1); k = np.unravel_index(np.argmin(dd), dd.shape); return S[k[0]], S[k[1]]
Z = np.load(ROOT + '/data/pdb/chains.npz'); R = defaultdict(lambda: defaultdict(list))
for fn in sorted(glob.glob(ROOT + '/reports/review-beta/passage2/rows_b*_4.csv')):
    for r in csv.DictReader(open(fn)):
        if r['votes'] == '': continue
        a, b = sorted((int(r['a']), int(r['b']))); R[(r['name'], r['arm'])][(a, b)].append((float(r['eps']), int(r['lad']), int(int(r['votes']) >= 8), float(r['s6'])))
keys = sorted(R)[part::nparts]; out = []; g = np.random.default_rng(99)
for name, arm in keys:
    X = Z[name].astype(float) if arm == 'protein' else np.load(ROOT + '/data/pdb/rmc/R4/%s.npy' % name).astype(float)
    r0 = np.random.default_rng(zlib.crc32(name.encode()) + 17); D = r0.normal(size=(ND, 3)); D /= np.linalg.norm(D, axis=1)[:, None]
    L = 100 * np.max(np.linalg.norm(X - X.mean(0), axis=1))
    for (i, j), draws in R[(name, arm)].items():
        a = X[i + 1] - X[i]; e = X[j + 1] - X[j]; s, u = closest(X[i], a, X[j], e); r = X[j] + u * e - X[i] - s * a
        k = int(np.sign(np.cross(a, e) @ r)); c = a @ e / np.linalg.norm(a) / np.linalg.norm(e)
        ds, du = min(.5 / np.linalg.norm(a), .5 * s, .5 * (1 - s)), min(.5 / np.linalg.norm(e), .5 * u, .5 * (1 - u))
        loop = np.vstack([X[i] + (s + ds) * a, X[i + 1:j + 1], X[j] + (u - du) * e])
        body = np.vstack([X[:i + 1], X[i] + (s - ds) * a, X[j] + (u + du) * e, X[j + 1:]])
        lks = []
        for dvec in D:
            rest = np.vstack([body, body[-1] + L * dvec, body[0] + L * dvec])
            w = g.normal(size=3); lks.append(SG * crossings_lk(loop, rest, w))
        lks = np.array(lks); s0 = max(0, i + 1 - 8); s1 = min(len(body) - 2, i + 1 + 8); W8 = seg_gauss(loop, np.roll(loop, -1, 0), body[s0:s1 + 1], body[s0 + 1:s1 + 2]); nmode = Counter(lks.tolist()).most_common(1)[0][0]; linked = int((lks != 0).sum() >= 8)
        for eps, lad, kn, s6 in draws: out.append((0 if arm == 'protein' else 1, eps, lad, kn, c, k, nmode, linked, j - i, s6, zlib.crc32(name.encode()), W8))
np.save('rc275_%d.npy' % part, np.array(out, float)); print('part', part, 'rows', len(out))
