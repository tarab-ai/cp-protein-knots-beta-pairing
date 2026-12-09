import numpy as np, glob
A = np.vstack([np.load(f) for f in sorted(glob.glob('rc275_*.npy'))]); arm, eps, lad, kn, c, k, n, linked, ll = A.T
print('draws', len(A))
print('all draws: knotted | native cut linked %.4f (%d) ; | not linked %.4f (%d)' % (kn[linked == 1].mean(), (linked == 1).sum(), kn[linked == 0].mean(), (linked == 0).sum()))
T = 2 * n - k
for ar, an in ((0, 'protein'), (1, 'R4')):
    m = (arm == ar) & (lad == 1)
    # distinct pairs approximated by draws here; report draw-level
    u = m & (np.abs(T) == 1)
    print(an, 'parallel-ladder draws', m.sum(), '; T dist', {v: round(((T == v) & m).sum() / m.sum(), 3) for v in (-3, -1, 1, 3)})
    print('   |T|=1: T=+1 %.3f ; skew neg %.3f ; safe(n=0) %.3f' % ((T[u] == 1).mean(), (k[u] < 0).mean(), (n[u] == 0).mean()))
    print('   knotted: T=k %d/%d ; T=-k %d/%d ; |T|>=3 %d/%d' % (kn[u & (T == k)].sum(), (u & (T == k)).sum(), kn[u & (T == -k)].sum(), (u & (T == -k)).sum(), kn[m & (np.abs(T) >= 3)].sum(), (m & (np.abs(T) >= 3)).sum()))
    for e in (.05, .1):
        me = m & (eps == e); print('   eps %.2f threaded share %.3f ; own-sense (T=k,|T|=1) %.3f ; knotted %.3f' % (e, (np.abs(T[me]) >= 3).mean(), ((np.abs(T[me]) == 1) & (T[me] == k[me])).mean(), kn[me].mean()))
for e in (.05, .1):
    th = [ (np.abs(T[(arm == a) & (lad == 1) & (eps == e)]) >= 3).mean() for a in (0, 1)]
    an_ = [ linked[(arm == a) & (lad == 2) & (eps == e)].mean() for a in (0, 1)]
    print('eps', e, 'parallel threaded ratio %.3f ; antiparallel linked %.3f vs %.3f ratio %.3f' % (th[0] / th[1], an_[0], an_[1], an_[0] / an_[1]))
# knots at parallel ladders by T class, protein
m = (arm == 0) & (lad == 1) & (kn == 1); print('protein parallel knotted draws', m.sum(), ': T=-1 %.3f, T=+1 %.3f, |T|>=3 %.3f' % ((T[m] == -1).mean(), (T[m] == 1).mean(), (np.abs(T[m]) >= 3).mean()))
m = (arm == 1) & (lad == 1) & (kn == 1); print('R4 parallel knotted draws', m.sum(), ': T=-1 %.3f, T=+1 %.3f, |T|>=3 %.3f' % ((T[m] == -1).mean(), (T[m] == 1).mean(), (np.abs(T[m]) >= 3).mean()))
print('even T values (should be none at parallel):', ((T % 2 == 0) & (lad == 1)).sum())
