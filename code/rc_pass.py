# Independent recompute of the R4 passage run from its rows (not using score.py).
import csv, json, sys, numpy as np, collections
D='/'.join(sys.argv[1].split('/')) ; lab=json.load(open(sys.argv[2]))
rows=[]
for f in ('rows_b0_4.csv','rows_b4_4.csv','rows_b8_4.csv'):
    for r in csv.DictReader(open(D+'/'+f)):
        if r['votes']=='': continue
        rows.append((r['name'],r['arm'],r['eps'],int(r['lad']),int(r['promotif']),float(r['s6']),int(int(r['votes'])>=8)))
names=sorted({r[0] for r in rows}); ix={n:i for i,n in enumerate(names)}; nn=len(names)
print('rows',len(rows),'chains',nn)
def cls_s6(s): return 0 if s<6 else (1 if s<12 else 2)
# arrays: key -> (nn,2) draws,knots
A=collections.defaultdict(lambda: np.zeros((nn,2)))
for n,arm,e,lad,pro,s6,k in rows:
    q=ix[n]
    A[(e,arm,'lad',lad)][q]+=(1,k)
    A[(e,arm,'lad_s6',lad,cls_s6(s6))][q]+=(1,k)
    if arm=='protein': A[(e,arm,'pro',pro)][q]+=(1,k)
def rate(M,idx): s=M[idx].sum(0); return s[1]/s[0]
g=np.random.default_rng(7)
groups=collections.defaultdict(list)
for n in names: groups[lab.get(n,{}).get('ecodX') or 'none:'+n].append(ix[n])
G=list(groups.values())
BS={'chain':[g.integers(0,nn,nn) for _ in range(2000)],'ecodX':[np.concatenate([G[k] for k in g.integers(0,len(G),len(G))]) for _ in range(2000)]}
al=np.arange(nn)
def ratios(e,idx,pk='lad'):
    ra=rate(A[(e,'protein',pk,2)],idx)/rate(A[(e,'R4','lad',2)],idx)
    rp=rate(A[(e,'protein',pk,1)],idx)/rate(A[(e,'R4','lad',1)],idx)
    return np.array([ra,rp,rp-ra])
for pk in ('lad','pro'):
  for e in ('0.05','0.1'):
    v=ratios(e,al,pk); out=f'{pk} eps {e}: anti {v[0]:.3f} par {v[1]:.3f} delta {v[2]:.3f}'
    for u in BS:
        B=np.array([ratios(e,q,pk) for q in BS[u]]); lo,hi=np.percentile(B,[2.5,97.5],0)
        out+=f' | {u}: anti[{lo[0]:.3f},{hi[0]:.3f}] par[{lo[1]:.3f},{hi[1]:.3f}] d[{lo[2]:.3f},{hi[2]:.3f}]'
    print(out)
for e in ('0.05','0.1'):
  for lad,nm in ((2,'anti'),(1,'par')):
    for c,cn in enumerate(('<6','6-12','>=12')):
        P=A[(e,'protein','lad_s6',lad,c)].sum(0); R=A[(e,'R4','lad_s6',lad,c)].sum(0)
        if P[0]<50 or R[0]<100: print(e,nm,cn,'thin',P,R); continue
        r=lambda q: rate(A[(e,'protein','lad_s6',lad,c)],q)/rate(A[(e,'R4','lad_s6',lad,c)],q)
        B=[r(q) for q in BS['chain']]; lo,hi=np.percentile(B,[2.5,97.5])
        print(f'{e} {nm} s6{cn}: prot {int(P[1])}/{int(P[0])} R4 {int(R[1])}/{int(R[0])} ratio {r(al):.3f} [{lo:.3f},{hi:.3f}]')
  d=lambda q: rate(A[(e,'protein','lad_s6',1,1)],q)/rate(A[(e,'R4','lad_s6',1,1)],q)-rate(A[(e,'protein','lad_s6',2,1)],q)/rate(A[(e,'R4','lad_s6',2,1)],q)
  B=[d(q) for q in BS['chain']]; print(e,'6-12 par-anti',round(d(al),3),np.round(np.percentile(B,[2.5,97.5]),3))
