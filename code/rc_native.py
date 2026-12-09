import numpy as np, sys
z=np.load(sys.argv[1]); arm=z['arm']; L=z['L']; name=z['name']; pair=z['pair']; lad=z['lad56']; LW=z['LW']; W=z['W']
ok=None
for a in (0,1,2):
    s=set(np.unique(name[(arm==a)&(L>=30)])); ok=s if ok is None else ok&s
okm=np.isin(name,list(ok)); print('chains',len(ok))
def r(m,carm=2):
    p=m&okm&(arm==0); c=m&okm&(arm==carm)
    sp=LW[p].sum()/W[p].sum(); sc=LW[c].sum()/W[c].sum(); return round(sp/sc,3),round(sp,3),round(sc,3)
print('ss L>=20', r((pair==0)&(L>=20)), 'vs R2', r((pair==0)&(L>=20),1))
print('anti L>=30', r((lad==1)&(L>=30)), 'vs R2', r((lad==1)&(L>=30),1))
print('par L>=30', r((lad==2)&(L>=30)), 'vs R2', r((lad==2)&(L>=30),1))
for lo,hi in ((12,20),(20,30),(30,50),(50,80),(80,120),(120,10**6)):
    m=(L>=lo)&(L<hi); print(lo,hi,'ss',r((pair==0)&m)[0],'anti',r((lad==1)&m)[0],'par',r((lad==2)&m)[0])
