"""Bound on the optima stored with github.com/Danpc11/cost-convexity (v2.0.0).
    python3 src/run_pre_states.py ../cost-convexity results/bound/pre_states.json
Channels are active above a share of 1e-5, as in that article."""
import sys
import numpy as np,glob,os,json,collections
D=sys.argv[1]+'/results/'
rows=[];skip=0
for f in sorted(glob.glob(D+'E*/*_shares.npz')):
    fam=f.split('/')[-2]; z=np.load(f); e=z['edges']; n=e.max()+1
    name=os.path.basename(f)
    if 'rgg_len' in name: skip+=1; continue
    for k in z.files:
        if k=='edges': continue
        a=float(k)
        if a>=1: continue
        p=z[k]; o=p>1e-5
        if o.sum()<n-1: skip+=1; continue
        s=p[o]/p[o].sum(); w=s**(1/a); w=w/w.max()
        u,v=e[o].T
        L=np.zeros((n,n)); np.add.at(L,(u,v),-w); L=L+L.T; L[np.diag_indices(n)]=-L.sum(1)
        try: Z=np.zeros((n,n)); Z[1:,1:]=np.linalg.inv(L[1:,1:])
        except np.linalg.LinAlgError: skip+=1; continue
        T=w*(Z[u,u]+Z[v,v]-2*Z[u,v]); b=(1-a)/2+(1+a)/2*s
        be=int(o.sum())-n+1
        rows.append((fam,name[:-11],n,a,int(o.sum()),be,float((T-b).min()),float((T/b).min()),float(abs(T.sum()-n+1)),be/((1+a)/(1-a)*(n-2)),float(T.min())))
json.dump([[x.item() if hasattr(x,"item") else x for x in r] for r in rows],open(sys.argv[2],'w'))
print('skip',skip,'states',len(rows),'looped',sum(r[5]>0 for r in rows),'vessels in looped',sum(r[4] for r in rows if r[5]>0))
lp=[r for r in rows if r[5]>0]
print('foster max',max(r[8] for r in rows),'violations',sum(r[6]<0 for r in rows),'min margin',min(r[6] for r in lp),'min ratio',min(r[7] for r in lp),'max loop/cap',max(r[9] for r in lp))
for r in sorted(lp,key=lambda r:r[7])[:12]: print(r)
c=collections.defaultdict(list)
for r in lp: c[r[0]].append(r[7])
print({k:(len(v),round(min(v),3)) for k,v in c.items()}, sorted({r[3] for r in rows})[0], sorted({r[3] for r in rows})[-1], min(r[2] for r in rows),max(r[2] for r in rows))
