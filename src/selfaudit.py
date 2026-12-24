"""Auditoria de mi propio codigo y metodologia."""
import numpy as np
from noria import Net, NoriaModel

net=Net(5,5,seed=0); g=0.8; bk=0.4; kmin=0.02*bk
V0=float(np.sum(net.l*bk**g)); rng=np.random.default_rng(0)
m0=NoriaModel(net,V0,gamma=g,lam=0.0,kmin=kmin)
k=m0.solve_to_rest(bk*np.exp(0.05*rng.standard_normal(net.E)),max_steps=20000,prune_rel=0.0)['k']
m0.Otarget=1e9; Ot=float(np.quantile(m0.state(k,full=True)['O'],0.5))

print("== S1. es J afin en lambda? (passivity lo SUPONE) ==")
Js=[]
for lam in (0.0,1.0,2.0,3.0):
    M=NoriaModel(net,V0,gamma=g,lam=lam,Otarget=Ot,kmin=kmin); M.dead=m0.dead.copy()
    J,_=M.jacobian(k,mask_frozen=False); Js.append(J)
lin=Js[0]+2*(Js[1]-Js[0])          # prediccion afin para lam=2
err2=np.max(np.abs(Js[2]-lin))/np.max(np.abs(Js[2]))
lin3=Js[0]+3*(Js[1]-Js[0])
err3=np.max(np.abs(Js[3]-lin3))/np.max(np.abs(Js[3]))
print(f"   error de afinidad en lam=2: {err2:.2e}   en lam=3: {err3:.2e}")

print("\n== S2. passivity: copia superficial del modelo ==")
M=NoriaModel(net,V0,gamma=g,lam=2.0,Otarget=Ot,kmin=kmin); M.dead=m0.dead.copy()
p=M.passivity(k)
print(f"   lam*={p['lam_star']:.4g}  lmin_Q={p['lmin_Q']:.2e}  pasivo={p['passive']}")
M2=NoriaModel(net,V0,gamma=g,lam=2.0,Otarget=Ot,kmin=kmin); M2.dead=m0.dead.copy()
_=M2.state(k,full=True)            # ensucia cache
p2=M2.passivity(k)
print(f"   tras tocar el cache: lam*={p2['lam_star']:.4g} (debe ser identico)")

print("\n== S3. convergencia real de las celdas del barrido de interfaz ==")
for q in (0.15,0.5,0.85):
    Otq=float(np.quantile(m0.state(k,full=True)['O'],q)) if q else Ot
    mr=NoriaModel(net,V0,gamma=g,lam=0.0,Otarget=Otq,kmin=kmin); mr.dead=m0.dead.copy()
    s=mr.state(k,full=True); liv=mr.live(k)
    leq=float(np.median(s['q2'][liv]/k[liv]**2)/max(np.median(np.abs(s['m'][liv])),1e-12))
    for ms in (20000,80000):
        MM=NoriaModel(net,V0,gamma=g,lam=2*leq,Otarget=Otq,kmin=kmin); MM.dead=m0.dead.copy()
        kk=MM.solve_to_rest(k.copy(),max_steps=ms,prune_rel=0.0,
                            tols=(2e-2,5e-3,1e-3,2e-4,5e-5,1e-5))['k']
        th=MM.theta(kk)
        print(f"   q={q} pasos={ms:6d} kkt={th['kkt']:.1e} fiable={th['trustworthy']} "
              f"ncplx={th['ncomplex']:2d} Theta={th['theta']:.2e}")

print("\n== S4. el resultado central, a varios tamanos y semillas ==")
print(f"   {'n':>3} {'sd':>3} {'b':>4} {'caso':>7} {'perim':>6} {'kkt':>8} {'lam*':>9} {'cplx':>5} {'Theta':>9}")
def perim(net,h):
    hb=(h>0).astype(int); return int(np.sum(hb[net.edges[:,0]]!=hb[net.edges[:,1]]))
for (nx,ny,b,sd) in [(5,5,1.6,0),(5,5,1.6,1),(6,6,1.6,0),(6,6,2.4,0),(7,7,1.6,0)]:
    gg=b/2; nn=Net(nx,ny,seed=sd); km=0.02*bk
    VV=float(np.sum(nn.l*bk**gg)); rr=np.random.default_rng(sd)
    mA=NoriaModel(nn,VV,gamma=gg,lam=0.0,kmin=km)
    kA=mA.solve_to_rest(bk*np.exp(0.05*rr.standard_normal(nn.E)),max_steps=20000,prune_rel=0.0)['k']
    mA.Otarget=1e9; OO=mA.state(kA,full=True)['O']
    for lbl,Otx in (('Lam=I',float(OO.max())*3),('propio',float(np.quantile(OO,0.5)))):
        mr=NoriaModel(nn,VV,gamma=gg,lam=0.0,Otarget=Otx,kmin=km); mr.dead=mA.dead.copy()
        ss=mr.state(kA,full=True); lv=mr.live(kA)
        mm=np.median(np.abs(ss['m'][lv]))
        if mm<1e-14: continue
        le=float(np.median(ss['q2'][lv]/kA[lv]**2)/mm)
        MM=NoriaModel(nn,VV,gamma=gg,lam=2*le,Otarget=Otx,kmin=km); MM.dead=mA.dead.copy()
        kk=MM.solve_to_rest(kA.copy(),max_steps=20000,prune_rel=0.0,
                            tols=(2e-2,5e-3,1e-3,2e-4,5e-5,1e-5))['k']
        th=MM.theta(kk); pp=MM.passivity(kk); hh=MM.state(kk,full=True)['h']
        print(f"   {nx:>3} {sd:>3} {b:>4g} {lbl:>7} {perim(nn,hh):>6d} {th['kkt']:>8.1e} "
              f"{pp['lam_star']:>9.3g} {th['ncomplex']:>5d} {th['theta']:>9.2e}")
import numpy as np
from noria import Net, NoriaModel
bk=0.4
print("\n== S4. el resultado central, a varios tamanos y semillas ==")
print(f"   {'n':>3} {'sd':>3} {'b':>4} {'caso':>7} {'perim':>6} {'kkt':>8} {'lam*':>9} {'cplx':>5} {'Theta':>9}")
def perim(net,h):
    hb=(h>0).astype(int); return int(np.sum(hb[net.edges[:,0]]!=hb[net.edges[:,1]]))
for (nx,ny,b,sd) in [(5,5,1.6,0),(5,5,1.6,1),(6,6,1.6,0),(5,5,2.4,0)]:
    gg=b/2; nn=Net(nx,ny,seed=sd); km=0.02*bk
    VV=float(np.sum(nn.l*bk**gg)); rr=np.random.default_rng(sd)
    mA=NoriaModel(nn,VV,gamma=gg,lam=0.0,kmin=km)
    kA=mA.solve_to_rest(bk*np.exp(0.05*rr.standard_normal(nn.E)),max_steps=12000,prune_rel=0.0)['k']
    mA.Otarget=1e9; OO=mA.state(kA,full=True)['O']
    for lbl,Otx in (('Lam=I',float(OO.max())*3),('propio',float(np.quantile(OO,0.5)))):
        mr=NoriaModel(nn,VV,gamma=gg,lam=0.0,Otarget=Otx,kmin=km); mr.dead=mA.dead.copy()
        ss=mr.state(kA,full=True); lv=mr.live(kA)
        mm=np.median(np.abs(ss['m'][lv]))
        if mm<1e-14: continue
        le=float(np.median(ss['q2'][lv]/kA[lv]**2)/mm)
        MM=NoriaModel(nn,VV,gamma=gg,lam=2*le,Otarget=Otx,kmin=km); MM.dead=mA.dead.copy()
        kk=MM.solve_to_rest(kA.copy(),max_steps=12000,prune_rel=0.0,
                            tols=(2e-2,5e-3,1e-3,2e-4,5e-5,1e-5))['k']
        th=MM.theta(kk); pp=MM.passivity(kk); hh=MM.state(kk,full=True)['h']
        print(f"   {nx:>3} {sd:>3} {b:>4g} {lbl:>7} {perim(nn,hh):>6d} {th['kkt']:>8.1e} "
              f"{pp['lam_star']:>9.3g} {th['ncomplex']:>5d} {th['theta']:>9.2e}")
