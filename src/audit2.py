"""Audit 2: the MODELING decisions, not the code."""
import numpy as np
from noria import Net, NoriaModel

bk=0.4
def cell(nx,b,sd,D_O,D_m,kc=0.5,q=None,mult=2.0,ms=12000):
    g=b/2; net=Net(nx,nx,seed=sd); km=0.02*bk
    V0=float(np.sum(net.l*bk**g)); rng=np.random.default_rng(sd)
    kw=dict(gamma=g,kmin=km,D_O=D_O,D_m=D_m,kc=kc)
    m0=NoriaModel(net,V0,lam=0.0,**kw)
    k0=m0.solve_to_rest(bk*np.exp(0.05*rng.standard_normal(net.E)),max_steps=ms,prune_rel=0.0)['k']
    m0.Otarget=1e9; O=m0.state(k0,full=True)['O']
    Ot=float(O.max())*3 if q is None else float(np.quantile(O,q))
    mr=NoriaModel(net,V0,lam=0.0,Otarget=Ot,**kw); mr.dead=m0.dead.copy()
    s=mr.state(k0,full=True); lv=mr.live(k0); mm=np.median(np.abs(s['m'][lv]))
    if mm<1e-14: return None
    le=float(np.median(s['q2'][lv]/k0[lv]**2)/mm)
    M=NoriaModel(net,V0,lam=mult*le,Otarget=Ot,**kw); M.dead=m0.dead.copy()
    k=M.solve_to_rest(k0.copy(),max_steps=ms,prune_rel=0.0,
                      tols=(2e-2,5e-3,1e-3,2e-4,5e-5,1e-5))['k']
    th=M.theta(k); p=M.passivity(k); h=M.state(k,full=True)['h']
    hb=(h>0).astype(int)
    per=int(np.sum(hb[net.edges[:,0]]!=hb[net.edges[:,1]]))
    return dict(n=net.N,E=net.E,M=net.M,perim=per,kkt=th['kkt'],
                lam_star=p['lam_star'],nc=th['ncomplex'],theta=th['theta'],
                ld=np.sqrt(D_O/1.0))

print("== M1. the diffusion length is in NETWORK UNITS, not domain units ==")
print("   (k I + D_O L)^-1 with L the UNWEIGHTED Laplacian of the lattice:")
print("   l_dif = sqrt(D_O/kcons) in network steps, FIXED as the domain grows.\n")
print(f"   {'nx':>3} {'N':>4} {'E':>4} {'M':>4} {'D_O':>6} {'l_dif/L':>8} {'perim':>6} "
      f"{'kkt':>8} {'lam*':>9} {'cplx':>5} {'Theta':>9}")
# (a) D fixed: what I have done so far
for nx in (5,6,7):
    r=cell(nx,1.6,0,1.0,4.0)
    if r: print(f"   {nx:>3} {r['n']:>4} {r['E']:>4} {r['M']:>4} {1.0:>6.2f} "
                f"{1.0/nx:>8.3f} {r['perim']:>6d} {r['kkt']:>8.1e} {r['lam_star']:>9.3g} "
                f"{r['nc']:>5d} {r['theta']:>9.2e}  <- D fixed")
# (b) D scaled for a diffusion length fixed RELATIVE to the domain
for nx in (5,6,7):
    f=(nx/5.0)**2
    r=cell(nx,1.6,0,1.0*f,4.0*f)
    if r: print(f"   {nx:>3} {r['n']:>4} {r['E']:>4} {r['M']:>4} {1.0*f:>6.2f} "
                f"{np.sqrt(f)/nx*5/5:>8.3f} {r['perim']:>6d} {r['kkt']:>8.1e} "
                f"{r['lam_star']:>9.3g} {r['nc']:>5d} {r['theta']:>9.2e}  <- D ~ n^2")

print("\n== M2. what fraction of the 'tissue' is boundary? ==")
for nx in (5,6,7,12,16):
    net=Net(nx,nx)
    deg=np.bincount(net.edges.ravel(),minlength=net.N)
    nb=int(np.sum(deg<6))
    print(f"   nx={nx:>2} N={net.N:>4}  boundary nodes={nb:>4}  = {100*nb/net.N:>5.1f} %")

print("\n== M3. O* is set by a quantile of the field O itself ==")
print("   => the hypoxic FRACTION is an INPUT of the design, not a result.")
net=Net(6,6); g=0.8; V0=float(np.sum(net.l*bk**g)); km=0.02*bk
m0=NoriaModel(net,V0,gamma=g,lam=0.0,kmin=km)
k0=m0.solve_to_rest(bk*np.ones(net.E),max_steps=12000,prune_rel=0.0)['k']
m0.Otarget=1e9; O=m0.state(k0,full=True)['O']
for q in (0.2,0.5,0.8):
    Ot=float(np.quantile(O,q))
    mm=NoriaModel(net,V0,gamma=g,lam=0.0,Otarget=Ot,kmin=km); mm.dead=m0.dead.copy()
    h=mm.state(k0,full=True)['h']
    print(f"   q requested={q:.2f} -> hypoxic fraction obtained={float((h>0).mean()):.2f}")
