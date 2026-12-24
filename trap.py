"""A tube of lithium 6 with the parameters of Senaratne et al., Science 376 (2022), 1305: 30 atoms, 1.34 kHz along the tube, 227.5 kHz across.
Zero temperature, local density approximation. Lengths in micrometers, hbar=2m=1, then speeds in mm/s."""
from gas import *
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
hm=1.054572e-34/(6.015123*1.660539e-27)*1e12     # hbar/m in micrometers^2/s
az2=hm/(2*np.pi*1340); ar2=hm/(2*np.pi*227.5e3); a0=5.291772e-5; mms=hm/2*1e-3
q=np.geomspace(2e-4,120,700); T=[solve(t) for t in q]; tab={k:np.array([m[k] for m in T]) for k in ('n','vF','vc','vs','P','E')}
mu=(tab['E']+tab['P'])/tab['n']; big=1.46035/2**.5
def coupling(a):
    a=a*a0; return 2*a/ar2/(1-big*a/ar2**.5)
class Cloud:
    def __init__(s,c,N=30):
        n=np.append(0,c*tab['n']); s.y=CubicSpline(np.append(0,c*mu**.5),n,bc_type=((1,1/np.pi),'not-a-knot')); nm=lambda M:s.y(M**.5); s.c=c
        def atoms(m0):
            t,w=np.polynomial.legendre.leggauss(400); t=(t+1)*np.pi/4; return 2*(w*np.pi/4*nm(m0*np.cos(t)**2)*np.cos(t)).sum()*az2*m0**.5
        s.mu0=brentq(lambda m0:atoms(m0)-N,1e-3,1e4); s.R=az2*s.mu0**.5; s.nm=nm
        s.vc=CubicSpline(n,np.append(0,c*tab['vc'])); s.vs=CubicSpline(n,np.append(0,c*tab['vs']))
    def n(s,x): return s.nm(np.maximum(s.mu0-(x/az2)**2,0))
if __name__=="__main__":
    print('a/a0  c(1/um)  factor  R(um)  n0(1/um) gamma   vF    vc    vs  (mm/s) mean/vF  bounds for g/(pi hbar), exact   spin energy (nK)  T_half density (ms)  edge rate/omega')
    for a in (0,100,200,300,400,500):
        if a==0:
            n0=2/np.pi*30**.5/az2**.5; v=np.pi*n0*mms; print('%4d %8.3f %7.3f %6.2f %8.3f %6.3f %6.1f %6.1f %6.1f'%(0,0,1,(30*az2)**.5,n0,0,v,v,v),'spin energy %.0f'%(v*1e3/hm*np.pi*n0/2*hm*1.054572e-34/1.380649e-23*1e9)); continue
        c=coupling(a); C=Cloud(c); n0=C.n(0.); vF,vc,vs=np.pi*n0*mms,C.vc(n0)*mms,C.vs(n0)*mms
        t,w=np.polynomial.legendre.leggauss(400); t=(t+1)*np.pi/4; x=C.R*np.sin(t); half=(w*np.pi/4*C.R*np.cos(t)/C.vc(C.n(x))).sum()/mms*1e-3
        lo,hi=max(vc-vs,(vc**2-vs**2)/3/vs),(vc**2-vs**2)/2/vs
        print('%4d %8.3f %7.3f %6.2f %8.3f %6.3f %6.1f %6.1f %6.1f %8.4f   %5.1f < %5.1f < %5.1f   %6.0f  %.4f  %.3f'%(a,c,1/(1-big*a*a0/ar2**.5),C.R,n0,c/n0,vF,vc,vs,(vc+vs)/2/vF,lo,2*c/np.pi*mms,hi,vs*1e3*np.pi*n0/2*1.054572e-34/1.380649e-23*1e9,half*1e3,2*np.pi/3*C.R/az2/c))
    print('omega of the trap: quarter period (ms) %.4f'%(1e3/4/1340))
    # the spin speed from the profile, the trap and c only. With y=sqrt(mu) as coordinate, n is a smooth function of y and the law is
    # dW/dy=(pi/2c)(4yn-(W/n)^2 dn/dy) for W=n vs. We start at the edge on the branch with vs=0, where the other branch has vs=-2c/pi
    from scipy.integrate import solve_ivp
    c=coupling(500); C=Cloud(c); n0=float(C.n(0.)); y=C.y
    s=solve_ivp(lambda t,W:[0.] if t==0 else np.pi/2/c*(4*t*y(t)-(W/y(t))**2*y(t,1)),(0,C.mu0**.5),[0.],rtol=1e-10,atol=1e-13,max_step=.01)
    print('spin speed at the center, from the profile alone: %.4f mm/s, and from the Bethe equations: %.4f'%(s.y[0,-1]/n0*mms,C.vs(n0)*mms))
    x=np.linspace(0,.99999,20001); n=C.n(x*C.R); cut=np.trapezoid(n,x)
    for name,v in (('spin',C.vs),('density',C.vc)):
        Es=v(n)*mms*1e3*np.pi*n/2*1.054572e-34/1.380649e-23*1e9; i=np.argmax(Es<250)
        print('%s: energy hbar kF v at the center %.0f nK, equal to 250 nK at x/R=%.3f, fraction of atoms beyond %.3f'%(name,Es[0],x[i],1-np.trapezoid(n[:i],x[:i])/cut))
