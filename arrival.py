"""The strongest repulsion in the table of Section 10: the time omega t when a wave which starts at the center arrives at the point x/R"""
from trap import *
C=Cloud(coupling(500)); w=2*np.pi*1340/1e3
def delay(v,a,m):     # with x=R sin(t), which is regular at the edge
    t,g=np.polynomial.legendre.leggauss(m); t0=np.arcsin(a); t=(t+1)*t0/2; return w*(g*t0/2*C.R*np.cos(t)/v(C.n(C.R*np.sin(t)))).sum()/mms
lam=2*np.pi/3*C.R/(C.c*az2); print('lambda/omega=%.4f, 1/lambda*log(10)=%.4f'%(lam,np.log(10)/lam))
for a in (.25,.5,.75,.9,.99,.999): print('x/R=%.3f  density %.4f  spin %.4f'%(a,delay(C.vc,a,400),delay(C.vs,a,400)),'(test with 800 points: %.4f)'%delay(C.vs,a,800))
