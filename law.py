"""The exact relations: vc^2-vs^2=(K/pi)d(n vs)/dn, vc/tau-vs=K/pi, n=vc Z^2/(2 pi), and the pressure P=(K/2pi) n vs+(1/2)int vs^2 dn"""
from gas import *
from scipy.integrate import quad
for K in (2,3,6):
    for Q in (.1,.5,2.,8.):
        h=1e-3*Q; m=solve(Q,K); S=[solve(Q+j*h,K) for j in (-2,-1,1,2)]
        d=lambda f:(f(S[0])-8*f(S[1])+8*f(S[2])-f(S[3]))/12/h
        law=(m['vc']**2-m['vs']**2)/(K/np.pi*d(lambda s:s['n']*s['vs'])/d(lambda s:s['n']))-1
        I=quad(lambda q:solve(q,K)['vs']**2*solve(q,K)['Z']**2/np.pi,0,Q,epsabs=1e-12,epsrel=1e-10,limit=200)[0]
        print('K=%d gamma=%9.4f vc=%.6f vs=%.6f errors: law %.1e tau %.1e charge %.1e pressure %.1e'%(K,m['g'],m['vc'],m['vs'],law,(m['vc']/m['tau']-m['vs'])*np.pi/K-1,m['vc']*m['Z']**2/2/np.pi/m['n']-1,(K/2/np.pi*m['n']*m['vs']+I/2)/m['P']-1))
