"""Coordinates of the plots, for TikZ"""
from trap import *
from scipy.integrate import solve_ivp
def out(name,X,Y): print('%% '+name+'\n'+' '.join('(%.3f,%.4f)'%(x,y) for x,y in zip(X,Y)))
for K in (2,3,6):
    R=[solve(t,K) for t in np.geomspace(.004,130,160)]; G=np.log10([m['g'] for m in R])[::-1]
    f=lambda k:CubicSpline(G,np.array([k(m) for m in R])[::-1]); X=np.linspace(-1,3,57)
    out('K=%d vc/vF'%K,X,f(lambda m:m['vc']/m['vF'])(X)); out('K=%d vs/vF'%K,X,f(lambda m:m['vs']/m['vF'])(X)); out('K=%d mean'%K,X,f(lambda m:(m['vc']+(K-1)*m['vs'])/K/m['vF'])(X))
    if K==2:
        out('mean, enlarged: 100*(mean-1)',X,100*(f(lambda m:(m['vc']+m['vs'])/2/m['vF'])(X)-1))
        out('exponent p',X,f(lambda m:np.pi/2*(m['vc']**2-m['vs']**2)/m['vs']-1)(X))
        out('tau',X,f(lambda m:m['tau'])(X))
        out('lower bound 1',X,f(lambda m:(np.sqrt(m['vc']**2+9/np.pi**2)-3/np.pi)/m['vF'])(X)); out('lower bound 2',X,f(lambda m:(m['vc']-2/np.pi)/m['vF'])(X)); out('upper bound',X,f(lambda m:(np.sqrt(m['vc']**2+4/np.pi**2)-2/np.pi)/m['vF'])(X))
        Q=np.linspace(0,4,41); S=[solve(max(t,1e-3)) for t in Q]
        out('inequality, exact',Q,[4*m['r']*np.pi*m['vc']/2*(np.sqrt(1+(np.pi*m['vc']/2)**2)+1)/np.pi for m in S])
        out('inequality, bound of the proof',Q,[4*t*(np.sqrt(1+np.pi**2*t*t)+1)/np.pi/(1+4*t*t)*(1-(np.arctan(2)/2-np.log(5)/8)/np.pi) for t in Q])
C=Cloud(coupling(500)); R=C.R; X=np.append(np.linspace(0,.96,25),[.975,.99,.996,1]); n=C.n(X*R)
print('% R=',R); out('density',X,n/n[0]); out('vc',X,C.vc(n)*mms/100); out('vs',X,C.vs(n)*mms/100)
w=2*np.pi*1340/1e3       # with x=R sin(t) the time to the point x is regular at the edge
def delay(v,t0,m=400):
    t,g=np.polynomial.legendre.leggauss(m); t=(t+1)*t0/2; return (g*t0/2*R*np.cos(t)/v(C.n(R*np.sin(t)))).sum()/mms/1e0
th=np.linspace(0,np.pi/2,21); T=np.array([w*delay(C.vc,t) for t in th]); edge=T[-1]; print('% time of the density wave to the edge, omega t=',edge)
out('density ray, x/R and omega t, with the return',np.append(np.sin(th),np.sin(th[::-1][1:])),np.append(T,2*edge-T[::-1][1:]))
x=np.append(np.linspace(0,.95,30),1-np.geomspace(.05,1e-3,14)[1:]); S=np.array([w*delay(C.vs,np.arcsin(a),2000) for a in x])
out('spin ray, x/R and omega t',x[S<6.2],S[S<6.2])
