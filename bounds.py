"""The inequality 4rq(sqrt(1+q^2)+1)<a with a=2pi/K and q=a vc/2, the monotonicity, the exponent p=dlog vs/dlog n, and the mean speed.
We use a grid of 80 values of Q, and then we refine the maxima. These are numerical values, without error bounds"""
from gas import *
from scipy.optimize import minimize_scalar
print('upper bound for the constant in the proof for K=2:',(1-(np.arctan(2)/2-np.log(5)/8)/np.pi)*1.112)
for K in (2,3,4,6,10):
    R=[]
    for Q in np.geomspace(.01,60,80):
        m,u,v=solve(Q,K),solve(Q*(1-1e-4),K),solve(Q*(1+1e-4),K); a=2*np.pi/K; q=a*m['vc']/2
        p=np.log(v['vs']/u['vs'])/np.log(v['n']/u['n'])
        R.append((m['g'],4*m['r']*q*(np.sqrt(1+q*q)+1)/a,m['vc']/m['vF'],m['vs']/m['vF'],p,(m['vc']+(K-1)*m['vs'])/K/m['vF']))
    R=np.array(R); q=np.geomspace(.01,60,80)
    test=lambda m:4*m['r']*np.pi/K*m['vc']*(np.hypot(1,np.pi/K*m['vc'])+1)*K/2/np.pi; mean=lambda m:(m['vc']+(K-1)*m['vs'])/K/m['vF']
    def peak(f,j):
        o=minimize_scalar(lambda t:-f(solve(t,K,120)),bounds=(q[j-2],q[j+2]),method='bounded',options=dict(xatol=1e-11)); return -o.fun,solve(o.x,K,120)['g']
    (a1,g1),(a2,g2)=peak(test,R[:,1].argmax()),peak(mean,R[:,5].argmax())
    print('K=%2d inequality: max %.6f (at gamma=%.2f), vc/vF decreasing in n: %s, vs/vF increasing: %s, p between %.4f and %.4f, mean speed/vF: min 1+%.1e on the grid, max %.8f (at gamma=%.4f)'%(K,a1,g1,(np.diff(R[:,2])<0).all(),(np.diff(R[:,3])>0).all(),R[:,4].min(),R[:,4].max(),R[:,5].min()-1,a2,g2))
