"""The balanced Yang-Gaudin gas with K spin states, K=2 for lithium. Units hbar=2m=1 and c=1, so the coupling is gamma=1/n.
For an edge Q the function solve gives: density n, dressed charge Z, Fermi speed vF, density speed vc, spin speed vs,
tau = ratio of the dressed sinh and cosh at the edge, r = resolvent L(Q,-Q), the pressure P and the energy density E."""
import numpy as np
from scipy.special import digamma
def kernel(x,K=2):
    return (digamma(1+1j*x/K)-digamma((1+1j*x)/K)).real/K/np.pi
def solve(Q,K=2,N=None):
    N=N or int(50+14*Q); x,w=np.polynomial.legendre.leggauss(N); x=x*Q; w=w*Q; a=2*np.pi/K
    X=np.append(x,[Q,-Q]); M=kernel(X[:,None]-x,K)*w; A=np.linalg.inv(np.eye(N)-M[:N])
    def dressed(f):
        s=A@f(x); return s,f(Q)+M[N]@s
    one,Z=dressed(lambda t:0*t+1.); e,E=dressed(lambda t:2*t)
    ch=lambda t:(np.exp(a*(t-Q))+np.exp(-a*(t+Q)))/2; sh=lambda t:(np.exp(a*(t-Q))-np.exp(-a*(t+Q)))/2
    F=dressed(ch)[1]; G=dressed(sh)[1]; r=dressed(lambda t:kernel(t+Q,K))[1]; n=w@one/2/np.pi
    return dict(n=n,g=1/n,Z=Z,vF=2*np.pi*n/K,vc=E/Z,vs=(w@(sh(x)*e))/(w@(ch(x)*one)),tau=G/F,r=r,P=w@(x*e)/2/np.pi,E=w@(x*x*one)/2/np.pi)
def at(g,K=2):
    """the gas with a given coupling gamma"""
    from scipy.optimize import brentq
    return solve(np.exp(brentq(lambda t:np.log(solve(np.exp(t),K)['g']/g),np.log(1e-3),np.log(200),xtol=1e-13)),K)
