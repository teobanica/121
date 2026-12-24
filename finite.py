"""Independent test: the Yang-Gaudin equations for N atoms on a circle, solved by the Newton method. The speeds are the slopes of the
lowest excitations when one quantum number moves by one step, which changes the momentum by 2pi/L.
For the spin we compare 2 states with M-1 spins down. The residuals of the equations are checked after the iteration."""
from gas import *
th=lambda x:2*np.arctan(x); dth=lambda x:2/(1+x*x)
def energy(I,J,L,k=None,l=None):
    N,M=len(I),len(J); k=2*np.pi*I/L if k is None else k; l=np.tan(np.pi*J/(N-M+1))/2 if l is None else l
    for it in range(200):
        A=k[:,None]-l[None,:]; B=l[:,None]-l[None,:]
        f=np.append(k*L+th(2*A).sum(1)-2*np.pi*I,th(2*A).sum(0)*-1-th(B).sum(1)-2*np.pi*J)
        a=2*dth(2*A); b=dth(B)
        H=np.block([[np.diag(L+a.sum(1)),-a],[-a.T,np.diag(a.sum(0)-b.sum(1))+b]])
        d=np.linalg.solve(H,f); t=min(1,.5/abs(d).max()); k=k-t*d[:N]; l=l-t*d[N:]
        if abs(d).max()<1e-13: break
    A=k[:,None]-l[None,:]; B=l[:,None]-l[None,:]; res=max(abs(k*L+th(2*A).sum(1)-2*np.pi*I).max(),abs(th(2*A).sum(0)*-1-th(B).sum(1)-2*np.pi*J).max()); assert res<1e-9,res
    return (k*k).sum(),k,l
for g in (1.,3.,10.):
    m=at(g); old=None
    for N in (22,42,82):
        L=N*g; M=N//2; I=np.arange(N)-(N-1)/2; J=np.arange(M)-(M-1)/2
        E0,k,l=energy(I,J,L); I2=I.copy(); I2[-1]+=1; Ec=energy(I2,J,L,k,l)[0]
        J1=np.arange(M-1)-(M-2)/2; I1=I+.5; Ea,ka,la=energy(I1,J1,L,k,np.interp(np.linspace(0,1,M-1),np.linspace(0,1,M),l))
        J2=J1.copy(); J2[-1]+=1; Eb=energy(I1,J2,L,ka,la)[0]; vc,vs=(Ec-E0)*L/2/np.pi,(Eb-Ea)*L/2/np.pi
        print('gamma=%4.1f N=%3d  vc: %.6f (limit %.6f)   vs: %.4f'%(g,N,vc,m['vc'],vs)+('' if old is None else ', extrapolated in 1/N from the last 2 values: %.4f (limit %.4f)'%((N*vs-old[0]*old[1])/(N-old[0]),m['vs']))); old=(N,vs)
