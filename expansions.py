"""The 2 speeds at weak and at strong coupling. We print (exact - expansion) divided by the first neglected power"""
from gas import *
from scipy.special import zeta
z=zeta(3); L=np.log(2)
print('weak coupling, x=gamma/pi^2')
for Q in (5,10,20,40):
    m=solve(Q); x=m['g']/np.pi**2; h,f=m['vc']/m['vF'],m['vs']/m['vF']
    print('gamma=%.4f'%m['g'],'vc^2: %.3f'%((h*h-1-2*x+6*z*x**4)/x**5),'vs: %.3f'%((f-1+x-x**2/2-x**3/2-(7/8-3*z)*x**4)/x**5),'mean: (mean-1)/(x^3/2)=%.4f'%(((h+f)/2-1)*2/x**3))
print('strong coupling')
for Q in (.01,.02,.05):
    m=solve(Q); g=m['g']; h,f=m['vc']/m['vF'],m['vs']/m['vF']
    print('gamma=%.2f'%g,'vc^2: %.2f'%((h*h/4-1+8*L/g-40*L**2/g**2)*g**3),'vs: %.2f'%((f*3*g/2/np.pi**2-1+6*L/g-(24*L*L-np.pi**4/15)/g**2)*g**3))
print('vs/vF, the integral equation against the expansion for weak repulsion (gamma<=3) and for strong repulsion')
z=1.2020569031595942
for g in (.25,.5,1,2,3,20,50,100,1000):
    m=at(g); x=g/np.pi**2; w=1-x+x*x/2+x**3/2+(7/8-3*z)*x**4 if g<4 else 2*np.pi**2/3/g*(1-6*L/g+(24*L*L-np.pi**4/15)/g/g)
    print('gamma=%g: %.6f %.6f'%(g,m['vs']/m['vF'],w))
