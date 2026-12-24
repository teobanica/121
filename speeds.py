"""The 2 speeds, their average, the number tau and the exponent p of the spin sound, for some values of the coupling"""
from gas import *
print(' gamma  vc/vF   vs/vF   average  tau     p')
for g in (.1,.5,1,2,5,10,20,50,100,1000):
    m=at(g); u,w=m['vc']/m['vF'],m['vs']/m['vF']; print('%6g %.4f  %.4f  %.4f  %.4f  %.4f'%(g,u,w,(u+w)/2,m['tau'],np.pi/2*(m['vc']**2-m['vs']**2)/m['vs']-1))
