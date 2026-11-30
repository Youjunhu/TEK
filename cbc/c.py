import numpy as np
import matplotlib.pyplot as plt



d = np.loadtxt('../profiles.txt')
a=0.6
r = d[:,2]
x = r/a
t1 = d[:,3]

#plt.plot(x,t1, 'ro')
R0=1.67
kappa_t = 6.96/R0
T0=2.14
delta = 0.3
r0=0.3
t2 = T0*np.exp(-kappa_t*a*delta*np.tanh((x-r0/a)/delta))
#plt.plot(x,t2)

dtdx = d[:,9]

plt.plot(x, dtdx/(-t1), 'ro')
dtdx2 = -t2*kappa_t*(1-np.tanh((x-r0/a)/delta)**2)
plt.plot(x, dtdx2/(-t2))

plt.show()


