import numpy as np
dt = 1.043939583073274E-008
te=2.4
mass=18.2188e-31
kev=1.6022e-16 
vte = np.sqrt(2*te*kev/mass)
R0=1.67
q0=1.41
dth = dt*vte/(R0*q0)
nz = 6.28/dth
print('max nz=',nz)
