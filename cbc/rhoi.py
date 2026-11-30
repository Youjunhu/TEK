import numpy as np

R0=1.67
rhoi = R0/500
print('rhoi (meter)=', rhoi)
kev = 1.6022e-16
ti0 = 2.14*kev
mass =  3.3452e-27
B0 = 2.0
charge =1.6022e-19 
omegai = B0*charge/mass
rhoi = (ti0/mass)**0.5/omegai
print('rhoi (meter)=', rhoi)
a = 0.6
rin = a*0.2
rout = a*0.8
#rwidth= 0.20488872528076152
rwidth= rout - rin
#nr = 256
nr = 1024
dr = rwidth/nr
print('dr/rhoi=', dr/rhoi)
cs =  (ti0/mass)**0.5
print('a/cs (seconds) =', a/cs)
vti = (ti0/mass)**0.5
n0 = 2*4.66e19
gyro_bohm_heat_flux = n0*ti0*vti*(rhoi/a)**2
print('gyro_bohm_heat_flux (MW/m^2) =', gyro_bohm_heat_flux/10**6)
fourpi = 4*np.pi
mu0=fourpi*1.0e-7 #permeability in SI unit
beta = 4*mu0*n0*ti0/B0**2
print('beta=', beta)

