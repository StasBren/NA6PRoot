import numpy as np, pandas as pd
P=3.; L=2.99987792969; a=.015; HV=2100.; NW=np.arange(-6,7)*P
def F(z):  # sum over wires of ln tanh
    return sum(np.log(np.tanh(np.pi*(z-w)/(4*L))) for w in NW)
S=-(np.log(np.tanh(np.pi*a/(4*L)))+sum(np.log(np.tanh(np.pi*abs(w)/(4*L))) for w in NW if w)); q=HV/S; print('q',q,'V')
V=lambda z:-q*np.real(F(z))
def E(z): # complex conj derivative: E = -grad V = q*conj(F')
    k=np.pi/(4*L); d=0
    for w in NW: x=k*(z-w); d=d+k*2/np.sinh(2*x)
    return q*np.conj(d)
print('E surface kV/cm',abs(E(a+0j))/100)
