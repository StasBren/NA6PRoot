"""Anode-circuit demonstrator for the NA60+ MWPC (illustrative; every R and C value of the filter is an ASSUMPTION).
Input: full electron+ion pair response at fixed electrode potentials (single_ion_plane_response.csv, SHA checked).
Sign: physical induced charge on the metal; both cathodes negative while the positive ion drifts, anodes positive.
Node equation, anode capacitance C (detector) + Cb (bypass on the wire side of the bias resistor R):
    (C+Cb) dV/dt + V/R = -I_A0 ,   I_U = I_U0 - (C/2) dV/dt ,  I_L = I_L0 - (C/2) dV/dt     (symmetric 3+3 mm cell)
"""
import csv,sys,hashlib,numpy as np
src=sys.argv[1]; print('input sha256',hashlib.sha256(open(src,'rb').read()).hexdigest())
R=list(csv.DictReader(open(src))); t=np.array([float(r['t_ns']) for r in R]); U=-np.array([float(r['Q_U_pair_e']) for r in R]); L=-np.array([float(r['Q_L_pair_e']) for r in R])
A=-(U+L)                                   # charge that must flow through the anode node (electron already collected at t=0)
eps0=8.8541878e-12
# capacitance per unit length of a wire array at pitch p between planes at +-h (thin wires, all wires together, per wire)
def cwire(h=3.,p=3.,a=.015): return 2*np.pi*eps0/(np.pi*h/p-np.log(2*np.sinh(np.pi*a/p)))   # F/m
c=cwire(); print('capacitance per wire: %.2f pF/m'%(c*1e12))
def solve(x,tau,ts,A):                     # x = Cb/C, tau = R(C+Cb) [ns]; returns C*V(t) in e
    q=np.zeros(len(ts)); a0=0.
    q[0]=-A[0]/(1+x)
    for i in range(1,len(ts)):
        dt=ts[i]-ts[i-1]; e=np.exp(-dt/tau) if np.isfinite(tau) else 1.; g=(1-e)*tau/dt if np.isfinite(tau) else 1.
        q[i]=q[i-1]*e-(A[i]-A[i-1])/(1+x)*g   # exact for a linear ramp of the source charge
    return q
def response(x,tau,ts=t,share=1.):
    u=np.interp(ts,t,U); l=np.interp(ts,t,L); q=solve(x,tau,ts,-(u+l)); return u-share*q/2,l-share*q/2,q
if __name__=='__main__':
    i=np.argmin(abs(t-200)); print('fixed potentials, 200 ns: U %.4f L %.4f A %.4f e'%(U[i],L[i],A[i]))
    u,l,q=response(0,np.inf); print('ideal floating        : U %.4f L %.4f sum %.1e'%(u[i],l[i],abs(u+l).max()))
    k=slice(np.argmin(abs(t-195)),np.argmin(abs(t-205))+1); f=lambda y:np.polyfit(t[k],y[k],1)[0]*1.602176634e-19/1e-9*1e15
    print('currents at 200 ns fA: fixed U %.2f L %.2f; floating U %.2f L %.2f'%(f(U),f(L),f(u),f(l)))
    a=response(1.,1e3,np.arange(0,1000,.5)); b=response(1.,1e3,np.arange(0,1000,.25)); print('time-step check (0.5 vs 0.25 ns) max diff %.1e e'%abs(a[1]-b[1][::2]).max())
    print('zero source ->',abs(solve(1.,1e3,t,A*0)).max())
    print('\nCb/C   L/U ratio of plane totals at 200 ns (R very large) ; sign of the lower plane')
    for x in (0,.1,.3,1,3,10,30,100): u,l,_=response(x,np.inf); print(x,'%.3f'%(l[i]/u[i]),'same' if l[i]*u[i]>0 else 'OPPOSITE')
    lo=(U[i]+L[i])/2; print('sign change at Cb/C = %.2f'%(((U[i]+L[i])/2)/L[i]-1))
    print('\nRC [ns] with Cb=0: L/U at 200 ns'); 
    for tau in (10,50,200,1000,1e4,1e6): u,l,_=response(0,tau); print(tau,'%.3f'%(l[i]/u[i]))
    print('\nlocal cluster: share of the group length covered by the cluster strips -> L/U (ideal floating)')
    for s in (.01,.02,.05,.2,1.): u,l,_=response(0,np.inf,share=s); print(s,'%.3f'%(l[i]/u[i]))
    for n,Lw in ((10,.67),(40,.67)): C=c*n*Lw; print('group of %d wires x %.2f m: C=%.0f pF; RC with 1 Mohm %.0f us, 10 Mohm %.0f us'%(n,Lw,C*1e12,C*1e12,C*1e13))
