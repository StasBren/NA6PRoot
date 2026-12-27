"""Lookup tables for the page: electron arrival angle and drift time per birth point, ion height and induced share against angle and age."""
import json, numpy as np, pandas as pd
from model import *
from scipy.optimize import minimize
# electron: trace against E (electrons go up the potential). grid nodes
du=np.linspace(0,1.5,31); vv=np.linspace(0,3,61); G=np.meshgrid(du,vv,indexing='ij'); 
z=(G[0]+1j*np.minimum(G[1],2.999)).ravel(); z=np.where(abs(z-0)<.02,.02+0j,z); z=np.where((z.real>1.4999)&(z.imag<1e-6),1.4999,z); z=np.where(z.imag<1e-9,z.real+1e-9j,z)
done=np.zeros(len(z),bool); n=len(z); path=[]
for it in range(4000):
    e=E(z); m=abs(e); u=-e/m; near=np.min([abs(z-w) for w in (0,3)],0); h=np.where(done,0,np.minimum(.01,np.maximum(near-.02,1e-4)*.5)); e2=E(z+u*h/2); m2=abs(e2); z=z-e2/m2*h; path.append((h,m2*10)); done|=near<.0202
    if done.all(): break
print('steps',it,done.mean()); H=np.array([p[0] for p in path]); M=np.array([p[1] for p in path])
w=np.where(abs(z)<.1,0,3.); ang=np.angle(z-w); wi=(w>0).astype(int); print('to next wire',wi.sum())
def T(p): v0,E0=p; vel=v0*M/(M+E0); return (H*.1/vel).sum(0)*1000   # ns, vel in cm/us
X=pd.read_csv('/home/claude/sasha_in/data/gun_p10_main/crossings.csv',usecols=['id'],nrows=2)
def track(d,t): 
    i=np.interp(d,du,np.arange(31)); a=int(min(i,29)); f=i-a; q=t.reshape(31,61); return ((1-f)*q[a]+f*q[a+1]).mean()
tg=[19.2,23.5,47.0]; r=minimize(lambda p:sum((track(d,T(p))/g-1)**2 for d,g in zip((0,.75,1.45),tg)) if min(p)>0 else 9,[7,500],method='Nelder-Mead'); t=T(r.x); print('v0,E0',r.x,[round(track(d,t),1) for d in (0,.75,1.45)])
np.savez('el.npz',ang=ang.reshape(31,61),t=t.reshape(31,61))
# ions
EN=np.array([0,8,20,30,50,80,100,120,150,200,250,300,400,500,800,1000,2000]); K=np.array([1.53,1.53,1.53,1.53,1.48,1.36,1.28,1.21,1.12,.99,.89,.82,.72,.65,.52,.47,.34]); N0=2.505e19
ph=np.radians(np.arange(0,91,5.)); ages=np.r_[0,np.geomspace(2,7000,44)]; z=.025*np.exp(1j*ph); z[0]=.025+1e-7j; tt=0; S=[z.imag/3]; XX=[z.real]; RR=[1-V(z)/HV]
def vel(z): e=E(z); m=abs(e)*10; return e/abs(e)*np.interp(m/N0*1e17,EN,K)*2.687e19/N0*m*1e-8
for A in ages[1:]:
    while tt<A-1e-9: h=min(A-tt,.03*np.min(abs(z))/np.max(abs(vel(z)))); z=z+vel(z+vel(z)*h/2)*h; tt+=h
    S.append(z.imag/3); XX.append(z.real); RR.append(1-V(z)/HV)
json.dump(dict(du=31,dv=61,ang=np.degrees(ang).round(1).tolist(),t=t.round(1).tolist(),ages=ages.round(2).tolist(),S=np.array(S).T.round(5).ravel().tolist(),X=np.array(XX).T.round(4).ravel().tolist(),R=np.array(RR).T.round(5).ravel().tolist()),open('t.json','w'))
C=pd.read_csv('/mnt/user-data/uploads/na60_response_figs_v3/lut_side_switch_map_v1/map_cells.csv'); q=(C.same+C.sw).to_numpy().reshape(15,15); K_=(C.sw/(C.same+C.sw)).to_numpy().reshape(15,15); print('charge per electron map',np.round(q[::3,::3],1),q.mean())
# total angular width from the share map
from scipy.stats import norm
from scipy.interpolate import RegularGridInterpolator as RG
uc,vc=np.arange(15)*.1+.05,np.arange(15)*.2+.1; Ag=np.degrees(ang).reshape(31,61); a=RG((du,vv),Ag)(np.array(np.meshgrid(uc,vc,indexing='ij')).reshape(2,-1).T).reshape(15,15)
def Kf(s): return sum(norm.cdf((-a+360*k)/s)-norm.cdf((-a-180+360*k)/s) for k in(-1,0,1))
for s in (20,25,30,35,40,45,50): print(s,'rms diff',np.sqrt(((Kf(s)-K_)**2).mean()).round(4), np.round(Kf(s)[[0,7,12,14]][:,[0,2,5,10,14]],2).tolist())
print(np.round(K_[[0,7,12,14]][:,[0,2,5,10,14]],2).tolist()); print(np.round(a[[0,7,12,14]][:,[0,2,5,10,14]]).tolist())
