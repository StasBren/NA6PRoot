# ALICE ion-tail forward model: which ion angular distribution do the measured tails (Fig. 2, peak = 100) need?
import csv,glob,numpy as np
from collections import defaultdict
A=np.arange(72)*5+2.5; M=[r for r in csv.DictReader(open('gpt/results/fig2.csv'))]
def load(g,V,m):
    f=open(f'k/{g}_{V}_{m}.csv'); n=(len(f.readline().split(','))-3)//2; R=[l.split(',') for l in f]; return [r[1] for r in R],np.array([float(r[2]) for r in R]),np.array([r[3:3+n] for r in R],float),np.array([r[3+n:] for r in R],float)
def gauss(s,mu=90.): w=sum(np.exp(-.5*((A-mu+360*k)/s)**2) for k in range(-6,7)); return w/w.sum()
def sim():                                              # pooled ion births of our corrected cell / GPT's runs, all launches, ion weighted
    o={}
    for f in glob.glob('gpt/results/?ROC_*_reference_200_angles.csv'):
        h=np.zeros(72)
        for r in csv.DictReader(open(f)): h[int(float(r['angle_deg'])//5)]+=float(r['count'])
        o[f.split('/')[-1][:9]]=h/h.sum()
    return o
def pulse(q,w,fw):                                      # current after a Gaussian response of FWHM fw (us), peak = 100, time from the peak
    Q=np.r_[0,(w[:,None]*q).sum(0)]; dt=.02; i=np.diff(Q)/dt; s=fw/2.355; t=np.arange(-3*s,3*s+dt,dt); k=np.exp(-.5*(t/s)**2); k/=k.sum(); y=np.convolve(np.r_[np.zeros(len(t)),i],k)[len(t)//2:]; p=y.argmax(); return (np.arange(len(y))-p)*dt,100*y/y[p]
def win(t,y,a=3.5,b=6.5): return y[(t>=a)&(t<=b)].mean()   # Fig. 2 has the peak at 1.5 us, so 5-8 us there is 3.5-6.5 us after it
if __name__=='__main__':
    S=sim(); Wd=lambda w:np.degrees(np.sqrt(-2*np.log(abs((w*np.exp(1j*np.radians(A))).sum()))))
    for m in ('4.1','3.0'):
      for which in ('plane','pad'):
        for fw in (.2,.5):
            print(f'mobility {m}, {which}, response FWHM {fw} us'); 
            for r in M[::-1]:
                g=2 if r['chamber']=='IROC' else 3; V=int(r['voltage']); y0=float(r['mean_5to8us_peak100']); e,te,qp,qs=load(g,V,m); q=qp if which=='plane' else qs; f=lambda w:win(*pulse(q,w,fw))
                core=S.get(f"{r['chamber']}_{V}"); core=gauss(33.) if core is None else core; iso=np.ones(72)/72; pad=gauss(38.,270.)
                sg=np.arange(10,162,4.); v=np.array([f(gauss(s)) for s in sg]); s_fit=np.interp(y0,v,sg) if v.min()<=y0<=v.max() else np.nan
                def frac(h):
                    x=np.linspace(0,1,41); z=np.array([f((1-a)*core+a*h) for a in x]); return np.interp(y0,z,x) if z.min()<=y0<=z.max() else np.nan
                lower=core[36:].sum(); print('  %s %d meas %+.2f | sim cloud (SD %.0f, lower half %.1f%%) gives %+.2f | gaussian sigma needed %.0f | isotropic fraction %.2f | pad-side fraction %.2f'%(r['chamber'],V,y0,Wd(core),lower*100,f(core),s_fit,frac(iso),frac(pad)))
