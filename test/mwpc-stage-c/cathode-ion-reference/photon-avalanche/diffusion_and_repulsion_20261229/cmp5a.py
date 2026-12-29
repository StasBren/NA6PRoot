import re,csv,glob,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
px=[(401,1149),(564,1106),(733,1016),(851,918),(931,818),(1030,639),(1117,361),(1174,74)]
M=[(10**(6+(x-443)/416),(1555-y)/4.36) for x,y in px]; print('measured 10% CH4:',[(f'{q:.2e}',round(w)) for q,w in M])
S=[]
for l in open('drift_all.txt'):
    v=int(l.split('v')[1][:4]); q=float(re.search(r'Q (\S+)',l)[1]); a,b=map(float,re.search(r'start (\S+) -> grid fit (\S+)',l).groups()); S.append((v,'ph1' in l,q/2,a,b))
R=np.hypot; I=lambda q:np.interp(np.log(q),np.log([m[0] for m in M]),[m[1] for m in M])
plt.rcParams.update({'font.size':13}); f,a=plt.subplots(figsize=(10.5,6.6),constrained_layout=True)
a.errorbar(*zip(*M),yerr=8,fmt='o',color='k',ms=8,capsize=3,label='Okuno, measured (Fig. 5a, 10% CH₄, read off the plot)')
a.plot([s[2] for s in S if not s[1]],[R(s[4],20) for s in S if not s[1]],'s',color='#c0392b',ms=9,label='ours, with ion repulsion')
a.plot([s[2] for s in S if s[1]],[R(s[4],20) for s in S if s[1]],'s',mfc='none',color='#c0392b',ms=9,mew=2,label='ours, with ion repulsion and photons')
a.axhspan(R(64,20),R(69,20),color='#1d55d6',alpha=.25,lw=0,label='ours, no ion repulsion (64–69°)'); a.axhline(R(51,20),color='#1d55d6',ls='--',lw=2,label='ours, no repulsion, drift diffusion off (51°)')
a.set(xscale='log',xlim=(4e5,1e8),ylim=(0,360),xlabel='avalanche size: charge collected from the whole X-ray event (electrons)',ylabel='FWHM (deg)',title='⁵⁵Fe X-rays, Ar/CH₄ 90:10, 25.4 µm wire\n(20° detector resolution added to our points)'); a.legend(frameon=False,loc='upper left',fontsize=11.5); f.savefig('/home/claude/out/okuno_fig5a_vs_ours.png',dpi=140)
for v in(1800,1900,2000):
    for ph in(False,True):
        s=[x for x in S if x[0]==v and x[1]==ph]; q=np.mean([x[2] for x in s]); w=np.mean([R(x[4],20) for x in s]); print(v,'photons' if ph else 'no photons','Q %.2e'%q,'wire %.0f cathode %.0f with res %.0f measured there %.0f ratio %.2f'%(np.mean([x[3] for x in s]),np.mean([x[4] for x in s]),w,I(q),w/I(q)))
