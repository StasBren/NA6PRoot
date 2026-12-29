import json,numpy as np; import full as F
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B=F.best; plt.rcParams.update({'font.size':12}); f,a=plt.subplots(1,3,figsize=(16.5,5),constrained_layout=True)
for ax,v,ch in((a[0],1460,'IROC'),(a[1],1300,'IROC')):
    o,pk=F.curves(v,'plane',.2,3.6,.08); core=F.S[f'IROC_{v}']; g=lambda w:100*(w@o)/(w@pk); gb=[x for x in B[ch,'gauss'][5] if x[0]==v][0]; ib=[x for x in B[ch,'iso'][5] if x[0]==v][0]
    ax.plot(F.T,F.D[v],color='k',lw=3,label='measured (Fig. 2)'); ax.plot(F.T,g(core),color='#7f8c8d',lw=2,ls=':',label='simulated narrow cloud only'); ax.plot(F.T,g(F.gauss(gb[2])),color='#1d55d6',lw=2,label=f'one wide Gaussian, SD {gb[2]:.0f}°'); ax.plot(F.T,g((1-ib[2])*core+ib[2]/72),color='#c0392b',lw=2,ls='--',label=f'narrow cloud + {ib[2]*100:.0f}% spread all around'); ax.axhline(0,color='gray',lw=.6); ax.set(xlabel='time (µs)',ylabel='pad signal (peak = 100)',title=f'ALICE inner chamber, {v} V',ylim=(-1.9,1.5)); ax.legend(frameon=False,fontsize=10.5,loc='upper right')
for ch,c,m in(('IROC','#1d55d6','o'),('OROC','#c0392b','s')):
    x=[{1300:19.64,1350:20.39,1400:21.14,1430:21.58,1460:22.03,1500:19.09,1550:19.72,1650:20.98,1700:21.61,1750:22.24}[q[0]] for q in B[ch,'gauss'][5]]; a[2].plot(x,[q[2] for q in B[ch,'gauss'][5]],m+'-',color=c,label=('inner' if ch=='IROC' else 'outer')+' chamber, our fit')
P=[(19.64,60),(20.39,62),(21.14,72),(21.58,80),(22.03,90.1)]; Q=[(19.09,62),(19.72,64),(20.98,72),(21.61,78),(22.24,102)]
a[2].plot(*zip(*P),'o',mfc='none',mec='#1d55d6',ms=10,mew=2,label='inner, published (Fig. 6)'); a[2].plot(*zip(*Q),'s',mfc='none',mec='#c0392b',ms=10,mew=2,label='outer, published (Fig. 6)'); a[2].axhspan(32,35,color='gray',alpha=.35,lw=0); a[2].text(19.1,27,'all ions in the microscopic simulation',fontsize=10.5); a[2].set(xlabel='field 100 µm from the wire (kV/cm)',ylabel='SD of the wide Gaussian (deg)',ylim=(0,125),title='We reproduce the published fit'); a[2].legend(frameon=False,fontsize=10.5,loc='upper left')
f.savefig('/home/claude/out/alice_review.png',dpi=130)
