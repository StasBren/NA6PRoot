import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':13}); d=np.array([12.7,25.4,50.8,127]); c=lambda m:np.sqrt(np.array(m)**2-400.)
f,a=plt.subplots(1,2,figsize=(13,5.2),constrained_layout=True)
for m,s,x,col,l in(([111,95,75,57],[93,79,67,46],d,'#1d55d6','Ar/CH₄ 90:10'),([77,61,33],[66.8,53.9,29.5],d[[0,1,3]],'#c0392b','pure CH₄')):
    a[0].errorbar(x,c(m),yerr=8,fmt='o',color=col,ms=8,capsize=3,label=l+', measured'); a[0].plot(x,s,'s--',mfc='w',mew=2,ms=9,color=col,label=l+', our simulation')
a[0].set(xscale='log',xlabel='wire diameter (µm)',ylabel='FWHM of the whole event (deg)',ylim=(0,140),title='Test against Okuno: alpha particles, very low gain'); a[0].set_xticks(d,[str(x) for x in d]); a[0].minorticks_off(); a[0].legend(frameon=False,fontsize=11,loc='upper right')
R=[('reference',14.41,.15),('other scattering angles',14.22,.11),('energy sharing: flat',14.03,.15),('energy sharing: Green-Sawada',14.31,.10),('no Penning transfer',13.30,.18),('Penning 0.80, 723 Torr',14.63,.13),('1800 V instead of 2100 V',13.93,.19),('photons on (model C)',15.4,.4)]
y=np.arange(len(R))[::-1]; a[1].axvspan(14,18,color='#f0c36d',alpha=.35,lw=0); a[1].errorbar([r[1] for r in R],y,xerr=[r[2] for r in R],fmt='o',color='k',capsize=3); a[1].set_yticks(y,[r[0] for r in R]); a[1].set(xlim=(0,24),xlabel='SD of one avalanche (deg), median',title='Ar/CO₂ 70:30, 30 µm wire: changing the assumptions'); a[1].text(16,7.45,'our estimate',ha='center',fontsize=11); a[1].set_ylim(-.6,7.9)
f.savefig('/home/claude/out/avalanche_sd_confidence.png',dpi=140)
