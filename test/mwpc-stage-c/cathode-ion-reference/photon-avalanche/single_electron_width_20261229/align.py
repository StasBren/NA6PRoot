# Our design cell, Penning 0.80 and 0.57 runs: per-cloud vs charge-weighted widths and three alignments
import csv,glob,numpy as np
from collections import defaultdict
P='/home/claude/w/pa/pt/'
D=lambda R:np.degrees(np.sqrt(-2*np.log(R)))
for tag in('A','R80','C'):
  for V in(1800,1900,2000,2100):
    R=[r for f in glob.glob(f'{P}design_{tag}_{V}_723_events.csv') for r in csv.DictReader(open(f)) if r['ok']=='1']
    if len(R)<20: continue
    q=np.array([float(r['ions']) for r in R]); g=q>=256; R=[r for r,o in zip(R,g) if o]; Q=q; q=q[g]
    s=np.array([float(r['sd']) for r in R]); m=np.exp(-.5*np.radians(s)**2)*np.exp(1j*np.radians([float(r['mean']) for r in R]))
    G=defaultdict(list); [G[r['u_mm'],r['v_mm']].append(i) for i,r in enumerate(R)]
    al=0;W=0
    for v in G.values():
        if len(v)>2:
            al+=abs((q[v]*m[v]).sum()); W+=q[v].sum()
    b=np.argsort(q); h=len(b)//2
    print(tag,V,'n',len(q),'zero %.0f%%'%(100*(Q==0).mean()),'gain all %.0f nonzero %.0f'%(Q.mean(),Q[Q>0].mean()),'SD median %.1f chargew(own) %.1f same-start %.1f | small half %.1f big half %.1f'%(np.median(s),D((q*abs(m)).sum()/q.sum()),(D(al/W) if W else float("nan")),np.median(s[b[:h]]),np.median(s[b[h:]])))
