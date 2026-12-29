from fit import *
A=D['A']; n=D['n']
def peaks(a): 
    a=np.r_[0,a,0]; return int(((a[1:-1]>a[:-2])&(a[1:-1]>=a[2:])&(a[1:-1]>60+np.minimum.reduce([a[1:-1]*0+1e9]))).sum()) if False else int(((a[1:-1]>1.15*a[:-2])&(a[1:-1]>1.15*a[2:])).sum())
z=dict(np.load('n_w22_s7.npz')); cl,w,Nt=run(None,4.,50.,z=z); b=box(cl); f=cl['first']
for lo,hi in((4,5),(6,9),(10,15),(16,60)):
    i=np.flatnonzero(bd&(n>=lo)&(n<=hi)); j=np.flatnonzero(b&(cl['n']>=lo)&(cl['n']<=hi)); W=w[cl['ev'][j]]; q=[cl['q'][f[k]:f[k]+cl['n'][k]] for k in j]
    print(lo,hi,'data n',len(i),'peaks mean %.2f'%np.mean([peaks(A[k]) for k in i]),'mean ADC/strip %.0f'%np.mean([A[k].mean() for k in i]),'lead med %.0f sat %.2f'%(np.median(D['lead'][i]),np.mean(D['lead'][i]>=1023)),'| MC n',len(j),'peaks %.2f'%np.average([peaks(x) for x in q],weights=W),'ADC/strip %.0f'%np.average([x.mean() for x in q],weights=W),'sat %.2f'%np.average(cl['lead'][j]>=1023,weights=W))
R=__import__('run96_strips').load(); s0=np.array([int(r['size0']) for r in R]); s1=np.array([int(r['size1']) for r in R]); dt=np.array([abs(float(r['dt_ns'])) for r in R]); print('P(size1>=10|size0>=10) %.3f vs overall %.3f'%((s1[s0>=10]>=10).mean(),(s1>=10).mean()))
i=np.flatnonzero(bd&(n>=10))[:8]; print(*[A[k].astype(int).tolist() for k in i],sep='\n')
