# Fit the whole measured tail (4-45 us of Fig. 2) with competing ion angular distributions.
import re,csv,json,numpy as np; from fwd import load,gauss,sim,A
t=open('p2.svg').read(); C=[]
for m in re.finditer(r'<path ([^>]*?)/?>',t):
    a=m.group(1); d=re.search(r'\bd="([^"]*)"',a); tr=re.search(r'matrix\(([^)]*)\)',a)
    if not d or not tr: continue
    p=[tuple(map(float,q)) for q in re.findall(r'[ML] ?([-\d.]+)[ ,]([-\d.]+)',d.group(1))]
    if len(p)<150: continue
    M=list(map(float,tr.group(1).split(',')))
    if M[4]>100: continue
    p=np.array(p); X=M[4]+M[0]*p[:,0]; Y=M[5]+M[3]*p[:,1]; C.append((X,Y))
V=[1460,1430,1400,1350,1300,1750,1700,1650,1550,1500]; T=np.arange(4,45.01,.25); D={}
for j,((X,Y),v) in enumerate(zip(C[:10],V)): x=(X-71.346)*54/209.657; y=2-(Y-(233.255 if j<5 else 419.218))*3/142.116; D[v]=np.interp(T,x,y); 
chk={int(r['voltage']):float(r['mean_5to8us_peak100']) for r in csv.DictReader(open('gpt/results/fig2.csv'))}; print('5-8 us check',{v:(round(D[v][(T>=5)&(T<=8)].mean(),2),chk[v]) for v in V})
S=sim(); K={v:load(2 if v<1480 else 3,v,'4.1') for v in V}; dt=.02
def curves(v,which,fw,mu,rel):                           # response per start angle, on T, for peak normalisation keep raw peak separately
    q=K[v][2] if which=='plane' else K[v][3]; Q=np.c_[np.zeros(72),q]; n=Q.shape[1]; tt=np.arange(n)*dt; out=np.zeros((72,len(T))); pk=np.zeros(72); s=fw/2.355; g=np.arange(-3*s,3*s+dt,dt); k=np.exp(-.5*(g/s)**2); k/=k.sum()
    G=np.exp(-.5*np.linspace(-2,2,9)**2); G/=G.sum()
    for z,w in zip(np.linspace(-2,2,9),G):
        f=(mu/4.1)*(1+rel*z); Qi=np.array([np.interp(tt*f,tt,c) for c in Q]); i=np.diff(Qi,axis=1)/dt; sm=int(.6/dt); 
        for a in range(72): y=np.convolve(i[a],k); out[a]+=w*np.interp(T-1.5,(np.arange(len(y))-len(k)//2)*dt,y); pk[a]+=w*y[:200].max()
    return out,pk
def run(which,fw,mu,rel):
    R={}
    for v in V:
        o,pk=curves(v,which,fw,mu,rel); y=D[v]; core=S.get(('IROC_' if v<1480 else 'OROC_')+str(v)); core=gauss(33.) if core is None else core
        f=lambda w:100*(w@o)/(w@pk); rms=lambda z:np.sqrt(((z-y)**2).mean()); r={}
        r['gauss']=min((rms(f(gauss(s))),s) for s in np.arange(30,150,2.)); r['pad']=min((rms(f((1-h)*core+h*gauss(38.,270.))),round(h,2)) for h in np.arange(0,.6,.01)); r['iso']=min((rms(f((1-h)*core+h/72)),round(h,2)) for h in np.arange(0,1,.02)); c=f(core); b=(y-c).mean(); r['core+offset']=(rms(c+b),round(b,2)); r['core']=(rms(c),0); R[v]=r
    return R
best={}
for which in('plane','pad'):
    for fw in(.2,.35,.5):
        for mu in(3.6,4.1,4.6):
            for rel in(.03,.08):
                R=run(which,fw,mu,rel)
                for ch,vs in(('IROC',V[:5]),('OROC',V[5:])):
                    for k in('gauss','pad','iso','core+offset','core'):
                        q=np.sqrt(np.mean([R[v][k][0]**2 for v in vs]))
                        if (ch,k) not in best or q<best[ch,k][0]: best[ch,k]=(q,which,fw,mu,rel,[(v,round(float(R[v][k][0]),2),float(R[v][k][1])) for v in vs[::-1]])
for k,b in best.items(): print(k,'rms %.3f'%b[0],b[1:5],b[5])
json.dump({f'{a}|{b}':v for (a,b),v in best.items()},open('best.json','w'))
