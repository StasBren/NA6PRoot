"""NA60+/DiCE MWPC linear response reference, Python 3.10+ and NumPy.
Run --test, --summary mip_events.csv, or --event .../k2a/muon_0587.
Per-channel maxima are diagnostics before discriminator, reset or ADC.
Source for the nominal poles: ATLAS MM_Digitization/VMM_Shaper.cxx, lines 11-61.
This independent implementation uses peak normalization and integrates over bins.
"""
import argparse, csv, math, re, sys
from pathlib import Path
import numpy as np

TP = (25, 50, 100, 200)
P, R, W = 1.263, 1.149, 0.786
Z, C = complex(-R, W), complex(-0.792, -0.115)
K = 1.584

def raw(x):
    return K*np.exp(-P*x) + 2*(C*np.exp(Z*x)).real

def peak_x():
    lo, hi = 1., 2.
    for _ in range(60):
        m = (lo+hi)/2
        if -P*K*np.exp(-P*m)+2*(Z*C*np.exp(Z*m)).real > 0:
            lo = m
        else:
            hi = m
    return (lo+hi)/2

XP = peak_x()
N = raw(XP)

def shape(t, tp, mode='vmm', integrated=False):
    """Dimensionless impulse response or its integral (ns) from -infinity to t."""
    if tp <= 0:
        raise ValueError("tp must be positive")
    u = np.maximum(np.asarray(t, dtype=float), 0.) / tp
    if mode == 'cr3':
        x = u*3
        if integrated:
            return 2*tp*math.exp(3)/27*(1-np.exp(-x)*(1+x+x*x/2+x**3/6))
        return u**3*np.exp(3-x)
    if mode not in ('vmm','matched'):
        raise ValueError(mode)
    a = 1.5 if mode == 'vmm' else XP
    x = a*u
    if integrated:
        return tp/(a*N)*(-K*np.expm1(-P*x)/P + 2*(C*np.expm1(Z*x)/Z).real)
    return raw(x)/N

def matrix(edges, t, tp, mode):
    """Rows multiply bin CHARGES in fC, not currents. Columns follow input bins."""
    edges = np.asarray(edges, float)
    if not np.all(np.diff(edges)>0):
        raise ValueError("bin edges")
    F = shape(np.asarray(t)[:,None]-edges, tp, mode, True)
    return -np.diff(F,axis=1)/np.diff(edges)

def scan(edges, q, tp, mode, step=1., stop=None):
    """Exact rectangular-bin convolution evaluated on a mesh. Signed inputs."""
    q = np.atleast_2d(q)
    if step<=0 or not np.isfinite(step) or not np.isfinite(q).all():
        raise ValueError("invalid scan")
    if stop is None:
        stop=edges[-1]+8*tp
    t = np.arange(edges[0],stop+step/2,step)
    peak = np.full(len(q),-np.inf)
    when = np.zeros(len(q))
    for i in range(0,len(t),1024):
        a=t[i:i+1024]
        y=q @ matrix(edges,a,tp,mode).T
        j=np.argmax(y,axis=1)
        best=y[np.arange(len(q)),j]
        mask=best>peak
        peak[mask],when[mask]=best[mask],a[j[mask]]
    return peak,when

def read_wave(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        cr=csv.reader(f)
        names=next(cr)
        rows=list(cr)
    if len(names)!=len(set(names)) or len(rows)<2:
        raise ValueError(path)
    t=np.array([float(r[names.index('time_center_ns')]) for r in rows])
    cols={(m[1],int(m[2])):np.array([float(r[i]) for r in rows])
          for i,k in enumerate(names) if (m:=re.fullmatch(r'([UV])_(-?\d+)', k))}
    if len(cols)!=sum(bool(re.fullmatch(r'[UV]_-?\d+',k)) for k in names):
        raise ValueError("duplicate numeric strip IDs")
    dt=t[1]-t[0]
    if not (np.isfinite(t).all() and dt>0 and np.allclose(np.diff(t),dt,atol=1e-7,rtol=1e-7)):
        raise ValueError("time grid")
    return t,cols

def event(root,step,polarity):
    t,ion=read_wave(root/'replay'/'waveforms.csv')
    u,el=read_wave(root/'prompt'/'prompt_waveforms.csv')
    if t.shape!=u.shape or not np.allclose(t,u,atol=1e-7,rtol=0):
        raise ValueError('prompt grid differs')
    dt=t[1]-t[0]
    edges=np.r_[t-dt/2,t[-1]+dt/2]
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['event','plane','strip_or_sum','tp_ns','filter','peak_fC_equiv','time_ns'])
    for pl in 'UV':
        ids=sorted(k for k in ion.keys()|el.keys() if k[0]==pl)
        if not ids or not any(k[0]==pl for k in ion) or not any(k[0]==pl for k in el):
            raise ValueError("missing plane")
        q=polarity*dt*np.stack([ion.get(k,0.)+el.get(k,0.) for k in ids])
        q=np.vstack([q,q.sum(axis=0)])
        for tp in TP:
            for mode in ('cr3','vmm','matched'):
                a,b=scan(edges,q,tp,mode,step)
                for label,h,s in zip([k[1] for k in ids]+['sum'],a,b):
                    out.writerow([root.name,pl,label,tp,mode,'%.10g'%h,'%.6f'%s])

def summary(path):
    """Diagnostic only. Tabulated cumulative plane charges lose time information."""
    with open(path,encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    pairs=[(r,p) for r in rows if r['k2a_usable'].lower()=='true' for p in 'UV']
    def col(key):
        return np.array([float(r[p+'_'+key]) for r,p in pairs])
    den=np.array([float(r['ion_charge_fC']) for r,p in pairs])
    assert np.all(den>0)
    print(len(rows),'events,',len(pairs)//2,'usable, equal weight per plane and muon')
    anchors=[25,50,100,200,500,1000,2000,5000,7000]
    Q=np.stack([col('ion_fC_t%d'%j)+col('electron_fC_t%d'%j) for j in anchors],axis=1)
    q=np.diff(Q,axis=1,prepend=0.)
    def mean(v):
        return np.mean(100*v/den)
    print('Fractions (%) of avalanche ion charge. Rel. shifts are ratios of mean fractions.')
    print('t1 tp savedCR coarseCR coarseVMM matchedVMM CR_bias% shift% matched_shift% median_dt_ns')
    for t1 in (25,20,30):
        edges=np.r_[0,t1,anchors[1:]]
        for tp in TP:
            ref=col('tp%d_sum_peak_fC'%tp)
            a,b=scan(edges,q,tp,'cr3')
            v,w=scan(edges,q,tp,'vmm')
            m,_=scan(edges,q,tp,'matched')
            print(t1,tp,*('%.5f'%x for x in (mean(ref),mean(a),mean(v),mean(m),
                 100*(mean(a)/mean(ref)-1),100*(mean(v)/mean(a)-1),
                 100*(mean(m)/mean(a)-1),np.median(w-b))))
            if t1==25:
                j=next((i for i,(r,p) in enumerate(pairs) if r['event']=='muon_0587' and p=='U'),None)
                if j is not None:
                    print('  0587 U saved/CR/VMM fC-equiv.',*(round(x[j],4) for x in [ref,a,v]))
                lead=col('tp%d_lead_peak_fC'%tp)
                print('  saved leading strip p10/50/90/99 fC-equiv.',np.round(np.percentile(lead,[10,50,90,99]),3))

    holdout(q,Q,col,den)

def holdout(q,Q,col,den):
    """Leave out the target CR peak/time. One smooth signed solution, never raw data."""
    edges=np.r_[np.arange(0,501,10),1000,2000,5000,7000]
    n=50
    # 50,100,200,500 ns charge constraints. Ignore the ambiguous 25 ns boundary.
    A=[np.broadcast_to((edges[1:n+1]<=end).astype(float),(len(q),n))
       for end in (50,100,200,500)]
    B=[Q[:,i] for i in (1,2,3,4)]
    # Constrain the amplitude and approximate stationarity at the other saved times.
    # Scale derivative by Tp, so its residual is measured in charge units.
    for tp in TP:
        t=col('tp%d_sum_peak_t_ns'%tp)
        A.append(matrix(edges[:n+1],t,tp,'cr3'))
        A.append(-np.diff(shape(t[:,None]-edges[:n+1],tp,'cr3'),axis=1)*tp/10)
        B.extend([col('tp%d_sum_peak_fC'%tp),np.zeros(len(t))])
    print('Holdout: smoothness order, withheld tp, saved%, predictedCR%, VMM%, relative shift%,')
    print('median and p90 absolute relative CR error%, median peak time change in ns')
    for order in [1,2]:
        D=np.diff(np.eye(n),n=order,axis=0)
        P=D.T@D+1e-3*np.eye(n)
        for j,tp in enumerate(TP):
            keep=[i for i in range(len(A)) if i not in (4+2*j,5+2*j)]
            L=np.stack([A[i] for i in keep],axis=1)
            y=np.stack([B[i] for i in keep],axis=1)
            # Ridge-regularized least squares. Dual form solves a 10x10 system.
            H=np.linalg.inv(P)@L.transpose(0,2,1)
            lam=np.linalg.solve(L@H+1e-5*np.eye(len(keep)),y[:,:,None])
            binned=np.hstack([(H@lam)[:,:,0],q[:,5:]])
            cr,t=scan(edges,binned,tp,'cr3')
            v,u=scan(edges,binned,tp,'vmm')
            ref=B[4+2*j]
            print(order,tp,*('%.5f'%z for z in
               (100*np.mean(ref/den),100*np.mean(cr/den),100*np.mean(v/den),
                100*(np.mean(v/den)/np.mean(cr/den)-1),
                *np.percentile(abs(cr/ref-1)*100,[50,90]),np.median(u-t))))

def tests():
    print('xmax, hraw_max, tmax/tp',XP,N,XP/1.5)
    for tp in TP:
        for mode,ratio in [('cr3',1.),('vmm',XP/1.5),('matched',1.)]:
            assert abs(shape(tp*ratio,tp,mode)-1)<1e-12
            assert shape(-1.,tp,mode)==0
            assert abs(shape(0.,tp,mode))<1e-14
            base=np.array([0.,10.,20.,30.])
            q=np.array([2.,-0.4,1.3])
            t=np.array([0.,3.,14.7,27.,tp+10.,2*tp,5*tp])
            v=matrix(base,t,tp,mode)@q
            fine=matrix(np.arange(7)*5,t,tp,mode)@np.repeat(q/2,2)
            assert np.max(abs(v-fine))<2e-12
            g,w=np.polynomial.legendre.leggauss(32)
            def quad(s):
                val=0.
                for a,b,f in zip(base,base[1:],q):
                    length=np.clip(s-a,0.,b-a)
                    val+=f*length/(2*(b-a))*np.dot(w,shape(s-a-(g+1)*length/2,tp,mode))
                return val
            assert max(abs(v-np.array([quad(s) for s in t])))<2e-11
            assert np.allclose(matrix(base+17,t+17,tp,mode)@q,v,atol=1e-12)
            a,_=scan(base,[q,q*2,q*0],tp,mode,0.25)
            assert abs(a[1]-2*a[0])<1e-12 and a[2]==0
    print('PASS: causal peaks, split bins, independent quadrature, shifts, linearity and zeros')
    for mode in ['cr3','vmm','matched']:
        print(mode,'h at t/Tp = 0.25,0.5,1,2,3; area/Tp',
              np.round(shape(np.array([.25,.5,1,2,3]),1,mode),9),shape(100,1,mode,True))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--test',action='store_true')
    g.add_argument('--event',type=Path)
    g.add_argument('--summary',type=Path)
    p.add_argument('--step',type=float,default=1.)
    p.add_argument('--polarity',type=int,choices=(-1,1),default=1)
    a=p.parse_args()
    if a.test: tests()
    elif a.summary: summary(a.summary)
    else: event(a.event,a.step,a.polarity)

