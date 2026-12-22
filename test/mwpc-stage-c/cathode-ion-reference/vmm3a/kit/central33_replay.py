"""Read the archived NA60 central33 v2 binary. Python 3.10+, NumPy.
Run from the unpacked kit. No archive writes. One channel per strip,
no noise/timing gate. Thresholds are provisional baseline excursions.
"""
import argparse
import csv
import json
import sys
from pathlib import Path
import numpy as np
from vmm_reference import shape, matrix

HOME = Path(__file__).resolve().parent
DEFAULT = Path.home()/'na6p/primary_lut_2100_runs/pi_c33_977_v1/run'
KID = '44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97'
TRIPLE = np.dtype([('row','<i4'),('bin','<i4'),('i','<f4')])
TH = (40,60,80)

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def read_table(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def count(pairs, label):
    a = np.array(pairs,float)
    require(a.shape == (len(pairs),2) and np.isfinite(a).all(), 'invalid U/V peaks')
    counts = []
    for th in TH:
        u,v = (3*a >= th).T
        counts.append([int(x.sum()) for x in (u,v,u|v,u&v)])
    print(label, 'N =',len(a),'at 40/60/80 mV [U,V,either,both]',counts,file=sys.stderr)
    return counts

def regression():
    old=read_table(HOME/'mip_events.csv')
    ids={r['event'] for r in old}
    require(len(ids)==len(old)==977 and 'muon_0587' in ids,'invalid frozen IDs')
    peaks=[[float(r[p+'_tp200_lead_peak_fC']) for p in 'UV'] for r in old
           if r['k2a_usable'].lower()=='true']
    require(len(peaks)==929 and count(peaks,'Frozen regression')==[
        [256,259,277,238],[105,102,116,91],[53,51,58,46]],'legacy regression failed')
    return ids

def decode(buf,r):
    ident=r['id']
    n=[int(r['n'+p]) for p in 'UV']
    ne=[int(r['ne'+p]) for p in 'UV']
    off=int(r['wf_offset'])
    require(min(n)>0 and min(ne)>=0 and off>=0 and int(r['nbins'])==700
            and float(r['dt_ns'])==10,ident+' invalid dimensions')
    ions=np.frombuffer(buf,'<f4',700*sum(n),off).reshape(sum(n),700).astype(float)
    off+=4*ions.size
    hits=np.frombuffer(buf,TRIPLE,sum(ne),off)
    out={}
    i=j=0
    for p,m,k in zip('UV',n,ne):
        labels=np.array([int(s) for s in r[p+'_strips'].split()])
        require(len(labels)==m and np.all(np.diff(labels)>0),ident+' invalid labels')
        e=np.zeros((m,700))
        h=hits[j:j+k]
        require(np.all((h['row']>=0)&(h['row']<m)&(h['bin']>=0)&(h['bin']<700)),
                ident+' invalid prompt index')
        np.add.at(e,(h['row'],h['bin']),h['i'])
        ion=ions[i:i+m]
        for kind,a in [('ion',ion),('electron',e)]:
            require(np.isfinite(a).all(),ident+' nonfinite current')
            for suffix,b in [('total_fC',700),('fC_t100',10),('fC_t200',20)]:
                name=f'{p}_{kind}_{suffix}'
                ref=float(r[name])
                require(np.isclose(a[:,:b].sum()*10,ref,rtol=1e-5,atol=1e-10),
                        ident+' mismatch '+name)
        out[p]=(labels,ion+e)
        i+=m
        j+=k
    return out,off+hits.nbytes

def archive(root,ids):
    for name in ('run.json','events.csv','waveforms.f32'):
        if not (root/name).is_file():
            raise FileNotFoundError(str(root/name)+' missing. The standard send tar omits waveforms.f32.')
    meta=json.loads((root/'run.json').read_text())
    require(meta.get('complete') and meta['kernel_id']==KID, 'incomplete or unexpected kernel')
    rows=read_table(root/'events.csv')
    require(len(rows)==977 and {r['id'] for r in rows}==ids, 'wrong cohort')
    raw=np.memmap(root/'waveforms.f32',dtype='u1',mode='r')
    end=0
    for r in sorted(rows,key=lambda a:int(a['wf_offset'])):
        require(r['class']=='STRICT' and r['k2a_usable']=='true' and float(r['omitted_fC'])==0,
                'unexpected status '+r['id'])
        require(int(r['wf_offset'])==end,'offset gap/overlap '+r['id'])
        _,end=decode(raw,r)
    require(end==len(raw),'unexpected file length')
    print('Verified kernel, 977 STRICT IDs, offsets, labels and current integrals.',file=sys.stderr)
    return rows,raw

def filtered(x,tp,step):
    # Same end-of-step convention and 0-7000 ns window as primary_lut.shape_binned.
    up=round(10/step)
    size=x.shape[1]*up
    t=np.arange(1,size+1)*step
    n=1<<(2*size-1).bit_length()
    pulses=np.zeros((len(x),size))
    pulses[:,::up]=x
    freq=np.fft.rfft(pulses,n)
    for which in ('cr3','vmm'):
        box=shape(t,tp,which,True)-shape(t-10,tp,which,True)
        y=np.fft.irfft(freq*np.fft.rfft(box,n),n)[:,:size]
        yield which,t,y

def replay(rows,raw,args):
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['event','filter','tp_ns','step_ns','plane','peak_strip','peak_fC_eq',
                     'peak_time_ns','sum_peak_fC_eq','sum_time_ns','peak_mV_nominal',
                     'channels_ge40','channels_ge60','channels_ge80'])
    counts={'cr3':[],'vmm':[]}
    for r in rows:
        if not args.all and r['id']!=args.event:
            continue
        waves,_=decode(raw,r)
        for p,(labels,x) in waves.items():
            for mode,t,y in filtered(x,args.tp,args.step):
                pk=y.max(axis=1)
                k=int(pk.argmax())
                total=y.sum(axis=0)
                if p=='U':
                    counts[mode].append([])
                counts[mode][-1].append(pk[k])
                writer.writerow([r['id'],mode,args.tp,args.step,p,labels[k],pk[k],
                                 t[y[k].argmax()],total.max(),t[total.argmax()],3*pk[k],
                                 *[int((3*pk>=th).sum()) for th in TH]])
    for key,val in counts.items():
        count(val,key+' provisional (3 mV/fC)')

def self_test():
    # Mock one complete record with a nonzero byte offset and repeated prompt hits.
    ions=np.zeros((3,700),dtype='<f4')
    ions[:,0]=[1.,-.25,2.]
    tri=np.array([(0,0,1.),(0,0,.5),(0,2,.25)],dtype=TRIPLE)
    buf=b'head'+ions.tobytes()+tri.tobytes()
    r=dict(id='synthetic',nbins=700,dt_ns=10,nU=2,nV=1,neU=2,neV=1,
           U_strips='-3 0',V_strips='8',wf_offset=4)
    for p,i,e in [('U',7.5,15.),('V',20.,2.5)]:
        for suff in ('total_fC','fC_t100','fC_t200'):
            r[p+'_ion_'+suff]=i
            r[p+'_electron_'+suff]=e
    w,end=decode(buf,r)
    require(end==len(buf) and w['U'][1][0,0]==2.5 and w['V'][1][0,2]==.25,
            'binary test failed')
    x=np.array([[1.,-.25,.5,0.,0.,0.,0.,0.],[0.,.1,0.,0.,0.,.8,0.,0.]])
    for tp in (25,50,100,200):
        for dt in (1.,.25):
            for mode,t,y in filtered(x,tp,dt):
                direct=(10*x)@matrix(np.arange(9)*10,t,tp,mode).T
                require(np.max(np.abs(y-direct))<1e-10,'FFT mismatch')
    print('PASS synthetic binary + sparse prompt, FFT vs direct integration.',file=sys.stderr)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--test',action='store_true')
    g.add_argument('--check',action='store_true')
    g.add_argument('--event',help='e.g. muon_0587')
    g.add_argument('--all',action='store_true')
    p.add_argument('--run',type=Path,default=DEFAULT)
    p.add_argument('--step',type=float,choices=(1.,.25),default=1.)
    p.add_argument('--tp',type=int,choices=(25,50,100,200),default=200)
    a=p.parse_args()
    ids=regression()
    if a.test:
        self_test()
        return
    if a.event and a.event not in ids:
        p.error('event outside published 977-event manifest')
    rows,raw=archive(a.run.expanduser(),ids)
    if not a.check:
        replay(rows,raw,a)

if __name__=='__main__':
    main()

