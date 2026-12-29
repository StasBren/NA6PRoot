import csv,glob,sys,numpy as np
rng=np.random.default_rng(3); P='/home/claude/w/pa/'
def rd(fs):
    r=[x for f in fs for x in csv.DictReader(open(f)) if x['ok']=='1' and x['crossed_wire']=='0']; return np.array([float(x['ions']) for x in r]),np.array([float(x['sd']) for x in r])
def st(q,s):
    e=q[rng.integers(0,len(q),(1000,len(q)))].mean(1).std(); g=q>=256; return len(q),q.mean(),e,np.median(s[g]),*np.percentile(s[g],[16,84]),(s[g]>30).mean()*100
if __name__=='__main__':
    for f in sorted(glob.glob(P+'pt/*_events.csv')):
        q,s=rd([f])
        if len(q)>20: print(f.split('/')[-1][:-11],'n %d gain %.0f +- %.0f  SD median %.1f (%.1f-%.1f) >30: %.1f%%'%st(q,s))
