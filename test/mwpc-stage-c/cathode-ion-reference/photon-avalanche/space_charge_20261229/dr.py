import sys,subprocess; sys.path.insert(0,'/home/claude/w/ok'); from analyse import *
K={'1800':214.286,'1900':228.62,'2000':242.954,'2100':257.288}
def drift(f,S,n=200):
    v=f.split('/v')[1][:4]; o=subprocess.run(['./ion_drift',str(K[v]),f,str(S),str(n)],capture_output=True,text=True).stdout.splitlines(); r={}
    for l in o: w=l.split(); r[w[0]]=(float(w[1]),float(w[2]),np.array([float(q) for q in w[3:]]))
    return r
if __name__=='__main__':
    for f in sorted(glob.glob(sys.argv[1])):
        for S,n in ((0,200),(1,200),(1,400)) if 'test' in sys.argv else ((1,200),):
            r=drift(f,S,n); print(f[5:-4],'scale',S,'steps',n,'Q %.3g'%r['start'][0],'z rms um %.0f -> %.0f'%(r['start'][1],r['grid'][1]),'FWHM start %.1f -> grid fit %.1f half %.1f'%(gfit(r['start'][2]),gfit(r['grid'][2]),half(r['grid'][2])),flush=True)
