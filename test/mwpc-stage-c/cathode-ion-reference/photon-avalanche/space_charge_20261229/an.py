import sys; sys.path.insert(0,'/home/claude/w/ok'); from analyse import gfit,half; import csv,glob,numpy as np
def rows(p): 
    R=list(csv.reader(open(p)))[1:]; return [([float(x) for x in r[:14]],np.array([float(x) for x in r[14:]])) for r in R]
if __name__=='__main__':
    for p in sorted(glob.glob(sys.argv[1] if len(sys.argv)>1 else '/home/claude/w/sc/camp/*.csv')):
        for a,h in rows(p): 
            ang=np.arange(72)*5-177.5; print(p.split('/')[-1][:-4],'gain %.0f'%(a[7]/a[4]),'FWHM fit %.1f half %.1f'%(gfit(h),half(h)),'opposite %.3f'%(h[abs(ang)>90].sum()/h.sum()),'photoion/pair %.2e'%(a[8]/a[7]),'maxEsc %.0f kV/cm'%a[9],'cpu %.0f'%a[13])
