"""Second check with a simpler method and separate code: mean gravity near the maximum minus the hours before and after,
in eclipses that cover at least about a third of the Sun, against new moons without eclipse."""
import glob,os,re,numpy as np,astropy.units as u,warnings
warnings.filterwarnings('ignore')
from astropy.time import Time
from astropy.coordinates import EarthLocation,get_body,AltAz
from astropy.utils import iers; iers.conf.auto_download=False
Z='data/sg/'
st={p[0]:(float(p[1]),float(p[2])) for p in (l.split() for l in open(Z+'SG station.txt')) if len(p)==3}
# new moons
T=Time(np.arange(2450600,2460390,.5),format='jd'); s=get_body('sun',T);m=get_body('moon',T)
x=np.unwrap(np.radians(m.geocentrictrueecliptic.lon.deg-s.geocentrictrueecliptic.lon.deg)); k=np.arange(np.ceil(x[0]/2/np.pi),x[-1]/2/np.pi)
nm=np.interp(k*2*np.pi,x,T.jd); print('new moons',len(nm))
grid=(nm[:,None]+np.arange(-4,4.01,.5)/24).ravel(); TT=Time(grid,format='jd')
def geo(lon,lat):
    f=AltAz(obstime=TT,location=EarthLocation(lon=lon*u.deg,lat=lat*u.deg))
    a=get_body('sun',TT,f.location).transform_to(f);b=get_body('moon',TT,f.location).transform_to(f)
    sh=(len(nm),-1); return a.separation(b).deg.reshape(sh),a.alt.deg.reshape(sh),grid.reshape(sh)
E,C=[],[]; cache={}
for f in sorted(glob.glob(Z+'*.ggp')):
    n=os.path.basename(f)[:-4]; b=n if n in st else n.split('-')[0]
    if b not in st: print('no position',n); continue
    r=[l.split()[:3] for l in open(f,errors='replace') if re.match(r'\s*(19|20)\d{6}\s+\d{6}\s',l)]
    t=np.array([np.datetime64(f'{d[:4]}-{d[4:6]}-{d[6:]}T{h[:2]}:{h[2:4]}:{h[4:]}') for d,h,_ in r]).astype('datetime64[s]').astype(float)/86400+2440587.5
    g=np.array([float(q[2]) for q in r])/10   # microGal
    if b not in cache: cache[b]=geo(*st[b])
    sep,alt,gr=cache[b]
    for i in range(len(nm)):
        j=np.argmin(sep[i]); 
        if alt[i,j]<10: continue
        d=(t-gr[i,j])*24; w=abs(d)<=7
        if w.sum()<14: continue
        d,y=d[w],g[w]; o=abs(d)>=3
        if (d[o]<0).sum()<3 or (d[o]>0).sum()<3: continue
        p=np.polyfit(d[o],y[o],2); q=y-np.polyval(p,d)
        A=q[abs(d)<=1.01].mean(); D=q[(abs(d)>=.7)&(abs(d)<=1.8)].mean()
        (E if sep[i,j]<.35 else C).append((n,i,A,D,sep[i,j]))
E=np.array(E,object);C=np.array(C,object); print('eclipse pairs',len(E),'control pairs',len(C))
S={n:1.4826*np.median(abs(C[C[:,0]==n,2].astype(float))) for n in set(C[:,0])}
for col,nome in((2,'middle'),(3,'both sides')):
    def comb(M):
        S={n:max(.02,1.4826*np.median(abs(C[C[:,0]==n,col].astype(float)))) for n in set(C[:,0])}
        r=[]
        for i in sorted(set(M[:,1])):
            L=[(a[col],S[a[0]]) for a in M if a[1]==i and a[0] in S and abs(a[col])<4*S[a[0]]]
            if L: v,z=map(np.array,zip(*L)); w=1/z**2; r.append(((v*w).sum()/w.sum(),w.sum()))
        return np.array(r)
    e,c=comb(E),comb(C)
    med=lambda r:(r[:,0]*np.sqrt(r[:,1])).sum()/np.sqrt(r[:,1]).sum()
    rng=np.random.default_rng(1); b=[med(c[rng.integers(0,len(c),len(e))]) for _ in range(5000)]
    print(nome,'%d eclipses, effect %.4f uGal; new moons %.4f +- %.4f; difference %.4f; p=%.2f'%(len(e),med(e),np.mean(b),np.std(b),med(e)-np.mean(b),np.mean(abs(b-np.mean(b))>=abs(med(e)-np.mean(b)))))
