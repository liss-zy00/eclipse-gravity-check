"""Step 2. Every new moon from 1996 to 2024, the solar eclipses among them, and the local contacts at each station."""
import numpy as np, pickle, re
from astropy.time import Time
from astropy.coordinates import get_body, EarthLocation, get_sun, solar_system_ephemeris
import astropy.units as u
RS=695700.; RM=1737.4*1.0; RE=6378.137
def vec(t):
    s=get_body('sun',t).cartesian.xyz.to_value(u.km).T; m=get_body('moon',t).cartesian.xyz.to_value(u.km).T
    return s,m
def rot(t):
    """Earth to sky rotation matrix at each time"""
    return np.stack([EarthLocation.from_geocentric(*(np.eye(3)[i]*1e6),unit=u.m).get_gcrs_posvel(t)[0].xyz.to_value(u.km).T/1e3 for i in range(3)],axis=2)
def circ(t,s,m,loc,R=None):
    if R is None: R=rot(t)
    p=R@np.array([loc.x.to_value(u.km),loc.y.to_value(u.km),loc.z.to_value(u.km)])
    a=s-p; b=m-p; da=np.linalg.norm(a,axis=1); db=np.linalg.norm(b,axis=1)
    x=np.linalg.norm(np.cross(a,b),axis=1); sep=np.arctan2(x,(a*b).sum(1))
    rs=np.arcsin(RS/da); rm=np.arcsin(RM/db)
    lat=loc.geodetic.lat.rad; 
    # local vertical
    lo=loc.geodetic.lon.rad; up=R@np.array([np.cos(lat)*np.cos(lo),np.cos(lat)*np.sin(lo),np.sin(lat)])
    up/=np.linalg.norm(up,axis=1)[:,None]; alt=np.degrees(np.arcsin((a*up).sum(1)/da))
    mag=np.where(sep<rs+rm,(rs+rm-sep)/(2*rs),0)
    d=np.clip(sep,1e-12,None)
    c1=np.clip((d*d+rs*rs-rm*rm)/(2*d*rs),-1,1); c2=np.clip((d*d+rm*rm-rs*rs)/(2*d*rm),-1,1)
    k=np.clip((-d+rs+rm)*(d+rs-rm)*(d-rs+rm)*(d+rs+rm),0,None)
    A=rs*rs*np.arccos(c1)+rm*rm*np.arccos(c2)-.5*np.sqrt(k)
    A=np.where(sep>=rs+rm,0,np.where(sep<=abs(rs-rm),np.pi*np.minimum(rs,rm)**2,A))
    return sep,mag,A/(np.pi*rs*rs),alt
def eixo(s,m):
    """distance from the shadow axis to the centre of the Earth, and radius of the penumbra there (km)"""
    d=m-s; D=np.linalg.norm(d,axis=1); e=d/D[:,None]; k=-(m*e).sum(1); q=m+k[:,None]*e
    return np.linalg.norm(q,axis=1),(RS+RM)*(k+D*RM/(RS+RM))/D
def estacoes():
    r={}
    for l in open('data/sg/SG station.txt'):
        p=l.split()
        if len(p)==3: r[p[0]]=(float(p[1]),float(p[2]))
    return r
if __name__=='__main__':
    # new moons
    t=Time(np.arange(Time('1996-06-01').jd,Time('2024-12-30').jd,.25),format='jd'); s,m=vec(t)
    lon=np.unwrap(np.arctan2(m[:,1],m[:,0])-np.arctan2(s[:,1],s[:,0])); k=np.arange(np.ceil(lon[0]/2/np.pi),np.floor(lon[-1]/2/np.pi)+1)
    tn=np.interp(k*2*np.pi,lon,t.jd); NM=[];E=[]
    st=estacoes(); locs={a:EarthLocation.from_geodetic(o*u.deg,b*u.deg,0*u.m) for a,(o,b) in st.items()}
    for x in tn:
        tt=Time(x+np.arange(-420,421)/1440.,format='jd',scale='utc'); s,m=vec(tt); q,P=eixo(s,m); i=np.argmin(q); g=(q[i])/RE
        pen=q<P+RE*.9985; e=pen.any(); un=(tt.unix/3600)
        NM.append((un[i],bool(e),g))
        if not e: continue
        R=rot(tt); w=np.where(pen)[0]; ev=dict(t=un[i],gamma=g,P1=un[w[0]],P4=un[w[-1]],data=tt[i].iso[:16],loc={},cheio=(w[0]>0 and w[-1]<840))
        for a,L in locs.items():
            sep,mag,ob,alt=circ(tt,s,m,L,R)
            if mag.max()>0:
                z=np.where(mag>0)[0]; j=np.argmax(mag); ev['loc'][a]=dict(C1=un[z[0]],C4=un[z[-1]],mx=un[j],mag=mag[j],ob=ob.max(),alt=alt[j],curva=(un[z],ob[z],alt[z]))
        E.append(ev)
    pickle.dump((NM,E,st),open('data/eclipses.pkl','wb'))
    print('new moons',len(NM),'eclipses',len(E),'full window',all(e['cheio'] for e in E))
    iso=lambda h:Time(h*3600,format='unix').iso[:19]
    for e in E: print(iso(e['t']),'gamma %.4f'%e['gamma'],'P1',iso(e['P1'])[11:],'P4',iso(e['P4'])[11:],'stations inside the penumbra',len(e['loc']),'with the Sun up',sum(v['alt']>0 for v in e['loc'].values()))
    print('Check, Mohe 1997-03-09 (Wang et al.: C1 00:03:29, C4 02:19:50 UT)')
    tt=Time('1997-03-08T22:30:00')+np.arange(0,18000,10)*u.s; s,m=vec(tt); L=EarthLocation.from_geodetic(122.3417*u.deg,53.4889*u.deg); sep,mag,ob,alt=circ(tt,s,m,L); z=np.where(mag>0)[0]; to=np.where(ob>=.99999)[0]
    print(tt[z[0]].iso,tt[z[-1]].iso,'mag',mag.max(),'alt',alt[mag.argmax()],'totality s',10*len(to))
