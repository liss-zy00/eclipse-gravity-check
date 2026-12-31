"""Step 3. Fit each shape to every station and eclipse, and to the control windows (new moons without eclipse, shifted days).
Data and shapes are in nm/s2 (10 nm/s2 = 1 microgal).
Optional, to test the method:  s3_fit.py -60 duplo   (or sino)  adds an artificial signal to the series first.
Shapes: sino = bell, follows the covered fraction of the Sun; duplo = one dip at first and one at last contact;
degrau = step; longe = far from the eclipse; noite = Sun below the horizon."""
import numpy as np,pickle,sys
from scipy.signal import firwin
INJ=len(sys.argv)>1
S=np.load('data/series.npz'); NM,E,ST=pickle.load(open('data/eclipses.pkl','rb'))
fir=firwin(961,1/120,fs=1.0)            # 1 min steps, 2 h cut
G=np.arange(-26*60,26*60+1)/60.         # 1 min grid, hours from the centre
def filt(y): return np.convolve(y,fir,'same')
def gauss(c,fw): return np.exp(-.5*((G-c)/(fw/2.3548))**2)
def modelos(ev,loc,c):
    """shapes before the filter, on the grid G"""
    m={}
    if loc:
        x,o,al=loc['curva']; ob=np.interp(G+c,x,o,left=0,right=0); a=np.interp(G+c,x,al)
        C1,C4=loc['C1']-c,loc['C4']-c
        m['e_majorana']=ob*np.sin(np.radians(a))
        p='' if loc['alt']>0 else 'noite_'
        m[p+'a_sino']=ob
        if loc['mag']>.1:
            m[p+'b_duplo']=gauss(C1,.5)+gauss(C4,.5)
            if not p:
                m['a2_degrau']=((G>=C1)&(G<=C4))*1.
                m['b2_duplo15']=gauss(C1,.25)+gauss(C4,.25); m['b2_duplo60']=gauss(C1,1.)+gauss(C4,1.)
                if loc['mag']>.5: m['b3_duplo_forte']=m['b_duplo']; m['b3_sino_forte']=ob
    else:
        P1,P4=ev['P1']-c,ev['P4']-c
        m['c1_duplo_longe']=gauss(P1,.5)+gauss(P4,.5)
        m['c2_sino_longe']=np.where((G>P1)&(G<P4),np.cos(np.pi*(G-(P1+P4)/2)/(P4-P1)),0)
    return m
PER=np.array([25.8193417,23.9344696,12.4206012,12.0,8.2804008,8.0,6.2103006,6.0])
H=np.arange(-360,361); HL=H/360.
TD=np.c_[np.polynomial.legendre.legvander(HL,5),np.cos(2*np.pi*H[:,None]/PER),np.sin(2*np.pi*H[:,None]/PER)]
FORA=abs(H)>24; PINV=np.linalg.pinv(TD[FORA])
J=np.arange(-12,13); P3=np.polynomial.legendre.legvander(J/12.,3)
def janela(t,g,c):
    """+-12 h around c, after removing what is left of the tides (fitted on +-15 days without the central day)"""
    i=np.searchsorted(t,c); i=i if i<len(t) and (i==0 or t[i]-c<c-t[i-1]) else i-1
    if i-360<0 or i+360>=len(t): return None
    if abs(t[i+360]-t[i-360]-720)>.01 or abs(t[i]-c)>.51: return None
    y=g[i-360:i+361]; y=y-np.median(y); b=PINV@y[FORA]; r=y-TD@b
    return r[360+J],t[i]
nm=np.array([x[0] for x in NM]); ec=np.array([x[1] for x in NM])
R=[]; 
for k in ST:
    if k+'_t' not in S: continue
    t=S[k+'_t']; g=S[k+'_g'].copy()
    evs=[ev for ev in E if t[0]<ev['t']<t[-1]]
    if INJ:
        for ev in evs:
            loc=ev['loc'].get(k); c=loc['mx'] if loc else ev['t']; m=modelos(ev,loc,c)
            A=INJ_A=float(sys.argv[1]); y=0
            for n in ('b_duplo','c1_duplo_longe') if sys.argv[2]=='duplo' else ('a_sino','c2_sino_longe'):
                if n in m: y=y+A*m[n]
            if np.ndim(y): 
                f=firwin(1009,1/120,fs=1.0,window='blackman')   # on purpose, not the filter used in the model
                y=np.convolve(y,f,'same'); q=abs(t-c)<25; g[q]+=np.interp(t[q]-c,G,y)
    for ie,ev in enumerate(E):
        if ev not in evs: continue
        loc=ev['loc'].get(k); c=loc['mx'] if loc else ev['t']; w=janela(t,g,c)
        if w is None: continue
        ms=modelos(ev,loc,c); a,b=((loc['C1'],loc['C4']) if loc else (ev['P1'],ev['P4']))
        x=w[1]+J-c; far=(x<a-c-1.5)|(x>b-c+1.5)
        Tn=list(ms); T=np.array([np.interp(x,G,filt(ms[n])) for n in Tn]).T; T0=np.array([np.interp(x,G,ms[n]) for n in Tn]).T
        M=np.eye(25)-P3@np.linalg.pinv(P3); Tp=M@T; n2=(Tp**2).sum(0); U=Tp/n2; U0=(M@T0)/((M@T0)**2).sum(0)
        FP=np.linalg.pinv(P3[far]) if far.sum()>=8 else None
        i0=np.argmin(abs(nm-ev['t'])); sh=[('E',0)]
        for j in range(-12,13):
            if j and 0<=i0+j<len(nm) and not ec[i0+j]: sh.append(('A',j))
        sh+= [('B',d) for d in range(-12,13) if abs(d)>=3]
        for tp,j in sh:
            d=0 if tp=='E' else (round((nm[i0+j]-nm[i0])/24)*24 if tp=='A' else j*24)
            z=w if tp=='E' else janela(t,g,c+d)
            if z is None: continue
            y=z[0]; rf=(y[far]-P3[far]@(FP@y[far])).std() if FP is not None else np.nan
            d2=abs(np.diff(y,2))[max(0,int(a-c+12)-1):int(b-c+12)+2]
            R.append((k,ie,tp,j,rf,np.median(d2) if len(d2) else np.nan,dict(zip(Tn,U.T@y)),dict(zip(Tn,U0.T@y)),dict(zip(Tn,1/np.sqrt(n2))),y if tp=='E' else None,x))
pickle.dump(R,open('data/fits%s.pkl'%('_inj_'+'_'.join(sys.argv[1:]) if INJ else ''),'wb')); print(len(R))
