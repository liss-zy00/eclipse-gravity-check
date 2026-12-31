"""Figure of the README. Needs steps 1 to 4."""
import importlib,pickle,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, collections
A4=importlib.import_module('s4_stack'); R=A4.R; E=A4.E
from scipy.signal import firwin
fir=firwin(961,1/120,fs=1.); G=np.arange(-1560,1561)/60.; J=np.arange(-9,10)
P3=np.polynomial.legendre.legvander(np.arange(-12,13)/12.,3); M=np.eye(25)-P3@np.linalg.pinv(P3)
ob=A4.pilha('b_duplo',2000); w=dict(zip(ob['ids'],ob['w'])); D=collections.defaultdict(list); F=collections.defaultdict(list)
for k,ie,tp,j,rf,d2,a,a0,n,y,x in R:
    if tp!='E' or 'b_duplo' not in a or ie not in w or rf>4*A4.mrf[k]: continue
    l=E[ie]['loc'][k]; c=l['mx']; s=0
    for q in ('C1','C4'): s=s-60*np.exp(-.5*((G-(l[q]-c))/(.5/2.3548))**2)
    D[ie].append(np.interp(J,x,M@y)/10); F[ie].append(np.interp(J,x,M@np.interp(x,G,np.convolve(s,fir,'same')))/10)
ids=list(D); W=np.array([w[i] for i in ids]); W/=W.sum(); Y=np.array([np.median(D[i],0) for i in ids]); S=np.array([np.median(F[i],0) for i in ids])
m=W@Y; e=np.sqrt((W**2)@((Y-m)**2)*len(W)/(len(W)-1)); print('mean',np.round(m,3),'error',np.round(e,3))
ink='#0b0b0b'; sec='#52514e'; az='#2a78d6'; la='#eb6834'
plt.rcParams.update({'font.family':['Segoe UI','DejaVu Sans'],'text.color':ink,'axes.labelcolor':sec,'xtick.color':sec,'ytick.color':sec,'axes.edgecolor':'#c3c2b7','font.size':10})
f,(a,b)=plt.subplots(1,2,figsize=(13,5.2),facecolor='#fcfcfb',gridspec_kw=dict(wspace=.62))
for q in (a,b): q.set_facecolor('#fcfcfb'); q.spines[['top','right']].set_visible(False); q.grid(color='#e1e0d9',lw=.6); q.set_axisbelow(True)
a.plot(J,W@S,color=la,lw=2,label='what a 6 µGal double dip would look like'); a.errorbar(J,m,2*e,color=az,lw=2,marker='o',ms=5,label='measured (mean of %d eclipses, bars = 2 errors)'%len(ids))
a.set_xlabel('hours from the local maximum of the eclipse'); a.set_ylabel('change in gravity (µGal)'); a.set_ylim(-2,2); a.set_xticks(range(-9,10,3)); a.set_yticks([-2,-1,0,1,2]); a.legend(frameon=False,loc='upper center',fontsize=9); a.set_title('Gravity does not change during the eclipse',loc='left',fontsize=12,weight='bold')
O=pickle.load(open('data/stack_4_6.pkl','rb')); L=[('a_sino','Bell, Sun up'),('b_duplo','Double dip, Sun up'),('b3_duplo_forte','Double dip, magnitude > 0.5'),('c1_duplo_longe','Double dip, no local eclipse'),('c2_sino_longe','Bell, no local eclipse')]
for i,(n,t) in enumerate(L[::-1]):
    v=O[n]['lim']; b.plot([.005,v],[i,i],color=az,lw=2); b.plot(v,i,'o',color=az,ms=8); b.text(v*1.25,i,('%.3f'%v),va='center',color=ink)
b.axvspan(6,7,color=la,alpha=.9,lw=0); b.text(5.4,4.35,'claimed for 1997:\n6 to 7 µGal',ha='right',va='center',color=ink,fontsize=9)
b.set_xscale('log'); b.set_xlim(.005,15); b.set_ylim(-.6,4.8); b.set_yticks(range(5),[t for _,t in L[::-1]]); b.set_xticks([.01,.1,1,10],['0.01','0.1','1','10']); b.set_xlabel('largest effect still possible, 95% confidence (µGal, log scale)'); b.set_title('Limits',loc='left',fontsize=12,weight='bold'); b.grid(axis='y',visible=False)
f.savefig('figures/eclipse.png',dpi=140,bbox_inches='tight')
