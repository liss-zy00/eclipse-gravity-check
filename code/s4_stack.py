"""Step 4. Combine stations into eclipses and eclipses into one number. Significance: 20,000 draws of new moons without eclipse.
Output in microgal. Usage: s4_stack.py [suffix of the fits file] [noise cut, 4 or 999]"""
import pickle,sys,numpy as np,collections
suf=sys.argv[1] if len(sys.argv)>1 else ''; CORTE=float(sys.argv[2]) if len(sys.argv)>2 else 4
FILT=6 if len(sys.argv)<=3 else 7
R=pickle.load(open('data/fits%s.pkl'%suf,'rb')); NM,E,ST=pickle.load(open('data/eclipses.pkl','rb')); rng=np.random.default_rng(1)
def sitio():
    s={};c=[]
    for k,(o,b) in ST.items():
        for n,(oo,bb) in c:
            if np.hypot((o-oo+180)%360*np.cos(np.radians(b))-180*np.cos(np.radians(b)),b-bb)*111<50: s[k]=n;break
        else: c.append((k,(o,b))); s[k]=k
    return s
SI=sitio()
mrf=collections.defaultdict(list)
for r in R:
    if r[2]!='E': mrf[r[0]].append(r[4])
mrf={k:np.nanmedian(v) for k,v in mrf.items()}
mad=lambda x:1.4826*np.median(abs(np.asarray(x)-np.median(x)))
def tabela(nome,excl_e=(),excl_s=()):
    D=collections.defaultdict(dict); nn={}
    for k,ie,tp,j,rf,d2,A,A0,N,y,x in R:
        if nome not in A or ie in excl_e or SI[k] in excl_s: continue
        if not np.isfinite(A[nome]) or not N[nome]<1e3: continue
        if not np.isnan(rf) and rf>CORTE*mrf[k]: continue
        D[(k,ie)][(tp,j)]=(A if FILT==6 else A0)[nome]; nn[(k,ie)]=N[nome]
    # noise of each series, from the controls
    z=collections.defaultdict(list)
    for q,d in D.items(): z[q[0]]+= [v/nn[q] for (tp,j),v in d.items() if tp!='E']
    sg={k:mad(v) for k,v in z.items()}
    ev=collections.defaultdict(dict); bruto=[]
    for ie in {q[1] for q in D}:
        qs=[q for q in D if q[1]==ie and ('E',0) in D[q]]
        ch={c for q in qs for c in D[q]}
        sm=collections.defaultdict(list)
        for q in qs: sm[SI[q[0]]].append(q)
        for c in ch:
            num=den=0
            for s,l in sm.items():
                l=[q for q in l if c in D[q]]
                if not l: continue
                w=np.array([1/(sg[q[0]]*nn[q])**2 for q in l]); a=np.array([D[q][c] for q in l]); W=w.mean(); num+=W*(w@a)/w.sum(); den+=W
            if den: ev[ie][c]=(num/den,den)
        for q in qs:
            cc=[v for (tp,j),v in D[q].items() if tp=='A']; bruto.append((q,D[q][('E',0)],sg[q[0]]*nn[q],np.mean(cc) if cc else 0))
    return ev,bruto
def pilha(nome,nsort=20000,**kw):
    ev,br=tabela(nome,**kw); ids=[];w=[];obs=[];CA=[];CB=[]
    for ie,d in ev.items():
        if ('E',0) not in d: continue
        a=np.array([v[0] for (tp,j),v in d.items() if tp=='A' and v[1]>.5*d[('E',0)][1]]); b=np.array([v[0] for (tp,j),v in d.items() if tp=='B' and v[1]>.5*d[('E',0)][1]])
        if len(a)<6 or len(b)<6: continue
        va=.5*(mad(np.r_[a,b])**2+1/d[('E',0)][1]); ids.append(ie);w.append(1/va);obs.append(d[('E',0)][0]);CA.append(a);CB.append(b)
    if not ids: return None
    w=np.array(w)/sum(w); obs=np.array(obs); o=w@obs
    def nula(C): 
        n=np.zeros(nsort)
        for wi,c in zip(w,C): n+=wi*rng.choice(c,nsort)
        return n
    A,B=nula(CA),nula(CB); res={}
    for t,n in (('A',A),('B',B)):
        m=n.mean(); s=n.std(); p=(np.sum(abs(n-m)>=abs(o-m))+1)/(nsort+1); res[t]=(o-m,s,p,m)
    a,s,p,m=res['A']; L=np.quantile(abs((A-m)+a),.95)
    return dict(n_ev=len(ids),n_se=len(br),A=a/10,s=s/10,p=p,vies=m/10,Bamp=res['B'][0]/10,Bs=res['B'][1]/10,Bp=res['B'][2],lim=L/10,ids=ids,w=w,obs=obs,CA=CA,br=br,nula=(A-m)/10,mediana=np.median(obs-np.array([c.mean() for c in CA]))/10)
if __name__=='__main__':
    nomes=['a_sino','b_duplo','c1_duplo_longe','c2_sino_longe','a2_degrau','b2_duplo15','b2_duplo60','b3_duplo_forte','b3_sino_forte','e_majorana','noite_a_sino','noite_b_duplo']
    print('suffix',suf or '-','noise cut',CORTE,'| microgal'); print('%-16s %4s %5s %9s %8s %7s %8s | %9s %7s | %8s %8s'%('shape','ecl','pairs','effect','error','p','lim95','shift ctl','p shift','mean ctl','median'))
    O={}
    for n in nomes:
        r=pilha(n)
        if not r: continue
        O[n]=r; print('%-16s %4d %5d %+9.4f %8.4f %7.4f %8.4f | %+9.4f %7.4f | %+8.4f %+8.4f'%(n,r['n_ev'],r['n_se'],r['A'],r['s'],r['p'],r['lim'],r['Bamp'],r['Bp'],r['vies'],r['mediana']))
    pickle.dump(O,open('data/stack%s_%g_%d.pkl'%(suf,CORTE,FILT),'wb'))
    if suf=='' and CORTE==4:
        import csv
        from astropy.time import Time
        EN=dict(a_sino='bell, Sun up',b_duplo='double dip at local contacts, Sun up',c1_duplo_longe='double dip at global contacts, no local eclipse',c2_sino_longe='bell, no local eclipse',a2_degrau='step between contacts',b2_duplo15='double dip, 15 min wide',b2_duplo60='double dip, 60 min wide',b3_duplo_forte='double dip, magnitude > 0.5',b3_sino_forte='bell, magnitude > 0.5',e_majorana='shielding (covered fraction x sine of altitude)',noite_a_sino='bell, Sun down',noite_b_duplo='double dip, Sun down')
        f=csv.writer(open('results/summary.csv','w',newline='')); f.writerow(['test','main_test','eclipses','station_eclipse_pairs','effect_uGal','error_uGal','p','limit95_uGal'])
        for n,r in O.items(): f.writerow([EN[n],'yes' if n in nomes[:4] else 'no',r['n_ev'],r['n_se'],'%.4f'%r['A'],'%.4f'%r['s'],'%.3f'%r['p'],'%.4f'%r['lim']])
        f=csv.writer(open('results/pairs.csv','w',newline='')); f.writerow(['eclipse','station','lon','lat','magnitude','sun_altitude_deg','first_contact_UT','last_contact_UT','double_dip_uGal','error_uGal'])
        u=lambda h:Time(h*3600,format='unix').iso[11:16]
        for q,a,s,m in sorted(O['b_duplo']['br'],key=lambda x:(x[0][1],x[0][0])):
            l=E[q[1]]['loc'][q[0]]; f.writerow([Time(E[q[1]]['t']*3600,format='unix').iso[:10],q[0],*ST[q[0]],'%.2f'%l['mag'],'%.0f'%l['alt'],u(l['C1']),u(l['C4']),'%.3f'%((a-m)/10),'%.3f'%(s/10)])
