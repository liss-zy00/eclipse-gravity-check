"""Step 1. Read the hourly residual series (.ggp text files) and save them in one file.
Run from the repository folder, after step 0. Times are in hours since 1970, UTC."""
import glob,os,re,numpy as np
def read(f):
    t=[];g=[];seg=[];s=0;cab=[];marc=[]
    for l in open(f,errors='replace'):
        p=l.split()
        if len(p)>=3 and re.fullmatch(r'\d{8}',p[0]) and re.fullmatch(r'\d{6}',p[1]):
            d,h=p[0],p[1]
            if d[:2] not in('19','20'): marc.append(l.strip()); continue
            t.append(np.datetime64(f'{d[:4]}-{d[4:6]}-{d[6:]}T00:00:00')+np.timedelta64(int(h[:2])*3600+int(h[2:4])*60+int(h[4:]),'s'));g.append(float(p[2]));seg.append(s)
        else:
            if p and re.fullmatch(r'[789]{8}',p[0]):
                marc.append(l.strip()); s+=1
            else: cab.append(l.strip())
    return np.array(t,'datetime64[s]'),np.array(g),np.array(seg),cab,marc
if __name__=='__main__':
    S={}
    for f in sorted(glob.glob('data/sg/*.ggp')):
        t,g,s,c,m=read(f); S[os.path.basename(f)[:-4]]=(t.astype('int64')/3600.,g)
    np.savez_compressed('data/series.npz',**{k+'_'+n:v for k,(t,g) in S.items() for n,v in zip('tg',(t,g))}); print(len(S),'series')
