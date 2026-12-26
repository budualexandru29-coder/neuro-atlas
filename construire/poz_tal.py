# Aduce hartile de etichete (sectiunile fine si volumul de 0,5 mm) la zi cu nucleii asezati de rep_x.py si cu girusurile unite de ex_cx.py. Se ruleaza ultimul, dupa pack.py si dupa celelalte *_tal.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
from hd_scrie import taietura
from common import *
import json,gzip
from PIL import Image
from scipy.ndimage import distance_transform_edt as edt,label
from scipy.spatial import cKDTree
from multiprocessing import Pool
D=W+'site/data/';S=json.load(open(D+'atlas.json'))['structuri'];SD={'l':'s','r':'d','m':'','v':'v'};NR={(s['la'],s['s']):i+1 for i,s in enumerate(S)};G=np.array(['']+[s['g'] for s in S]);ID=np.array(['']+[s['id'] for s in S])
F=pickle.load(open(W+'out/rep_x.pkl','rb'));noi=F.pop('noi');M=[(NR[la,SD[s]],r) for (la,s),r in F.items()]+[(NR[r['la'],SD[r['side']]],r) for r in noi]
g=lambda *x:np.flatnonzero(np.isin(G,x));alb=np.flatnonzero([('massa-alba' in i or i.startswith('substantia-alba')) for i in ID]);BS=g('bs');GOL=np.array([0]);vez=lambda k:np.flatnonzero([i.startswith(k) for i in ID])
C=[];BULB=NR['Medulla oblongata','']
for n,r in M: # (numar, varfuri MNI, triunghiuri, etichetele pe care le poate acoperi, cere tesut)
    i=ID[n];P=ap(Ti,np.asarray(r['v'],float)).astype(np.float32);f=np.asarray(r['f'],np.int32)
    if S[n-1]['g']=='cn' or i.startswith(('locus','nucleus-gracilis','nucleus-cuneatus','nucleus-olivaris-superior')): ok=np.r_[BS,GOL,vez('corpus-medullare'),vez('substantia-grisea-centralis')]
    elif i.startswith('nucleus-fastigii'): ok=vez('corpus-medullare')
    elif i.startswith('nuclei-septales'): ok=np.r_[alb,GOL,vez('area-subcallosa')]
    elif i=='fornix': ok=np.r_[alb,GOL,vez('corpus-callosum')]
    elif i.startswith(('claustrum','stria-terminalis','fornix')): ok=np.r_[alb,GOL]
    else: continue
    C.append((n,P,f,ok))
b=pickle.load(open(W+'out/rep_x.pkl','rb'))
Q=[r for r in pickle.load(open(W+'out/b_bs.pkl','rb')) if r['g']=='bs'];R_=pickle.load(open(W+'out/rep_b.pkl','rb'));geo=lambda r:F.get((r['la'],r['side'])) or R_.get((r['la'],r['side'])) or r;q=[geo(r) for r in Q];k=np.cumsum([0]+[len(r['v']) for r in q]);BSP=ap(Ti,np.concatenate([r['v'] for r in q])).astype(np.float32);BSF=np.concatenate([np.asarray(r['f'],np.int64)+a for r,a in zip(q,k)]).astype(np.int32)
UMP=np.r_[np.setdiff1d(alb,vez('substantia-alba-hemispherii')),BS,vez('corpus-callosum')];UMP_V=np.r_[UMP,g('bg','ve','th','hy','di','bn','cn','wa','wc','cxl','cxf','cxp','cxt','cxo','cxi','hp','am')];CLF=np.r_[vez('claustrum'),vez('fornix')];SUBC=vez('area-subcallosa');BAZ=[NR['Substantia alba basalis (massa alba)',c] for c in 'sd'];VECHI=np.array([c[0] for c in C]);CUT=[(-72,72),(-108,77),(-70,83)];AX=dict(x=(1,2),y=(0,2),z=(0,1));CX=g('cxf','cxp','cxt','cxo','cxi','cxl')
KX={(r['key'],r['side']):NR[r['la'],SD[r['side']]] for r in pickle.load(open(W+'out/b_cortex.pkl','rb'))};SC={}
for h in 'LR':
    z=np.load(W+f'ex/nume/lab_{h}.npz');nm=np.array([KX.get((str(x),h.lower()),0) for x in z['names']]);v,l,l0=z['v'],nm[z['lab']],nm[z['lab0']];SC[h]=(cKDTree(v),l,cKDTree(v[l!=l0]) if (l!=l0).any() else None);print(h,'puncte schimbate',(l!=l0).sum()) if __name__=='__main__' else 0
def pune(l,ax,v,x0,y0,pas,tes):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax];c=0
    def m_(P,f): return taietura(P,f,i,a,b,v,w,h,x0,y0,pas) if P[:,i].min()<=v<=P[:,i].max() else None
    s=np.isin(l,VECHI)
    if s.any(): # locul vechi al claustrului si al fornixului trece la substanta alba din jur; al celorlalti nuclei, la vecinul cel mai apropiat
        z=np.isin(l,CLF)
        if z.any() and (u:=np.isin(l,UMP)).any(): ix=edt(~u,return_distances=False,return_indices=True);l[z]=l[tuple(ix)][z]
        s=np.isin(l,VECHI);ix=edt(s,return_distances=False,return_indices=True);l[s]=l[tuple(ix)][s]
    if v>-66 or i!=2:
        m=m_(BSP,BSF)
        if m is not None:
            m&=(l==0)&tes
            if i==2: m&=v<-50
            else: m[:max(0,int((-66-CUT[2][0])/pas))]=False;m[max(0,int((-50-y0)/pas)):]=False
            l[m]=BULB;c+=int(m.sum())
    s=np.isin(l,SUBC)
    if s.any(): # scoarta ariei subcalloase nu urca in septul pelucid
        y,x=np.nonzero(s);p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;k=(p[:,2]>-4)&(p[:,1]<12)&(np.abs(p[:,0])<4.5);l[y[k],x[k]]=np.where(p[k,0]<0,BAZ[0],BAZ[1])
    for n,P,f,ok in C:
        m=m_(P,f)
        if m is None: continue
        m=m&np.isin(l,ok);m&=tes|(l>0);l[m]=n;c+=int(m.sum())
    # tesut ramas fara eticheta, inconjurat de structuri: trece la substanta alba (sau trunchiul) cel mai apropiat
    q,k=label((l==0)&tes)
    if k:
        ar=np.bincount(q.ravel(),minlength=k+1);pe=np.zeros(k+1);et=np.zeros(k+1)
        for dy,dx in((0,1),(0,-1),(1,0),(-1,0)): r=np.roll(l,(dy,dx),(0,1));tt=np.roll(q,(dy,dx),(0,1));e=(q>0)&(tt!=q);pe+=np.bincount(q[e],minlength=k+1);et+=np.bincount(q[e&np.isin(r,UMP_V)],minlength=k+1)
        bun=(ar*pas*pas>.3)&(et>.75*np.maximum(pe,1));bun[0]=False;z=bun[q]
        if z.any(): ix=edt(~np.isin(l,UMP),return_distances=False,return_indices=True);l[z]=l[tuple(ix)][z];c+=int(z.sum())
    t=np.isin(l,CX)
    if t.any():
        y,x=np.nonzero(t);p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;st=np.char.endswith(ID[l[y,x]],'-s')
        for hh,k in(('L',st),('R',~st)):
            T,lb,T2=SC[hh]
            if T2 is None or not k.any(): continue
            q=np.flatnonzero(k);d=T2.query(p[q],distance_upper_bound=4.5)[0];q=q[np.isfinite(d)]
            if not len(q): continue
            dd,j=T.query(p[q]);nou=lb[j];z=(nou>0)&(np.abs(d[np.isfinite(d)]-dd)<.35);l[y[q[z]],x[q[z]]]=nou[z];c+=int(z.sum())
    return c
IM=lambda a:a>45
def una(t):
    ax,v=t;a,b=AX[ax];n=f'{D}sectiuni/{ax}{v}.bin';B=np.frombuffer(gzip.decompress(open(n,'rb').read()),np.uint8);w,h,k=(int(q) for q in B[:6].view('<u2'));pal=B[6:6+2*k].view('<u2');x=np.bitwise_xor.accumulate(B[6+2*k:].reshape(h,w),0);l=pal[x].astype(np.uint16)[::-1].copy()
    tes=np.asarray(Image.open(n[:-3]+'webp').convert('L').resize((w,h),Image.BOX))[::-1];tes=IM(tes)
    c=pune(l,ax,v,CUT[a][0],CUT[b][1]-.2*(h-1),.2,tes);l=l[::-1];u,x=np.unique(l,return_inverse=True);assert len(u)<257;x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy()
    open(n,'wb').write(gzip.compress(np.array([w,h,len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0));return c
def vol():
    g5=np.load(W+'ex/g5.npy',mmap_mode='r')
    q=json.load(open(D+'irm.json'));X,Y,Z=q['dim'];b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);N=X*Y*Z;L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
    c=sum(pune(L[k],'z',q['org'][2]+.5*k,q['org'][0],q['org'][1],.5,IM(np.asarray(g5[k]))) for k in range(Z));u=L.ravel();open(D+'etichete.bin','wb').write(gzip.compress((u&255).astype(np.uint8).tobytes()+(u>>8).astype(np.uint8).tobytes(),9,mtime=0));print('voxeli',c,flush=True)
if __name__=='__main__':
    import time;from multiprocessing import Process;t0=time.time();J=[(ax,v) for ax,(lo,hi) in dict(x=(-71,71),y=(-107,76),z=(-70,82)).items() for v in range(lo,hi+1)]
    if 'proba' in sys.argv: J=[('z',-57),('z',-38),('z',0),('x',2)]
    else: pr=Process(target=vol);pr.start()
    with Pool(4) as p: r=p.map(una,J,chunksize=3)
    print('sectiuni',len(r),'pixeli',sum(r),round(time.time()-t0));'proba' in sys.argv or pr.join();print(round(time.time()-t0))
