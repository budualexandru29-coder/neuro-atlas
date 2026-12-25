# Ultima trecere peste hartile de etichete ale sectiunilor, dupa ad_tal.py si trunchi_tal.py: ventriculii noi (ventri.py), scoarta trecuta gresit pe peretele ventriculilor, regiunile de substanta alba corectate de alba_cor.py si golurile inchise din profunzime
from poz_tal import *
import poz_tal
from scipy.ndimage import gaussian_filter as gf,binary_dilation,binary_opening
_v=pickle.load(open(W+'out/rep_zu_ventri.pkl','rb'));V=[(NR[la,SD[s]],ap(Ti,r['v']).astype(np.float32),np.asarray(r['f'],np.int32)) for (la,s),r in _v.items()];VN=np.array([q[0] for q in V]);PLX={NR['Ventriculus lateralis',c]:NR[la,c] for c in 'sd' for la,_ in [('Plexus choroideus ventriculi lateralis',0)]}
qi=json.load(open(D+'irm.json'));XX,YY,ZZ=qi['dim'];O5=np.array(qi['org'],float);COR=np.load(W+'out/alba_cor.npz')['L'];DVL=np.load(W+'out/dvl.npz')['d'];_a=np.load(W+'out/aseg5.npy');TESUT=~np.isin(_a,(0,24,4,43,5,44,14,15));SAA=~np.isin(_a,(0,24,3,42,8,47,7,46));del _a # SAA: sigur nu e scoarta dupa segmentare
ALB=np.r_[alb];ISALB=np.isin(np.arange(len(ID)),ALB);ISCX=np.isin(np.arange(len(ID)),CX);MASA=np.flatnonzero(['-massa-alba-' in i for i in ID])
LVN=np.array(list(PLX));TREI=NR['Ventriculus tertius',''];SOLID=np.r_[alb,BS,vez('corpus-callosum'),g('bg','th','hy','di','bn','cn','wa','wc','hp','am','cbn')];LIBER=np.r_[GOL,alb,BS,vez('corpus-callosum'),CX,VN,g('cbl'),vez('plexus-chor'),np.array([NR['Fornix','']])]
def plan5(A,ax,v,x0,y0,pas,h,w): # planul unei harti de 0,5 mm, cu vecinul cel mai apropiat, in grila sectiunii
    i='xyz'.index(ax);a,b=AX[ax];k=int(round((v-O5[i])/.5));dims=(XX,YY,ZZ);R=np.zeros((h,w),A.dtype)
    if not 0<=k<dims[i]: return R
    A=A[k] if i==2 else A[:,k] if i==1 else A[:,:,k];p_=np.round((x0+pas*np.arange(w)-O5[a])/.5).astype(int);q_=np.round((y0+pas*np.arange(h)-O5[b])/.5).astype(int);p=(p_>=0)&(p_<dims[a]);q=(q_>=0)&(q_<dims[b]);R[np.ix_(q,p)]=A[np.ix_(q_[q],p_[p])];return R
TOATE=np.setdiff1d(np.arange(1,len(ID)),VN)
def aproape(l,m,C): # locurile din m iau cea mai apropiata eticheta din C
    s=np.isin(l,C)&~m
    if m.any() and s.any(): ix=edt(~s,return_distances=False,return_indices=True);l[m]=l[tuple(ix)][m]
def pune(l,ax,v,x0,y0,pas,im):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax];l0=l.copy();im=im.astype(np.float32);ims=gf(im,.35/pas);inch=ims<58
    # 1. locul vechi al ventriculilor si cel nou
    s=np.isin(l,VN);l[s&inch]=0;aproape(l,s&~inch,TOATE)
    for n,P,f in V:
        if not P[:,i].min()<=v<=P[:,i].max(): continue
        m=taietura(P,f,i,a,b,v,w,h,x0,y0,pas)
        if m is None: continue
        if n not in PLX and n!=TREI: l[m]=n;continue
        m&=np.isin(l,LIBER)|(inch&~np.isin(l,g('bg','bn','hp','am')));vechi=l.copy();l[m]=n
        if n in PLX: # plexul: franjurii luminosi din interiorul ventriculului; dunga luminoasa de pe margine este peretele
            lum=m&(ims>90);dm=edt(np.pad(m,1))[1:-1,1:-1]*pas;mz=lum&(dm>.9);p=lum&((edt(~mz)*pas<1.1) if mz.any() else False);p=binary_opening(p,iterations=max(1,int(.2/pas)))
            q,k=label(p);ct=np.bincount(q.ravel(),minlength=k+1);ma=np.bincount(q[p&(dm<.45+pas/2)],minlength=k+1);per=np.bincount(q[p&(edt(np.pad(p,1))[1:-1,1:-1]<1.1)],minlength=k+1);p&=(ma<.33*per)[q];l[p]=PLX[n];r=lum&~p&(dm<1.)&(ims>105)
            if r.any(): aproape(l,r,np.r_[SOLID])
    d=plan5(DVL,ax,v,x0,y0,pas,h,w);aproape(l,(l==0)&inch&(d<30),LVN) # fasia ingusta de lichid de langa perete
    # 2. scoarta falsa de pe peretele ventriculilor laterali: e intunecata ca substanta alba, nu ca scoarta
    ZN=d<125;m=ISCX[l]&ZN&((ims<108)|(ims<150)&plan5(SAA,ax,v,x0,y0,pas,h,w))
    if ZN.any() and ISCX[l].any():
        q,k=label(ISCX[l]&~m);ar=np.bincount(q.ravel(),minlength=k+1)*pas*pas;m|=ZN&(q>0)&(ar[q]<9)&(ims<175);aproape(l,m,MASA)
    # 3. regiunile corectate ale substantei albe, cu marginea netezita la fel ca restul hartii
    R=plan5(COR,ax,v,x0,y0,pas,h,w);r=(R>0)&ISALB[l]
    if r.any():
        if pas>.3: l[r]=R[r]
        else:
            N=np.where(r,R,l);z=binary_dilation(r,iterations=5)&ISALB[l];best=np.zeros(l.shape,np.float32);out=l.copy();y,x=np.nonzero(z);sl=np.s_[max(0,y.min()-12):y.max()+13,max(0,x.min()-12):x.max()+13]
            for k in np.unique(N[z]):
                f=gf((N[sl]==k).astype(np.float32),3.2);t=(f>best[sl])&z[sl];out[sl][t]=k;best[sl][t]=f[t]
            l[:]=out
    # 4. tesut fara nume in profunzime (segmentarea spune ca nu e lichid, imaginea ca nu e intunecat), departe de scoarta
    t=plan5(TESUT,ax,v,x0,y0,pas,h,w);m=(l==0)&t&(ims>62);m&=binary_opening(m,iterations=max(1,int(.5/pas)))|(d<80)&(d>0)
    if m.any(): aproape(l,m,np.r_[alb,BS,CX,vez('corpus-callosum')])
    q,k=label(l==0)
    if k: # goluri inchise in intregime in structuri pline: vase si tesut bogat in fier
        ar=np.bincount(q.ravel(),minlength=k+1);pe=np.zeros(k+1);et=np.zeros(k+1)
        for dy,dx in((0,1),(0,-1),(1,0),(-1,0)): r=np.roll(l,(dy,dx),(0,1));tt=np.roll(q,(dy,dx),(0,1));e=(q>0)&(tt!=q);pe+=np.bincount(q[e],minlength=k+1);et+=np.bincount(q[e&np.isin(r,SOLID)],minlength=k+1)
        bun=(et>.97*np.maximum(pe,1))&(ar*pas*pas<60);bun[0]=False;z=bun[q]
        if z.any(): ix=edt(l==0,return_distances=False,return_indices=True);l[z]=l[tuple(ix)][z]
    if pas<.3 and ZN.any(): # firimituri de cateva zecimi de mm in jurul ventriculilor
        y,x=np.nonzero(ZN);sl=np.s_[y.min():y.max()+1,x.min():x.max()+1];c=l[sl].copy();mic=np.zeros(c.shape,bool);z=ZN[sl]
        for n in np.unique(c[z]):
            if n in PLX.values(): continue
            q,k=label(c==n);ar=np.bincount(q.ravel(),minlength=k+1);mic|=(q>0)&(ar[q]<14)&z
        if mic.any(): ix=edt(mic,return_distances=False,return_indices=True);l[sl]=np.where(mic,c[tuple(ix)],c)
    return int((l!=l0).sum())
if __name__=='__main__':
    import time;from multiprocessing import Process;poz_tal.pune=pune;poz_tal.IM=lambda a:a;t0=time.time()
    J=[(k,v) for k in 'xyz' for v in range(-108,84) if os.path.exists(f'{D}sectiuni/{k}{v}.bin')]
    if 'proba' in sys.argv: J=[('x',11),('y',-14),('z',-12),('y',-18),('y',-50),('z',20),('x',-30),('y',32),('x',0)]
    else: pr=Process(target=vol);pr.start()
    with Pool(3) as p: r=p.map(una,J,chunksize=4)
    print('sectiuni',len(r),'pixeli',sum(r),round(time.time()-t0));'proba' in sys.argv or pr.join();print(round(time.time()-t0))
