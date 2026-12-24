# Emisferele la 0,4 mm, a treia incercare: SA din normalizarea locala, scoarta crescuta din SA cu pastrarea topologiei, sant = linia unde se intalnesc malurile
import numpy as np,time,sys
from numba import njit
from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as edt,binary_dilation as dil,binary_opening as opn,binary_closing as clo,generate_binary_structure as gbs,binary_fill_holes as fillh
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=tuple(slice(*c) for c in np.load(X+'crop.npy'));V=.4
def mare(b,n=1):
    l,k=label(b);z=np.bincount(l.ravel());z[0]=0;return l==z.argmax()
@njit(cache=True)
def simplu(o,z,y,x):
    # o: 1 = obiect. Obiect 26-conex, fond 6-conex
    n=np.empty(27,np.uint8);k=0
    for a in range(-1,2):
        for b in range(-1,2):
            for c in range(-1,2): n[k]=o[z+a,y+b,x+c];k+=1
    n[13]=2;st=np.empty(27,np.int64);v=np.zeros(27,np.uint8);co=0
    for i in range(27):
        if n[i]==1 and v[i]==0:
            co+=1
            if co>1: return False
            st[0]=i;p=1;v[i]=1
            while p>0:
                p-=1;j=st[p];a=j//9;b=(j//3)%3;c=j%3
                for d in range(max(a-1,0),min(a+2,3)):
                    for e in range(max(b-1,0),min(b+2,3)):
                        for f in range(max(c-1,0),min(c+2,3)):
                            q=d*9+e*3+f
                            if n[q]==1 and v[q]==0: v[q]=1;st[p]=q;p+=1
    if co!=1: return False
    v[:]=0;co=0
    for i in (4,10,12,14,16,22):
        if n[i]==0 and v[i]==0:
            co+=1
            if co>1: return False
            st[0]=i;p=1;v[i]=1
            while p>0:
                p-=1;j=st[p];a=j//9;b=(j//3)%3;c=j%3
                for t in range(6):
                    d=a+(t==0)-(t==1);e=b+(t==2)-(t==3);f=c+(t==4)-(t==5)
                    if d<0 or d>2 or e<0 or e>2 or f<0 or f>2: continue
                    if (d!=1)+(e!=1)+(f!=1)>2: continue # vecinatatea 18
                    q=d*9+e*3+f
                    if n[q]==0 and v[q]==0: v[q]=1;st[p]=q;p+=1
    return co==1
@njit(cache=True)
def creste(o,ordine,permis):
    n=0;s=o.shape
    for r in range(3):
        k=0
        for i in ordine:
            z=i//(s[1]*s[2]);y=(i//s[2])%s[1];x=i%s[2]
            if o[z,y,x] or not permis[z,y,x]: continue
            if z<1 or y<1 or x<1 or z>s[0]-2 or y>s[1]-2 or x>s[2]-2: continue
            if simplu(o,z,y,x): o[z,y,x]=1;k+=1
        n+=k
        if k<200: break
    return n
import edt as edt_
ed=lambda b:edt_.edt(np.ascontiguousarray(b),parallel=4)
def bila(r):
    k=int(np.ceil(r/V));g=np.mgrid[-k:k+1,-k:k+1,-k:k+1]*V;return (g**2).sum(0)<=r*r+1e-6
def desch(b,r): # deschidere cu o bila, prin distante
    e=ed(b)*V>r;return ed(~e)*V<=r+.01
if __name__=='__main__' and sys.argv[1]=='A':
    m=np.load(X+'m400.npy')[C];L=np.load(X+'aseg400.npy')[C];n=np.load(X+'nn400.npy').astype(np.float32);W=np.load(X+'W4.npy');T=np.load(X+'v2/T.npy');say('citit')
    f=(m-46.)/(np.minimum(W,110)-46);jos=f<.28;gol=(f<.5)&dil(jos,gbs(3,1),iterations=3);del jos;tis=~gol&(f>.2);xm=int(round(97.95/.4))-58
    l,k=label(~tis);z=np.bincount(l.ravel());gol=(z>150)[l]&~tis;del l,f;dbg=(ed(~gol)*V).astype(np.float32);say('fond')
    fil=np.isin(L,(4,5,10,11,12,13,26,28,43,44,49,50,51,52,58,60,14,251,252,253,254,255,31,63));cer=(T!=3)&(T!=4)
    a=~gol&(n<.5)&cer&(dbg>1.15);a=gf(a.astype(np.float32),.7)>.5
    core=mare(opn(a&~dil(gol,iterations=2),gbs(3,1))|fil);say('miez',core.sum()*V**3/1000)
    wm=core.copy()
    for _ in range(4): wm|=dil(wm,gbs(3,1))&a
    wm|=clo(wm,gbs(3,1))&(n<.85);l,_=label(~wm);z=np.bincount(l.ravel());wm|=(z<400)[l];del l
    wm=mare(gf(wm.astype(np.float32),.6)>.5)|fil;say('SA',wm.sum()*V**3/1000)
    D,ix=edt(~wm,return_indices=True);D=(D*V).astype(np.float32);np.save(X+'ix.npy',ix.astype(np.int16));np.save(X+'wm.npy',wm);np.save(X+'D3.npy',D);np.save(X+'tis.npy',tis);np.save(X+'gol.npy',gol);say('D')
if __name__=='__main__' and sys.argv[1]=='B':
    m=np.load(X+'m400.npy')[C];mn=np.load(X+'mn400.npy')[C];L=np.load(X+'aseg400.npy')[C];G=np.load(X+'G4.npy');T=np.load(X+'v2/T.npy');wm=np.load(X+'wm.npy');D=np.load(X+'D3.npy');tis=np.load(X+'tis.npy');ix=np.load(X+'ix.npy',mmap_mode='r');cer=(T!=3)&(T!=4);xm=int(round(97.95/.4))-58
    hip=np.isin(L,(17,18,53,54));aproape=D<7
    gros=desch(tis&aproape,1.0);bloc=desch(tis&(D<13),1.8);say('deschideri')
    gm=tis&~wm&cer&(((D<4.8)&(gros|(D<1.7)))|(bloc&(D<11))|(hip&(D<9)));del gros
    x=np.arange(L.shape[2]);h=np.where(np.isin(T,(1,2)),T,np.where(x[None,None]<xm,1,2)).astype(np.uint8);g=np.flatnonzero(gm);pi=[np.asarray(ix[c]).ravel()[g] for c in range(3)];hf=h.ravel();hn=h[pi[0],pi[1],pi[2]];hf[g]=hn;h=hf.reshape(h.shape);np.save(X+'h.npy',h);say('emisfere')
    sep=np.zeros(gm.shape,np.float32)
    for q in range(3):
        s1=[slice(None)]*3;s2=[slice(None)]*3;s1[q]=slice(1,None);s2[q]=slice(None,-1);s1=tuple(s1);s2=tuple(s2);b=gm[s1]&gm[s2];d=np.zeros(int(b.sum()),np.float32)
        for c in range(3): I=np.asarray(ix[c]);d+=(I[s1][b].astype(np.float32)-I[s2][b])**2
        d=np.sqrt(d)*V;d[h[s1][b]!=h[s2][b]]=9;k1=m[s1][b]<=m[s2][b]
        t=sep[s1];w=t[b];w[k1]=np.maximum(w[k1],d[k1]);t[b]=w;t=sep[s2];w=t[b];w[~k1]=np.maximum(w[~k1],d[~k1]);t[b]=w
    Ds=gf(D,1.);gr=np.zeros(D.shape,np.float32)
    for q in range(3): gr+=np.gradient(Ds,axis=q)**2
    gr=np.sqrt(gr)/V;del Ds;say('margini')
    dk=np.clip((gf(m.astype(np.float32),2.5)-gf(mn.astype(np.float32),.4))/np.maximum(G-46,8),0,1);dk[D<1.]=0
    tare=gm&(((sep>2.6)&(D>1.2))|((gr<.5)&(D>1.2))|((dk>.30)&(D>1.4)));slab=gm&(((sep>1.5)&(D>1.))|((gr<.78)&(D>1.1))|((dk>.13)&(D>1.2)))
    key=(D+1.6*dk+.5*(1-np.clip(gr,0,1)))[gm];idx=np.flatnonzero(gm);idx=idx[np.argsort(key,kind='stable')].astype(np.int64);del sep,gr,dk
    o=wm.astype(np.uint8);k=creste(o,idx,(gm&~tare));say('crescut',k,'din',len(idx))
    bar=gm&(o==0);keep=bar&(tare|slab);l,_=label(keep,gbs(3,3));z=np.bincount(l.ravel());mic=(z<500);mic[0]=False;keep&=~mic[l];del l;o[bar&~keep]=1 # gropite izolate = vase, nu santuri
    F=desch((o>0)|keep|(tis&~cer&(D<8)),1.5);sub_=(o>0)&~F&(D>1.5)&~hip;o[sub_]=0;say('fire subtiri',int(sub_.sum()));I=ed(ed(~((o>0)|keep))*V<=1.2)*V>1.2;o[I&tis&(o==0)&~keep&cer]=1;del F,I
    # grosimea scoartei, netezita pe suprafata: tot ce iese cu mult peste ea (dura, vase, granulatii) cade
    ob=o>0;ext=dil(~ob&~wm,gbs(3,1))&ob&~wm&~hip;e=np.flatnonzero(ext);t=D.ravel()[e];F=np.stack([np.asarray(ix[c]).ravel()[e] for c in range(3)],1)//4;sh=tuple(s//4+1 for s in D.shape);fi=np.ravel_multi_index(F.T,sh)
    Tm=np.full(len(t),9.,np.float32)
    for it in range(4):
        ok=(t<Tm+.7)&(t>.8);w=np.bincount(fi[ok],minlength=np.prod(sh)).reshape(sh).astype(np.float32);s_=np.bincount(fi[ok],weights=t[ok],minlength=np.prod(sh)).reshape(sh).astype(np.float32);gt=gf(s_,2.2)/np.maximum(gf(w,2.2),1e-3);Tm=gt.ravel()[fi]
    say('grosime medie',float(np.median(Tm)),np.quantile(Tm,[.02,.98]).round(2));np.save(X+'gros.npy',gt)
    q=np.flatnonzero(ob&~wm&~hip);lim=gt[tuple(np.asarray(ix[c]).ravel()[q]//4 for c in range(3))]*1.22+.35+1.8*bloc.ravel()[q];cad=q[D.ravel()[q]>lim];o.ravel()[cad]=0;say('taiat peste grosime',len(cad)*V**3/1000,'cm3')
    # goluri inchise in interior (tesut departe de SA) se umplu; santurile raman
    l,_=label(o==0);z=np.bincount(l.ravel());mic=(z<30000)&(np.arange(len(z))>0);f=mic[l]&tis&~keep;del l;o[f]=1;say('goluri umplute',f.sum()*V**3/1000)
    b=np.zeros(o.shape,np.uint8)
    for q in(1,2): b[mare((o>0)&(h==q))]=q
    say('emisfere cm3',(b==1).sum()*V**3/1000,(b==2).sum()*V**3/1000);np.save(X+'br.npy',b)
    np.save(X+'gm.npy',(o>0)&~wm);np.save(X+'sk.npy',keep);np.save(X+'o3.npy',o);np.save(X+'t_o.npy',o>0)
