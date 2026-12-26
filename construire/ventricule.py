# Ventriculul III si cornul temporal/occipital al ventriculilor laterali, refacute pe scanarea la 0,2 mm; corpul si atriul raman cele dinainte -> out/tras_ve.pkl
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/' # datele de dinaintea acestei corecturi (commit 8c6e806)
import sys,pickle,json;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
import numpy as np,neted as N;from neted import label,umple,W,say;from scipy.ndimage import gaussian_filter as gf,binary_closing,binary_dilation,minimum_filter1d
import edt as edt_;from skimage.measure import marching_cubes;from contururi import VT,T as TT;from tras import forma,nr,plus;from hipocamp import masca,d2;from common import *;from citire import S,ia
from scipy.interpolate import PchipInterpolator
h=.2;u=np.load(W+'ex/u200.npy',mmap_mode='r');OX=np.array([-98.05,-134.05,-72.05]);E=lambda M:edt_.edt(np.ascontiguousarray(M))*h;ID={s['id']:s for s in S}
def cutie(a,b): i=np.round((np.array(a)-OX)/h).astype(int);j=np.round((np.array(b)-OX)/h).astype(int);return np.asarray(u[i[2]:j[2],i[1]:j[1],i[0]:j[0]]).astype(np.float32),OX+i*h
def vechi(i,o,n): P,F=ia(ID[i])[:2];return umple(ap(Ti,np.asarray(P,float)),np.asarray(F),o-h/2,np.array(n),h)
def mare(m,c=None): l,_=label(m);k=np.bincount(l.ravel());k[0]=0;return l==(k.argmax() if c is None else l[tuple(c)])
def fata(M,s,o): f=np.clip(np.where(M,E(M)-h/2,-(E(~M)-h/2)),-4,4).astype(np.float32);v0=M.sum();f=gf(f,s/h);f-=np.partition(f.ravel(),-v0)[-v0];v,t,_,_=marching_cubes(np.pad(f,2,constant_values=-1),0.);v=(v-2)[:,::-1]*h+o;return dict(v=v,f=plus(v,t),vol=v0*h**3)
if __name__=='__main__':
    R={}
    # ventriculul III: lichidul dintre lamina terminala, podea, talamusuri si tela (linia striilor medulare)
    U,o=cutie((-7,-28,-22),(7,9,15));n=U.shape[::-1];Z_,Y_,X_=np.meshgrid(*[o[k]+np.arange(U.shape[2-k])*h for k in(2,1,0)],indexing='ij');wm=np.percentile(U,60);t=.42*wm
    st=np.array([(9,1.4),(5,1.2),(2.5,2),(.5,3.4),(-1,4.6),(-3,7),(-6,10),(-10,11.7),(-14,11.9),(-18,10.7),(-21,8.2),(-23.2,5.2),(-25,3.2),(-28,2)])[::-1];tav=np.interp(Y_,st[:,0],st[:,1])
    d=(U<t)&(Z_<tav)&(Y_>-26.4)&(np.abs(X_)<6.5)&~((Y_<-23.4)&(Z_<-5));d&=~((Y_>4)&(Z_>-1.5)&(np.abs(X_)>2.2))
    c=np.round((np.array([0,-2,-6])-o)/h).astype(int)[::-1];e=E(d);dd=mare(e>.25,c);d=mare(d&(E(~dd)<.45),c) # deschis cu 0,25 mm: nu trece prin membrane
    # fanta dintre talamusuri: minimul de intensitate langa linia mediana
    q=np.abs(X_[0,0])<1.6;Q=gf(U,(0,1,0) if 0 else (.6,.6,0));i=Q[:,:,q].argmin(2);mi=Q[:,:,q].min(2);xs=X_[0,0][q][i];tes=np.median(U[(np.abs(X_)>2.5)&(np.abs(X_)<5)&(Z_>2)&(Y_<-6)&(Y_>-18)]);fan=(mi<.62*tes)&(Z_[:,:,0]<tav[:,:,0])&(Y_[:,:,0]>-24.5)&(Y_[:,:,0]<1)&(Z_[:,:,0]>-6)
    fan=binary_closing(np.pad(fan,6),iterations=3)[6:-6,6:-6];l,_=label(fan|d.any(2));k=np.bincount(l.ravel());k[0]=0;fan&=l==k.argmax();xm=gf(np.where(fan,xs,0),4)/np.maximum(gf(fan.astype(float),4),1e-3);np.save(W+'out/fanta.npy',dict(o=o,fan=fan,xm=xm,tes=tes),allow_pickle=True)
    s_=fan[:,:,None]&(np.abs(X_-xm[:,:,None])<=.32)&(Z_<tav-.1);say('fanta: arie mm2',round(fan.sum()*h*h),'V3 mm3',round(d.sum()*h**3),'fanta',round((s_&~d).sum()*h**3));V=mare(d|s_,c);R['ventriculus-tertius']=fata(V,.22,o)
    # ventriculii laterali
    for sd,sg in(('s',-1),('d',1)):
        P=np.asarray(ap(Ti,np.asarray(ia(ID['ventriculus-lateralis-'+sd])[0],float)));a=P.min(0)-6;b=P.max(0)+6;a[1]=min(a[1],-74)
        if sg>0: a[0]=max(a[0],-3)
        else: b[0]=min(b[0],3)
        U,o=cutie(a,b);n=U.shape[::-1];V=vechi('ventriculus-lateralis-'+sd,o,n);x=o[0]+np.arange(n[0])*h;y=o[1]+np.arange(n[1])*h;z=o[2]+np.arange(n[2])*h
        q=VT[sd];Y=sorted(q);xx=x*sg;lo=np.array([xx.min(),z[0]]);nn=(n[0],n[2]);F=np.stack([d2(masca2(q[k_],lo,nn,xx)) for k_ in Y]) if 0 else None
        T_=np.zeros(V.shape,bool);G=[]
        from PIL import Image,ImageDraw
        for k_ in Y:
            p=np.array(nr(q[k_]));p[:,0]*=sg;im=Image.new('1',(n[0]*4,n[2]*4));ImageDraw.Draw(im).polygon([tuple(w) for w in ((p-[o[0]-h/2,o[2]-h/2])/h*4).tolist()],fill=1);m=np.asarray(im).reshape(n[2],4,n[0],4).mean((1,3))>.45;G.append(np.clip((edt_.edt(np.ascontiguousarray(m))-edt_.edt(np.ascontiguousarray(~m)))*h,-5,5))
        G=np.stack(G);f=PchipInterpolator(Y,G,axis=0)(np.clip(y,Y[0],Y[-1]));cap=np.where(y>Y[-1],(y-Y[-1])*1.2,0)+np.where(y<Y[0],(Y[0]-y)*1.2,0);T_=((f-cap[:,None,None])>0).transpose(1,0,2)
        old=V.copy();w=((y>-34.2)&(y<-3))[None,:,None]&(z<4)[:,None,None]&(np.abs(x)>14)[None,None,:];old&=~w
        # corn frontal si corp: lichidul lipit de forma veche (varful de jos, unghiul de sus si lateral)
        d=E(~old);cen=np.array([ (np.abs(x)*old[:,j].any(0)).sum()/max(old[:,j].any(0).sum(),1) for j in range(n[1])]);A=np.abs(x)[None,None,:];C_=(U<.42*np.percentile(U[(d>1)&(d<6)],60))&(A>.8)&(z>-4)[:,None,None]
        C_&=((d<4)&(y>7.5)[None,:,None])|((d<3)&(A>cen[None,:,None]-1)&((y<=7.5)&(y>-38))[None,:,None]);dd=E(C_)>.2;C_=C_&(E(~dd)<.45);l,_=label(C_|old);C_&=l==l[old][0];say(sd,'lichid adaugat',round((C_&~old).sum()*h**3),'inainte',round(old.sum()*h**3));V=binary_closing(np.pad(old|C_,4),iterations=2)[4:-4,4:-4,4:-4]|T_
        # cornul occipital: lichidul negru din prelungirea celui vechi
        oc=(U<.42*np.percentile(U[(V==0)],60));oc&=(y<-50)[None,:,None]&(y>-73)[None,:,None];oc&=E(~(V&(y<-46)[None,:,None]))<16;xm_=np.abs(x);oc&=(xm_>14)[None,None,:]&(xm_<40)[None,None,:]
        oc=E(oc)>.0;l,_=label(oc|(V&(y<-46)[None,:,None]));k_=np.bincount(l[V&(y<-46)[None,:,None]].ravel());k_[0]=0;o2=(l==k_.argmax());say(sd,'corn occipital: adaugat',round((o2&~V).sum()*h**3),'y min',y[(o2).any((0,2))].min(),'vechi',y[V.any((0,2))].min());np.save(W+f'out/occ_{sd}.npy',dict(o=o,m=np.packbits(o2),sh=o2.shape),allow_pickle=True)
        # intre atriu si cornul temporal (y -34...-50) si in cornul occipital: lichidul si plexul de pe scanare
        dk=(U<.5*np.percentile(U[(V==0)],60));w=((y<-33)&(y>-80))[None,:,None];d=E(~(V&w));q=dk&w&(d<np.where(y<-50,9,5)[None,:,None])&(np.abs(x)>13)[None,None,:]&(np.abs(x)<44)[None,None,:];q&=~((z<-13)[:,None,None]);q=binary_closing(np.pad(q|(V&w),5),iterations=4)[5:-5,5:-5,5:-5];q=E(~(E(q)>.45))<=.5
        l,_=label(q|V);q&=l==l[V][0];say(sd,'atriu adaugat',round((q&~V).sum()*h**3));V|=q
        V=mare(V);R['ventriculus-lateralis-'+sd]=fata(V,.3,o);say(sd,round(V.sum()*h**3))
    pickle.dump(R,open(W+'out/tras_ve.pkl','wb'))
