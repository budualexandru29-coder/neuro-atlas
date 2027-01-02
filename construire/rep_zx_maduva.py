# Capatul de sus si cel de jos al maduvei: segmentul C1 fara capac (acolo sta fata de taietura), canalul central pana la obex, nucleii cornului posterior opriti in conul medular,
# tractul Lissauer pe toata lungimea, sacul dural pana la S2 -> out/rep_zx_maduva.pkl. Ruleaza dupa rel4.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/';sys.argv=['x','nimic']
from citire import S,ia
from taieturi import *
from scipy.interpolate import PchipInterpolator
I={s['id']:s for s in S};LS={'s':'l','d':'r'};R={};r4=pickle.load(open(X+'rel4.pkl','rb'));Y,P,NE,PLI=r4['y'],r4['P'],r4['NE'],r4['pl'];AX=P.mean(1);RX=np.abs(P[:,:,0]).max(1);un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
def norm(v,f): c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);n=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(v)) for a in range(3)],1);return un(n)
def bun(v,f): # fara triunghiuri degenerate, orientat in afara
    v=np.round(v,5);u,i=np.unique(v,axis=0,return_inverse=True);f=i.ravel()[f];f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])];q,g=np.unique(f,return_inverse=True);v=u[q];f=g.reshape(-1,3);m=v.mean(0)
    if np.einsum('ij,ij->',v[f[:,0]]-m,np.cross(v[f[:,1]]-m,v[f[:,2]]-m))<0: f=f[:,::-1]
    return v,f,norm(v,f)
def pune(i,v,f,**k): s=I[i];v,f,n=bun(np.asarray(v,float),np.asarray(f,np.int64));R[s['la'].replace(')',''),LS.get(s['s'],'m')]=dict(v=v,f=f,n=n,**k);say(i,len(f),'y',v[:,1].min().round(1),v[:,1].max().round(1))
ax=lambda y:np.stack([np.interp(y,AX[:,1],AX[:,c]) for c in range(3)],-1)
def tub(C,rx,rz,n=14): # tub inchis pe o linie, sectiune eliptica (rx pe laterala, rz pe directia fata-spate)
    t=un(np.gradient(C,axis=0));e1=np.tile([1.,0,0],(len(C),1));e1=un(e1-(e1*t).sum(1,keepdims=True)*t);e2=np.cross(t,e1);a=np.arange(n)*2*np.pi/n;v=(C[:,None]+e1[:,None]*np.cos(a)[None,:,None]*np.asarray(rx)[:,None,None]+e2[:,None]*np.sin(a)[None,:,None]*np.asarray(rz)[:,None,None]).reshape(-1,3);m=len(C);i=np.arange(m-1)[:,None]*n;j=np.arange(n)[None];j2=(j+1)%n
    f=np.r_[np.stack([i+j,i+n+j2,i+j2],-1).reshape(-1,3),np.stack([i+j,i+n+j,i+n+j2],-1).reshape(-1,3),np.c_[np.full(n,m*n),j[0],j2[0]],np.c_[np.full(n,m*n+1),(m-1)*n+j2[0],(m-1)*n+j[0]]];return np.r_[v,[C[0],C[-1]]],f
# segmentul C1
i='segmentum-medullae-spinalis-cervicale-c1';v,f=ia(I[i])[:2];v=np.asarray(v,float);f=np.asarray(f);_,g=np.unique(np.round(v,3),axis=0,return_inverse=True);g=g.ravel()[f];gr=np.bincount(g.ravel(),[1]*g.size);c=v[f].mean(1);n=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);hub=np.argmax(np.bincount(g.ravel()));cap=(g==hub).any(1);say('C1: evantaiul capacului',int(cap.sum()),v[f[g==hub][0]].round(2));q,k=np.unique(f[~cap],return_inverse=True);old=ia(I[i],True);R[I[i]['la'],'m']=dict(v=v[q],f=k.reshape(-1,3),n=norm(v,f)[q])
# canalul central
C=np.asarray(ia(I['canalis-centralis'])[0],float);ys=np.arange(1108.5,1562,3.);cz=np.array([np.median((C[np.abs(C[:,1]-y)<4]-ax(C[np.abs(C[:,1]-y)<4][:,1]))[:,2]) if (np.abs(C[:,1]-y)<4).any() else np.nan for y in ys]);ok=(ys>1140)&(ys<1522)&~np.isnan(cz);k_=np.interp(ys,Y,RX)/6
rel=gf(np.interp(ys,ys[ok],(cz/np.maximum(k_,.1))[ok]),2)*k_;L=np.c_[ys*0,ys,ax(ys)[:,2]+rel];V4=np.asarray(ia(I['ventriculus-quartus'])[0],float);ob=V4[V4[:,1]<V4[:,1].min()+.6].mean(0);say('obex',ob.round(1),'abatere canal fata de ax',rel[[0,40,80,120,-1]].round(2));L=np.r_[L[ys<1545],[[0,ob[1]+.5,ob[2]]]];t=PchipInterpolator(L[:,1],L[:,2]);y=np.arange(1108.5,ob[1]+.5,2.);C_=np.c_[y*0,y,t(y)];ra=.17+.25*np.clip((y-1555)/14,0,1)**1.5;ra*=np.clip((y-1107.5)/14,.45,1);pune('canalis-centralis',*tub(C_,ra,ra))
# nucleul propriu in mijlocul cornului posterior, tractul Lissauer intre varful cornului si suprafata, ambele pana in conul medular; intermediomedialul langa canal
def corn(sd): # centrul si varful cornului posterior pe niveluri
    v,f=ia(I[f'cornu-posterius-medullae-spinalis-{sd}'])[:2];p=np.asarray(v,float)[:,[0,2,1]];f=np.asarray(f);o=[]
    for y in np.arange(1108.,1558.,3.):
        q=p[np.abs(p[:,2]-y)<4];l=q[:,:2].min(0)-.5;n=np.ceil((q[:,:2].max(0)+.5-l)/.04).astype(int);m=taietura(p,f,2,0,1,y,n[0],n[1],l[0],l[1],.04)
        if m is None or m.sum()<20: continue
        j,i=np.nonzero(m);x,z=l[0]+i*.04,l[1]+j*.04;w=z<np.quantile(z,.06);o.append((y,x.mean(),z.mean(),x[w].mean(),z[w].mean(),z.min(),np.sqrt(m.sum()*.0016/np.pi)))
    o=np.array(o);o[:,1:]=gf(o[:,1:],(1.5,0));return o
CN={sd:corn(sd) for sd in 'sd'}
for sd in 'sd':
    c=CN[sd];y=np.arange(1111.,1530.,3.);g=lambda k:np.interp(y,c[:,0],c[:,k]);r=.42*g(6);r*=np.clip((y-1108)/10,.4,1);pune(f'nucleus-proprius-{sd}',*tub(np.c_[g(1)+.2*(g(3)-g(1)),y,g(2)+.2*(g(4)-g(2))],r*.9,r*1.15,12))
for b in('nucleus-intermediomedialis',):
    for sd in 'sd':
        v,f=ia(I[f'{b}-{sd}'])[:2];v=np.asarray(v,float).copy();yk=1113.;k=v[:,1]<yk;a=ax(v[:,1]);w=np.interp(v[:,1],Y,RX);o=v-a;s=v[:,1]<1165;fc=np.where(s,np.clip(w/3.6,.05,1),1);v=a+o*fc[:,None];j=(np.abs(v[:,1]-yk)<4)&~k;v[k]=np.array([v[j].mean(0)[0],yk-2,v[j].mean(0)[2]]);pune(f'{b}-{sd}',v,f)
for sd,sg in(('s',1),('d',-1)):
    v,f=ia(I[f'tractus-posterolateralis-{sd}'])[:2];v=np.asarray(v,float);yc=1226.;q=v[np.abs(v[:,1]-yc)<4];c0=q.mean(0);v=v.copy();k=v[:,1]<yc;v[k]=[c0[0],yc-3,c0[2]] # partea veche ramane deasupra lui T12
    c=CN[sd];y=np.arange(1118.,yc+4,2.5);g=lambda k:np.interp(y,c[:,0],c[:,k]);u=np.clip((y-1212)/14,0,1);r=.52*g(6);r*=np.clip((y-1115)/9,.4,1);d=np.c_[g(3)-g(1),g(4)-g(2)];d/=np.linalg.norm(d,axis=1,keepdims=True);X_=g(3)+d[:,0]*r*.75;Z_=g(5)-r*.55;aa=ax(y);C_=np.c_[X_*(1-u)+(c0[0])*u,y,Z_*(1-u)+(c0[2]-ax(yc)[2]+aa[:,2])*u];w,g_=tub(C_,r*.8,r*1.1,12);pune(f'tractus-posterolateralis-{sd}',np.r_[v,w],np.r_[np.asarray(f,np.int64),g_[:,::-1]+len(v)])
# sacul dural pana la S2
v,f=ia(I['dura-mater-spinalis'])[:2];v=np.asarray(v,float).copy();yy=np.array([1160,1140,1124,1108,1092,1076,1060,1044,1028,1012,996,980,964,948,938.]);zf=np.array([-37,-31.6,-27,-22.8,-20.2,-18.2,-16.6,-16.8,-18.2,-20.8,-25.2,-30.2,-35.5,-43.4,-52.5]);rx=np.array([7.8,7.9,8,8.1,8.2,8.2,8.1,8.,7.8,7.4,6.8,5.8,4.6,2.9,.5]);rz=np.array([5.2,5.4,5.6,5.8,6,6,6,5.9,5.7,5.4,5.,4.4,3.6,2.4,.4])
zc=zf-1.3-rz-np.array([0,0,0,0,0,0,0,0,0,0,0,.2,.6,1.,1.6]);F_=lambda a:PchipInterpolator(yy[::-1],a[::-1])
yo=np.arange(1056,1161,4.);st=[]
for y in yo:
    q=v[np.abs(v[:,1]-y)<3.5];m=np.abs(q[:,0])<9;q=q[m] if m.sum()>6 else q;st.append([np.median(q[:,2]) if len(q) else np.nan,np.quantile(np.abs(q[:,0]),.9) if len(q) else np.nan,np.ptp(np.quantile(q[:,2],[.05,.95]))/2 if len(q) else np.nan])
st=np.array(st);ok=~np.isnan(st[:,0]);co=lambda c,y:np.interp(y,yo[ok],gf(st[ok,c],1.))
k=v[:,1]<1160;y0=v[k,1];t=np.clip((1160-y0)/(1160-1054.7),0,1);y1=1160-(1160-938.5)*np.where(t<.3,t*.55,.165+(t-.3)*(1-.165)/.7);u=np.clip((1160-y0)/18,0,1);u=u*u*(3-2*u)
zo,ro,ho=co(0,y0),np.maximum(co(1,y0),.35),np.maximum(co(2,y0),.35);o=np.c_[v[k,0]/ro,(v[k,2]-zo)/ho];nm=np.linalg.norm(o,axis=1);man=nm>1.35 # mansoanele radacinilor raman la locul lor
nx=o/np.maximum(nm,1e-6)[:,None];w=np.c_[nx[:,0]*F_(rx)(y1),y1,F_(zc)(y1)+nx[:,1]*F_(rz)(y1)];o_=v[k].copy();w=np.where(man[:,None]&(y0>1120)[:,None],o_,w);v[k]=o_*(1-u[:,None])+w*u[:,None];pune('dura-mater-spinalis',v,f)
pickle.dump(R,open(W+'out/rep_zx_maduva.pkl','wb'))
