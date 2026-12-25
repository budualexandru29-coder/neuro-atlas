# Maduva cu relief: contururile sectiunilor (m_sect) devin suprafata 3D, cu fisura mediana anterioara, santurile si benzile fine ale cordoanelor -> out/rel_ms.pkl; aceleasi santuri intra si in maduva-sectiuni.json
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from taieturi import *
from ex_cx import split
from rep_v import ax_
from skimage.measure import approximate_polygon
import shutil
J=W+'site/data/maduva-sectiuni.json'
if not os.path.exists(X+'sectiuni0.json'): shutil.copy(J,X+'sectiuni0.json')
R=json.load(open(X+'sectiuni0.json'));unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
NE,NF=66,9 # puncte pe jumatatea de contur si pe peretele fisurii
def res(P,n,w=None): t=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))];return np.stack([np.interp(np.linspace(0,t[-1],n),t,P[:,c]) for c in(0,1)],1)
K=[];M=[]
for r in R:
    c=np.array(r['c'],float).reshape(-1,2)/100;i=np.lexsort((c[:,1],c[:,0]>0.001))[0];c=np.roll(c,-i,0) # porneste din posterior, pe linia mediana
    if c[1,0]<c[-1,0]: c=np.r_[c[:1],c[1:][::-1]]
    j=np.argmax(np.where(c[:,0]<.35*c[:,0].max(),c[:,1]-.6*c[:,0],-99));K.append(np.r_[res(c[:j+1],NE),res(c[j:],NF+1)[1:]])
    w=c[:,0].max();k=w/6;L=r['t'].get('L');a=np.array(L[0]).reshape(-1,2)/100 if L else None;q=K[-1][:NE]
    if a is not None: pl=np.argmin(np.hypot(*(q-a.mean(0)).T))
    else: pl=np.argmin(np.abs(np.degrees(np.arctan2(q[:,0],-q[:,1]))-38))
    g,cu=r['t'].get('0'),r['t'].get('2');xi=np.nan
    if cu and g and r['n']<=14: g=np.array(g[0]).reshape(-1,2)/100;b=g[g[:,1]<g[:,1].min()+.35*k];xi=b[:,0].max()
    pi=np.argmin(np.where(np.arange(NE)<pl,np.abs(q[:,0]-xi),99)) if xi==xi else -1
    gz=np.array(r['gz'][0] or r['g']).reshape(-1,2)/100;tip=gz[np.argmax(gz[:,1]+.25*gz[:,0])];al=np.argmin(np.hypot(*(q-tip-[.25*k,.9*k]).T));M.append([k,pl,pi,al])
K=np.array(K);M=np.array(M);Y=np.array([r['y'] for r in R]);print(K.shape,Y[[0,-1]],M[::20].round(1))
K=gf(K,(1.2,.6,0),mode='nearest');K[:,0,0]=0;K[:,-1,0]=0;K[:,:,0]=np.maximum(K[:,:,0],0)
pl=gf(M[:,1],4);al=gf(M[:,3],4);pi=M[:,2].copy();ok=pi>0;pi[ok]=gf(pi[ok],3)
def nrm(q): # normala spre exterior, pe conturul inchis
    t=np.gradient(q,axis=-2);n=np.stack([t[...,1],-t[...,0]],-1);n=unit(n);n[...,0,:]=[0,-1];return n
def sapa(q,k,pl,pi,al,s=None):
    q=q.copy();n=nrm(q[...,:NE,:]);i=np.arange(NE);ds=np.linalg.norm(np.diff(q[...,:NE,:],axis=-2),axis=-1).mean(-1);g=lambda c,w:np.exp(-((i-c)*ds/w)**2)
    a=.42*g(0,.26*k)+.34*g(pl,.30*k)+(.26*g(pi,.24*k) if pi>0 else 0)+.13*g(al,.4*k);a=a*min(k*1.1,1.);q[:NE]-=n*a[:,None];q[0,0]=0;return q
E_=np.stack([sapa(q,k,a,b,c) for q,k,a,b,c in zip(K,M[:,0],pl,pi,al)])
# sectiunile primesc acelasi contur
for r,q in zip(R,E_):
    p=approximate_polygon(q,.012);r['c']=np.round(p*100).astype(int).ravel().tolist()
json.dump(R,open(J,'w'),separators=(',',':'))
# ---------- suprafata
o_=np.argsort(Y);YS=Y[o_];y=np.arange(YS[0],YS[-1]+.01,.85);f=np.interp(y,YS,np.arange(len(YS)));i0=np.clip(f.astype(int),0,len(YS)-2);t=(f-i0)[:,None,None];q=E_[o_];q=q[i0]*(1-t)+q[i0+1]*t;q0=K[o_];q0=q0[i0]*(1-t)+q0[i0+1]*t
r=np.random.default_rng(5);e=gf(r.standard_normal((len(y),NE+NF)),(14,2.5),mode='nearest');e/=e.std();am=gf(r.standard_normal((len(y),NE+NF)),(9,4),mode='nearest');am=np.clip(.6+.5*am/am.std(),0,1.4) # benzi longitudinale neregulate, ca fasciculele de sub pia
s=np.arange(NE)[None]*.21;k=q[:,:,0].max(1)/6;n=nrm(q[:,:NE]);q[:,:NE]+=n*(.028*k[:,None]*am[:,:NE]*np.sin(2*np.pi*(s/.62+.8*e[:,:NE])))[...,None];q[:,0,0]=0
con=np.clip((y-YS[0])/10,0,1)**.55;c0=q[:,:NE].mean(1,keepdims=True)*[0,1];q=(q-c0)*np.maximum(con,.09)[:,None,None]+c0 # conul medular
z,tg=ax_(y);full=np.concatenate([q,q[:,1:-1][:,::-1]*[-1,1]],1);P=np.stack([full[...,0],y[:,None]-tg[:,1:2]*full[...,1],z[:,None]+tg[:,0:1]*full[...,1]],-1);NR=P.shape[1]
# spre bulb: raza trece treptat in cea a trunchiului (campul rel2)
Q=np.load(X+'rel2.npz');D=Q['D'].astype(np.float32);oD=Q['o'];val=lambda p:mc(D,((ap(Ti,p)-oD)/.2).reshape(-1,3).T[::-1],order=1,mode='nearest').reshape(p.shape[:-1])
yb=1561.5;Pt=[P];last=P[-1]
if y[-1]<yb+1: h=np.arange(y[-1]+.85,yb+1.2,.85);P=np.concatenate([P,last[None]+np.stack([h*0,h-y[-1],h*0],1)[:,None]]);y=np.r_[y,h]
yy_=np.arange(1557,1565,1.);cm=[] # centrul bulbului in planurile de imbinare
for v in yy_:
    gx,gz=np.meshgrid(np.arange(-9,9.1,.3),np.arange(-60,0,.3));p=np.stack([gx,gx*0+v,gz],-1);m=val(p)>0;cm.append(gz[m].mean())
ker=np.polyfit(yy_,cm,1);say('centrul bulbului',np.round(cm,1),'axa',ax_(np.array([1560.]))[0])
for a in np.where(y>1532)[0]:
    u=np.clip((y[a]-1532)/(1557.5-1532),0,1);u=u*u*(3-2*u);c=P[a].mean(0)*[0,1,1];cb=np.array([0,y[a],np.polyval(ker,y[a])]);pp=P[a]-c;rr=np.linalg.norm(pp,axis=1);dr=pp/rr[:,None];sc=np.arange(2,13,.1);ch=np.array([0,max(y[a],1558.),np.polyval(ker,max(y[a],1558.))]);v=val(ch+dr[:,None]*sc[:,None]) # raza trunchiului pe fiecare directie
    rb=sc[np.argmax(v<0,1)]-.14;out=np.r_[np.arange(NE),np.arange(NR-NE+1,NR)];re=np.interp(np.arange(NR),np.sort(out),(rb/rr)[np.sort(out)],period=NR);re=np.where(np.isin(np.arange(NR),out),re,re[NE-1]);ob=dr*(rr*re)[:,None]
    P[a]=(c*(1-u)+cb*u)+pp*(1-u)+ob*u
P=gf(P,(1.,0,0),mode='nearest');m=len(P);v=np.r_[P.reshape(-1,3),[P[0].mean(0)-[0,1,0],P[-1].mean(0)]]
i=np.arange(m-1)[:,None]*NR;j=np.arange(NR)[None];j2=(j+1)%NR;F=np.r_[np.stack([i+j,i+j2,i+NR+j2],-1).reshape(-1,3),np.stack([i+j,i+NR+j2,i+NR+j],-1).reshape(-1,3),np.c_[np.full(NR,m*NR),j2[0],j[0]],np.c_[np.full(NR,m*NR+1),(m-1)*NR+j[0],(m-1)*NR+j2[0]]]
if np.einsum('ij,ij->i',v[F[:,0]],np.cross(v[F[:,1]],v[F[:,2]])).sum()<0: F=F[:,::-1]
c=np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]);nn=np.zeros_like(v);[np.add.at(nn,F[:,a],c) for a in range(3)];nn=unit(nn)
# umbra din santuri: adancimea fata de conturul neted
pos=np.r_[np.arange(NE+NF),np.arange(NE+NF-2,0,-1)];dep=np.linalg.norm(E_[:, :NE]-K[:, :NE],axis=2)[o_];dep=dep[np.clip(np.round(np.interp(y,YS,np.arange(len(YS)))).astype(int),0,len(YS)-1)];ao=np.ones((m,NE+NF));ao[:,:NE]=1-np.clip(dep/.42,0,1)*.42;ao[:,NE:]=np.linspace(.6,.12,NF);ao[:,NE-3:NE]=[.95,.86,.74]
ao=np.r_[ao[:,pos].ravel(),.6,.6]
# segmentele: aceleasi hotare ca in rep_m
L_=pickle.load(open(W+'out/rep_m.pkl','rb'));ks=list(L_);hot=np.array([L_[k]['v'][:,1].min() for k in ks]);Yv=np.r_[np.repeat(y,NR),y[0],y[-1]]
lo=np.r_[[(L_[ks[a]]['v'][:,1].min()+L_[ks[a+1]]['v'][:,1].max())/2 for a in range(29)],-1e4];hi=np.r_[1e4,lo[:-1]];Sc=np.stack([np.minimum(Yv-lo[a],hi[a]-Yv) for a in range(30)],1).astype(np.float32);V2,F2,L2=split(v,F,np.c_[nn,ao],Sc,Sc.argmax(1));out={}
for a,k in enumerate(ks): u,ix=np.unique(F2[L2==a],return_inverse=True);out[k]=dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]),ao=np.clip(V2[u,6],.05,1))
pickle.dump(out,open(W+'out/rel_ms.pkl','wb'));say('maduva',len(F),{k[0][-2:]:len(x['f']) for k,x in list(out.items())[::6]})
pickle.dump(dict(y=y,P=P,NE=NE,NF=NF,pl=np.interp(y,YS,pl[o_]),al=np.interp(y,YS,al[o_])),open(X+'rel4.pkl','wb'))
