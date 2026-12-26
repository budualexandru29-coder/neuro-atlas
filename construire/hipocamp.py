# Hipocampul si amigdala din contururile trasate pe scanarea la 0,2 mm (contururi.py: HP, AM): etichete pe felii, interpolate pe y prin campuri de distanta,
# apoi impartite neted cu neted.parti (contur neted, granite netede, linii intre campuri) -> out/tras_hp.pkl, out/rep_zw_hipocamp.pkl
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/' # datele de dinaintea acestei corecturi (commit 8c6e806)
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');CARE=sys.argv[1:] or ['s','d'];sys.argv=['x','nimic']
import numpy as np,json,re
import neted as N
from neted import *
from PIL import Image,ImageDraw
from scipy.interpolate import PchipInterpolator
from contururi import HP,AM
from tras import curba,nr
from common import *
h=N.h;Tm=lambda p:ap(T,p)
def masca(t,o,n,sub=3,cu=True):
    if not t: return np.zeros((n[1],n[0]),bool)
    p=np.array(nr(t),float);p=curba(p) if cu else p;im=Image.new('1',(n[0]*sub,n[1]*sub));ImageDraw.Draw(im).polygon([tuple(q) for q in ((p-o)/h*sub).tolist()],fill=1);return np.asarray(im).reshape(n[1],sub,n[0],sub).mean((1,3))>.5
def d2(m): return (edt_.edt(np.ascontiguousarray(m))-edt_.edt(np.ascontiguousarray(~m)))*h if m.any() else np.full(m.shape,-6.,np.float32)
def umfla(F,ys,Y,cap): # interpolare pe y; la capete campul scade ca forma sa se inchida rotund
    Y2=[Y[0]-cap[0]]+list(Y)+[Y[-1]+cap[1]];F2=np.concatenate([[F[0]-np.maximum(F[0].max(),0)*1.15-.25],F,[F[-1]-np.maximum(F[-1].max(),0)*1.15-.25]]);return PchipInterpolator(Y2,F2,axis=0)(np.clip(ys,Y2[0],Y2[-1])).astype(np.float32)
def aliniat(F,ys,Y,ca,ps,lo,n): # corpul hipocampului: intre felii forma aluneca odata cu marginea mediala si cea laterala (ps: cele doua puncte pe felie); in fata, unde apare uncusul, interpolarea simpla
    P=np.array(ps,float);yc=np.clip(ys,Y[0],Y[-1]);Q=PchipInterpolator(Y,P.reshape(len(Y),4))(yc).reshape(-1,2,2);L0=np.linalg.norm(P[:,1]-P[:,0],axis=1).mean();U,V=np.meshgrid(np.arange(-.5,1.5,h/L0),np.arange(-13,13,h))
    def cadru(p): e=p[1]-p[0];L_=np.linalg.norm(e);e=e/L_;return p[0],e,np.array([-e[1],e[0]]),L_
    C=[]
    for g,p in zip(F,P): a,e,m,L_=cadru(p);x=a[0]+U*L_*e[0]+V*m[0];z=a[1]+U*L_*e[1]+V*m[1];C.append(mc(g,[(z-lo[1])/h-.5,(x-lo[0])/h-.5],order=1,mode='nearest'))
    C=umfla(np.stack(C),ys,Y,ca) if ca else PchipInterpolator(Y,np.stack(C),axis=0)(yc).astype(np.float32);S_=umfla(F,ys,Y,ca) if ca else PchipInterpolator(Y,F,axis=0)(yc).astype(np.float32);X,Z=np.meshgrid(lo[0]+(np.arange(n[0])+.5)*h,lo[1]+(np.arange(n[1])+.5)*h);O=S_.copy()
    for j,y in enumerate(ys):
        w=np.clip((-18.5-y)/2.,0,1)
        if w<=0: continue
        a,e,m,L_=cadru(Q[j]);u=((X-a[0])*e[0]+(Z-a[1])*e[1])/L_;v=(X-a[0])*m[0]+(Z-a[1])*m[1];O[j]=(1-w)*S_[j]+w*mc(C[j],[(v+13)/h,(u+.5)*L0/h],order=1,mode='nearest')
    return O
NUME=['parasubiculum','presubiculum','subiculum','cornu-ammonis-regio-i','cornu-ammonis-regio-ii-et-iii','cornu-ammonis-regio-iv','gyrus-dentatus','area-transitionis-hippocampoamygdaloidea','cauda-hippocampi']
def hipocamp(sd):
    q=HP[sd];Y=sorted(q);al=np.concatenate([np.array(nr(v['o'])) for v in q.values()]);lo=al.min(0)-3;n=(np.ceil((al.max(0)+3-lo)/h)).astype(int);n+=n%2;X=lo[0]+(np.arange(n[0])+.5)*h;Z=lo[1]+(np.arange(n[1])+.5)*h;XX,ZZ=np.meshgrid(X,Z)
    O,L={},{}
    for y in Y:
        v=q[y];o=masca(v['o'],lo,n);O[y]=o
        if v.get('t'): continue
        l=np.full(o.shape,3);pa,pr,su=v['p'];g=masca(v['g'],lo,n);c=masca(v['c'],lo,n)
        if v['s']: # sub santul hipocampic
            s=np.array(nr(v['s']));s=s[np.argsort(s[:,0])];sub=(ZZ<np.interp(XX,s[:,0],s[:,1]))
        elif g.any(): # corpul: sub mijlocul girusului dintat
            i=np.nonzero(g);b=np.polyfit(X[i[1]],Z[i[0]],1);sub=ZZ<np.polyval(b,XX)-0;sub|=XX<X[i[1]].min()
        else: sub=np.zeros_like(o)
        l[sub&(XX<su)]=2;l[sub&(XX<pr)]=1;l[sub&(XX<pa)]=0
        if not v['s'] and g.any(): l[~sub&(XX<su)&(XX>X[np.nonzero(g)[1]].min())]=4 # fasia subtire de deasupra girusului dintat
        l[c&~(sub&(XX<su))]=4;l[g]=6
        if g.any(): e=edt_.edt(np.ascontiguousarray(g))*h;k=max(min(.85,.55*e.max()),.3);l[g&(e>k)]=5
        a=masca(v['a'],lo,n);l[a&~sub if v['s'] else a]=7;L[y]=l
    ys=np.arange(Y[0]-2,Y[-1]+2,h);ys=ys[:len(ys)//2*2];cap=(1.2,1.2)
    ps=[]
    for y in Y: p=curba(np.array(nr(q[y]['o']),float));ps.append((p[p[:,0].argmin()],p[p[:,0].argmax()]))
    ps=dict(zip(Y,ps));phi=aliniat(np.stack([d2(O[y]) for y in Y]),ys,Y,cap,[ps[y] for y in Y],lo,n);YL=sorted(L);G=[]
    for k in range(8): G.append(aliniat(np.stack([d2((L[y]==k)&O[y]) if ((L[y]==k)&O[y]).any() else np.full(O[y].shape,-3.) for y in YL]),ys,YL,None,[ps[y] for y in YL],lo,n))
    G=np.stack(G);l=G.argmax(0);l=np.where(ys[:,None,None]<-35.2,8,l) # coada, y < -35,2
    # grila neted: indici (z,y,x); aici (y,z,x)
    phi=phi.transpose(1,0,2);l=l.transpose(1,0,2);v0=(phi>0).sum();f=np.clip(phi,-6,6)
    for _ in range(2): f=gf(f,.6/h);f-=np.partition(f.ravel(),-v0)[-v0]
    q_,_=label(f>0);c=np.bincount(q_.ravel());c[0]=0;f[(q_>0)&(q_!=c.argmax())]=-.2;o3=np.array([lo[0]+h/2,ys[0],lo[1]+h/2]);return f,l,o3
def amigdala(sd,O3,sh): # conturul amigdalei pe grila data (z,y,x)
    q=AM[sd];Y=sorted(q);lo=O3[[0,2]]-h/2;n=(sh[2],sh[0]);ys=O3[1]+np.arange(sh[1])*h;f=umfla(np.stack([d2(masca(q[y],lo,n)) for y in Y]),ys,Y,(1.1,1.6)).transpose(1,0,2);v0=(f>0).sum();f=np.clip(f,-6,6)
    for _ in range(2): f=gf(f,.55/h);f-=np.partition(f.ravel(),-v0)[-v0]
    return f
def scoate(OUT,sg,sd): # in cadrul corpului
    R={}
    for k,r in OUT.items():
        v=np.asarray(r['v'],float).copy();nn=np.asarray(r['n'],float).copy();f=np.asarray(r['f'])
        if sg<0: v[:,0]*=-1;nn[:,0]*=-1;f=f[:,::-1]
        R[k]=dict(v=v,f=f,n=nn,vol=r['vol'],**({'d':r['d']} if 'd' in r else {}),**({'inch':(np.asarray(r['inch'][0])*([-1,1,1] if sg<0 else 1),np.asarray(r['inch'][1])[:,::-1] if sg<0 else np.asarray(r['inch'][1]))} if 'inch' in r else {}))
    return R
if __name__=='__main__':
    TOT={}
    for sd in CARE:
        phi,l,o=hipocamp(sd);nume=[a+'-'+sd for a in NUME];Mk=[(l==k)&(phi>0) for k in range(len(nume))];say(sd,phi.shape,{a:round(m.sum()*h**3) for a,m in zip(NUME,Mk)})
        O_,G,_,_=parti(nume,Mk,phi,.55,2,o,2);O_['hippocampus-'+sd]=intreg(phi,o);R=scoate(O_,-1 if sd=='s' else 1,sd);TOT.update(R)
        # amigdala: partile vechi, mutate in conturul nou
        q=np.concatenate([np.array(nr(p)) for p in AM[sd].values()]);oa=np.array([q[:,0].min()-4,min(AM[sd])-6,q[:,1].min()-4]);na=np.ceil((np.array([q[:,0].max()+4,max(AM[sd])+6,q[:,1].max()+4])-oa)/h).astype(int);na+=na%2
        pa=amigdala(sd,oa,(na[2],na[1],na[0]));ph=np.stack(np.meshgrid(*[np.arange(k)*h+oa[i] for i,k in enumerate(na)],indexing='ij'),-1)
        # hipocampul are intaietate
        idx=((ph-o)/h).reshape(-1,3)[:,::-1].T;hh=mc(phi,idx,order=1,cval=-6).reshape(na).transpose(2,1,0);pa=np.minimum(pa,-hh-.12)
        A=pickle.load(open(W+f'out/ad_{sd}.pkl','rb'));S={s['id']:s for s in json.load(open('/home/user/w/ex/atlas3/atlas.json'))['structuri']};na_=[i for i in S if S[i]['g']=='am' and i.endswith('-'+sd) and not i.startswith('corpus')]
        from citire import ia
        P_=[ap(Ti,np.asarray(ia(S[i])[0],float)) for i in na_];F_=[ia(S[i])[1] for i in na_];pc=np.concatenate(P_);sg=-1 if sd=='s' else 1
        # aseaza vechile parti dupa cutia conturului nou
        iv=np.argwhere(pa>0)[:,::-1]*h+oa;c0=(pc.min(0)+pc.max(0))/2;c0[0]*=sg;c1=(iv.min(0)+iv.max(0))/2;k_=np.ptp(iv,axis=0)/np.ptp(pc,axis=0);say('amigdala: mutare',(c1-c0).round(1),'scara',k_.round(2))
        Mk=[]
        for p,f in zip(P_,F_): p=p*[sg,1,1];Mk.append(umple((p-c0)*k_+c1,f if sg>0 else f[:,::-1],oa,na,h))
        # fara insule: fiecare nucleu pastreaza bucata lui mare, restul conturului trece la nucleul vecin
        Md=pa>0;L=np.argmin(np.stack([np.where(Md,E(~m),99.) if m.any() else np.full(Md.shape,99.) for m in Mk]),0);Mk2=[]
        for k in range(len(Mk)):
            m=(L==k)&Md;q_,nq=label(E(m)>.45);c=np.bincount(q_.ravel());c[0]=0;m2=(E(q_!=c.argmax())<=.6)&m if nq else m;Mk2.append(m2)
        O_,_,_,_=parti(na_,Mk2,pa,1.,5,oa,3);O_['corpus-amygdaloideum-'+sd]=intreg(pa,oa);TOT.update(scoate(O_,sg,sd))
    pickle.dump(TOT,open(W+'out/tras_hp.pkl','wb'));say({k:round(v['vol']) for k,v in TOT.items()})
