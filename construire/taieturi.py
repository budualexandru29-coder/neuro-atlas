# Fetele de taietura: ce se vede cand o arie a scoartei, un lobul al cerebelului sau o parte a trunchiului este scoasa ori izolata.
# Volumul inchis de suprafata este impartit in bucati (aria = scoarta + un strat de substanta alba de sub ea; restul = miezul), iar granita dintre doua bucati devine o suprafata.
# Fiecare varf poarta distanta pana la limita dintre substanta cenusie si cea alba, masurata pe creierul scanat, ca taietura sa arate panglica de scoarta. -> out/tai_<x>.npz ; ultimul pas, `scrie`, face data/taieturi-*.bin si taieturi.json
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.path.insert(0,'/tmp')
_a=sys.argv[:];sys.argv=['x','nimic']
from common import *
from hd_scrie import taietura
import json,gzip,edt as edt_,time,fast_simplification as fs
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc,label
from scipy.spatial import cKDTree
sys.argv=_a
from citire import S,ia
X=W+'ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
ID={s['id']:i for i,s in enumerate(S)};E=lambda m,H=1.:edt_.edt(np.ascontiguousarray(m),parallel=1)*H
def umple(P,F,o,n,H):
    V=np.zeros(n[::-1],bool)
    for k in range(n[2]):
        z=o[2]+k*H
        if P[:,2].min()<=z<=P[:,2].max():
            m=taietura(P,F,2,0,1,z,n[0],n[1],o[0],o[1],H)
            if m is not None: V[k]=m
    return V
def grd(o,n,H,s=None): k,j,i=np.nonzero(s);return np.stack([i,j,k],1)*H+o
def et5(p): # eticheta sectiunilor (0,5 mm) in puncte MNI
    global _L
    if '_L' not in globals():
        D=W+'site/data/';q=json.load(open(D+'irm.json'));x,y,z=q['dim'];b=np.frombuffer(gzip.decompress(open('/home/user/neuro-atlas/data/etichete.bin','rb').read()),np.uint8);N=x*y*z;_L=((b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(z,y,x),np.array(q['org']))
    L,o=_L;i=np.clip(np.round((p-o)/.5).astype(int),0,np.array(L.shape[::-1])-1);return L[i[:,2],i[:,1],i[:,0]]
MU=[] # muchiile de margine ale pieselor
def bucati(ids): # suprafata finala, piesa cu piesa, in MNI
    V=[];Fc=[];L=[];B=[];k=0;MU.clear()
    for i in ids:
        P,f,*li=ia(S[i],True);P=ap(Ti,P);V.append(P);Fc.append(f+k);L.append(np.full(len(P),i));k+=len(P)
        e=np.sort(np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]],1);u,c=np.unique(e,axis=0,return_counts=True);b=np.zeros(len(P),bool);b[u[c==1].ravel()]=True;B.append(b);MU.append(u[c==1]+k-len(P))
    return np.concatenate(V),np.concatenate(Fc),np.concatenate(L),np.concatenate(B)
def netez(l,U,H,sig,viu): # hotare netede intre bucati, in interiorul volumului
    b=np.full(l.shape,-1.,np.float32);r=l.copy();u=np.unique(l[l>0])
    for k in u:
        m=l==k;q=[np.nonzero(m.any(tuple(a for a in range(3) if a!=d)))[0] for d in range(3)];s=tuple(slice(max(a[0]-6,0),a[-1]+7) for a in q);g=gf(m[s].astype(np.float32),sig/H,truncate=2.5);w=g>b[s];b[s]=np.where(w,g,b[s]);t=r[s];t[w]=k
    return np.where(U,np.where(viu,l,r),0)
def fete(l,o,H): # fetele dintre voxeli cu bucati diferite, ca patrulatere cu colturi pe retea
    n=np.array(l.shape[::-1])+1;Q=[];A=[];B=[]
    for d in range(3):
        a=[slice(None)]*3;b=[slice(None)]*3;a[d]=slice(0,-1);b[d]=slice(1,None);x,y=l[tuple(a)],l[tuple(b)];m=(x!=y)&(x>0)&(y>0);c=np.stack(np.nonzero(m),1);c[:,d]+=1
        u,v=[(1,2),(2,0),(0,1)][d];q=[]
        for du,dv in((0,0),(1,0),(1,1),(0,1)): w=c.copy();w[:,u]+=du;w[:,v]+=dv;q.append(w[:,2]+n[0]*(w[:,1]+n[1]*w[:,0]))
        Q.append(np.stack(q,1));A.append(x[m]);B.append(y[m])
    Q=np.concatenate(Q);A=np.concatenate(A).astype(int);B=np.concatenate(B).astype(int);u,i=np.unique(Q,return_inverse=True);i=i.reshape(-1,4);k,j,x=u//(n[0]*n[1]),u//n[0]%n[1],u%n[0];return np.stack([x,j,k],1)*H+o-H/2,i,A,B,np.stack([k,j,x],1)
def lucru(nume,ids,miez,inch,H,ad,o3=None,gm=None,adanc=None,tinta=200000,sig=1.,miez_min=300):
    """ids: piesele de suprafata; miez(p,i): numarul bucatii-miez pentru voxelii ramasi; inch: (v,f) suprafata inchisa; ad: grosimea bucatii (mm); adanc(p)->voxeli care raman ai miezului; gm(p)->distanta pana la limita alba (+ alba)"""
    V,F,L,B=bucati(ids);P,Fi=inch;o=P.min(0)-2*H;n=np.ceil((P.max(0)+2*H-o)/H).astype(int)+1;U=umple(P,Fi,o,n,H);say(nume,'grila',U.shape,int(U.sum()))
    T_=cKDTree(V);p=grd(o,n,H,U);d,j=T_.query(p,workers=1);say('distante');l=np.zeros(U.shape,np.int16);l[U]=L[j]+1;D=np.zeros(U.shape,np.float32);D[U]=d;k=np.zeros(U.shape,bool)
    lim=ad(L[j]) if callable(ad) else ad;w=d>lim
    if adanc is not None: w|=adanc(p,L[j],d)
    k[U]=w;k=(gf(k.astype(np.float32),sig/H)>.5)&U&(D>.45);c,q=label(k);z=np.bincount(c.ravel());k&=(z*H**3>miez_min)[c]
    l=netez(l,U,H,.9,D<.9);kp=grd(o,n,H,k);l[k]=miez(kp)+1
    for q_ in range(2): # insule desprinse la hotar: trec la vecin
        for a in np.unique(l[l>0]):
            c,m=label(l==a)
            if m<2: continue
            z=np.bincount(c.ravel());z[0]=0;mici=(z<max(.02*z.max(),60/H**3))&(z>0)
            if mici.any(): b=mici[c];r=l.copy();r[b]=0;ix=edt_.edt  # vecinul cel mai apropiat
            else: continue
            from scipy.ndimage import distance_transform_edt as dt
            s=np.nonzero(b);S_=tuple(slice(max(x.min()-8,0),x.max()+9) for x in s);ii=dt((r[S_]==0),return_distances=False,return_indices=True);l[S_]=np.where(b[S_],r[S_][tuple(ii)],l[S_])
    say('bucati',len(np.unique(l))-1)
    v,q,A_,B_,ijk=fete(l,o,H);N=len(v);R=np.array(l.shape);at=np.zeros(N,bool)
    for dz in(-1,0):
        for dy in(-1,0):
            for dx in(-1,0): c=np.clip(ijk+[dz,dy,dx],0,R-1);at|=l[c[:,0],c[:,1],c[:,2]]==0
    e=np.concatenate([q[:,[a,(a+1)%4]] for a in range(4)]);pr=np.tile(np.minimum(A_,B_)*4096+np.maximum(A_,B_),4);es=np.sort(e,1);key=es[:,0].astype(np.int64)*N+es[:,1];uk,ix,iv,ct=np.unique(key,return_index=True,return_inverse=True,return_counts=True)
    mn=np.full(len(uk),1<<60);np.minimum.at(mn,iv,pr);mx=np.zeros(len(uk),np.int64);np.maximum.at(mx,iv,pr);jn=(ct!=2)|(mn!=mx);ue=es[ix];hot=np.zeros(N,bool);hot[ue[jn].ravel()]=True
    adj=lambda e_:(lambda A:sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A)(sp.csr_matrix((np.ones(len(e_)*2),(np.r_[e_[:,0],e_[:,1]],np.r_[e_[:,1],e_[:,0]])),(N,N)))
    MA,MJ=adj(ue),adj(ue[jn])
    # varfurile de la suprafata se lipesc de hotarul dintre ariile vecine
    bi=np.flatnonzero(B);pb=np.round(V[bi],2);u,iv2=np.unique(pb,axis=0,return_inverse=True);iv2=iv2.ravel();O_={}
    for x,a in zip(iv2,L[bi]): O_.setdefault(int(x),set()).add(int(a))
    per={}
    for x,s_ in O_.items():
        s_=sorted(s_)
        for a in range(len(s_)):
            for b in range(a+1,len(s_)): per.setdefault((s_[a],s_[b]),[]).append(x)
    # linia hotarului, desime 0,15 mm: muchiile de margine ale caror capete apartin ambelor piese
    poz=np.full(len(V),-1);poz[bi]=iv2;mu=poz[np.concatenate(MU)];mu=np.unique(np.sort(mu[(mu>=0).all(1)],1),axis=0);O2=[O_[int(a)]&O_[int(b)] for a,b in mu];lin={}
    for (a,b),s_ in zip(mu,O2):
        s_=sorted(s_);m=max(int(np.linalg.norm(u[a]-u[b])/.15),1)
        for i in range(len(s_)):
            for j in range(i+1,len(s_)): lin.setdefault((s_[i],s_[j]),[]).append(u[a]+(u[b]-u[a])*np.linspace(0,1,m+1)[:,None])
    per={k_:cKDTree(np.concatenate(lin.get(k_,[])+[u[x]])) for k_,x in per.items()};lip=at.copy();tin=v.copy();dst=np.full(N,9.)
    vp=np.repeat(np.minimum(A_,B_)*4096+np.maximum(A_,B_),4);vq=q.ravel()
    for z in np.unique(vp):
        a,b=z//4096-1,z%4096-1;t=per.get((min(a,b),max(a,b)))
        i=np.unique(vq[vp==z]);i=i[at[i]]
        if t is None or not len(i): continue
        d_,j_=t.query(v[i],distance_upper_bound=2.2);g=np.isfinite(d_)&(d_<dst[i]);tin[i[g]]=t.data[j_[g]];dst[i[g]]=d_[g]
    # punctele se intind uniform de-a lungul hotarului: media vecinilor de pe margine, apoi iar pe linie
    pt=np.full(N,-1,np.int64)
    for z in np.unique(vp):
        i=np.unique(vq[vp==z]);i=i[at[i]&(pt[i]!=-2)];pt[i]=np.where(pt[i]==-1,z,-2)
    mg_=at[ue].all(1);MG=adj(ue[mg_]);r=at&(dst>8);d_,j_=T_.query(v[r]);tin[r]=np.where((d_<1.2)[:,None],V[j_],v[r]);simplu=at&(dst<8)&(pt>=0)
    for it in range(6):
        y=MG@tin
        for z in np.unique(pt[simplu]):
            a,b=z//4096-1,z%4096-1;t=per[(min(a,b),max(a,b))];i=np.flatnonzero(simplu&(pt==z));y_=.5*tin[i]+.5*y[i];d_,j_=t.query(y_);g=d_<1.5;tin[i[g]]=t.data[j_[g]]
    r=at&(dst>8);d_,j_=T_.query(v[r]);tin[r]=np.where((d_<1.2)[:,None],V[j_],v[r]);say('lipite',int((dst<8).sum()),'din',int(at.sum()))
    x=v.copy();x[at]=tin[at]
    for it in range(24):
        y=np.where(hot[:,None],MJ@x,MA@x);y=x+(.6 if it%2==0 else -.55 if it<16 else .5)*(y-x);y[at]=tin[at];m=y-v;s_=np.linalg.norm(m,axis=1,keepdims=True);far=np.minimum(1,1.3*H/np.maximum(s_,1e-6));x=np.where(at[:,None],tin,v+m*far)
    sw=A_>B_;q[sw]=q[sw][:,::-1];A_,B_=np.minimum(A_,B_),np.maximum(A_,B_);f=np.r_[q[:,[0,1,2]],q[:,[0,2,3]]];pr=np.tile(A_*4096+B_,2);cen=x[f].mean(1);say('retea',len(f))
    # simplificare: fiecare pereche separat, cu marginea pastrata
    Vo=[];Fo=[];Pa=[];k0=0;tot=len(f)
    for z in np.unique(pr):
        g=f[pr==z]
        uu,i=np.unique(g,return_inverse=True);g=i.reshape(-1,3).astype(np.int32);y=x[uu].astype(np.float32)
        ar=np.linalg.norm(np.cross(y[g[:,1]]-y[g[:,0]],y[g[:,2]]-y[g[:,0]]),axis=1);g=g[ar>1e-5]
        if len(g)<4: continue
        tg=min(max(int(len(g)*tinta/tot),8),len(g)-2)
        for ag in(3,5,7,8.5):
            if len(g)>30 and len(g)>1.1*tg: y,g=fs.simplify(y,g,target_count=tg,agg=ag)
        if not len(g): continue
        uu,i=np.unique(g,return_inverse=True);y=y[uu];g=i.reshape(-1,3);Vo.append(y);Fo.append(g+k0);Pa.append((z//4096-1,z%4096-1,len(g)));k0+=len(y)
    Vo=np.concatenate(Vo).astype(float);Fo=np.concatenate(Fo);at_=np.clip(gm(Vo),-3,3);say(nume,'gata',len(Vo),len(Fo),'perechi',len(Pa));np.savez(W+f'out/tai_{nume}.npz',v=mni(Vo),f=Fo,q=at_,p=np.array(Pa))
def camp(m,H,o): # distanta cu semn, netezita, dintr-o masca; + inauntru
    s=gf((E(m,H)-E(~m,H)).astype(np.float32),.6/H);return lambda p:mc(s,((p-o)/H)[:,::-1].T,order=1,mode='nearest')
G=np.array(['']+[s['g'] for s in S]);NM=np.array(['']+[s['id'] for s in S])
def median(x): # fata mediana a emisferei (corpul calos, diencefalul, hipocampul taiate pe linia mediana), din aceeasi suprafata ca scoarta, impartita pe structuri
    h={'s':'L','d':'R'}[x];z=np.load(X+f'lab_{h}.npz',allow_pickle=True);nm=list(z['names']);P=np.load(X+f'pial_{h}.npz');v,f,n=P['v'].astype(float),P['f'].astype(np.int64),P['n'].astype(float);m=np.isin(z['lab'],[nm.index(a) for a in('Medial_wall','Unknown') if a in nm]);t=f[m[f].any(1)]
    for _ in range(6): # triunghiurile mari ale taieturii plane se impart, ca limita dintre structuri sa iasa neteda
        i3=np.arange(3);le=np.linalg.norm(v[t]-v[t[:,[1,2,0]]],axis=2);k=le.argmax(1);r=np.flatnonzero(le.max(1)>.95)
        if not len(r): break
        a=t[r,k[r]];b=t[r,(k[r]+1)%3];c=t[r,(k[r]+2)%3];key=np.minimum(a,b)*(1<<32)+np.maximum(a,b);u,ix,iv=np.unique(key,return_index=True,return_inverse=True)
        # o muchie se taie in ambele triunghiuri doar daca este cea mai lunga in amandoua; altfel ramane un punct pe muchie, fara gol vizibil
        mid=len(v)+iv;v=np.r_[v,(v[a[ix]]+v[b[ix]])/2];n=np.r_[n,(n[a[ix]]+n[b[ix]])/2];t2=t[np.setdiff1d(np.arange(len(t)),r)];t=np.r_[t2,np.c_[a,mid,c],np.c_[mid,b,c]]
    uu,t=np.unique(t,return_inverse=True);t=t.reshape(-1,3);v=v[uu];n=n[uu];n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
    alt={'s':'-d','d':'-s'}[x];bun=np.array([i>0 and not i_.endswith(alt) and s_[:2]!='cx' and s_ not in('me','vn','ar','nc','cbl','ve','ms') and not i_.startswith(('septum','plexus')) for i,(s_,i_) in enumerate(zip(G,NM))]);et5(v[:1]);Lv,oL=_L
    lo=np.maximum(np.floor((v.min(0)-6-oL)/.5).astype(int),0);hi=np.ceil((v.max(0)+6-oL)/.5).astype(int);C=Lv[lo[2]:hi[2],lo[1]:hi[1],lo[0]:hi[0]];from scipy.ndimage import distance_transform_edt as dt
    ix=dt(~bun[C],return_distances=False,return_indices=True);Cn=C[tuple(ix)];p=v-n*.9;i=np.clip(np.round((p-oL)/.5).astype(int)-lo,0,np.array(C.shape[::-1])-1);e=Cn[i[:,2],i[:,1],i[:,0]].astype(int)
    vl=[k for k,b in enumerate(NM) if b.startswith('ventriculus-lateralis')];sep=np.isin(et5(v-n*1.),vl)|np.isin(et5(v-n*2.2),vl);sep&=(np.abs(v[:,0])<5)&(v[:,2]>0)&(v[:,1]>-22);SP=int(np.flatnonzero(NM=='septum-pellucidum')[0]);e[sep]=SP
    cor=ID['substantia-alba-hemispherii-cerebri-'+x]+1
    W_=np.array(['T' if a=='th' else 'H' if a=='hy' else 'P' if a=='hp' else 'A' if a=='am' else 'B' if a=='bs' or a=='bn' else 'S' if b.startswith('septum') else 'C' if b.startswith('corpus-callosum') else 'F' if b.startswith(('fornix','fibrae-fornicis')) else 'W' if a in('wm','wc','wa','wp','','so') else 'X'+b for a,b in zip(G,NM)]);u,w=np.unique(W_[e],return_inverse=True)
    ed_=np.unique(np.sort(np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]],1),axis=0);N=len(v);A=sp.csr_matrix((np.ones(len(ed_)*2),(np.r_[ed_[:,0],ed_[:,1]],np.r_[ed_[:,1],ed_[:,0]])),(N,N));A=sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
    O=np.eye(len(u))[w]
    for _ in range(8): O=.4*O+.6*(A@O)
    w=O.argmax(1);al=np.isin(u,['W','C','F']);se=u=='S';y=O[:,al].sum(1)+.5*O[:,se].sum(1);ad=np.clip((y-.5)*4,-1.5,1.5);tw=O[t].sum(1).argmax(1);V=[];Fo=[];Q=[];K=[];Pa=[];k0=0
    for a in range(len(u)):
        g=t[tw==a]
        if len(g)<30: continue
        q=e[W_[e]==u[a]];i=cor if u[a]=='W' else np.bincount(q).argmax();uu,q=np.unique(g,return_inverse=True);V.append(v[uu]);Fo.append(q.reshape(-1,3)+k0);k0+=len(uu);K.append(np.zeros(len(uu),int));Pa.append((cor-1,i-1,len(g),int(al[a] or se[a])));Q.append(ad[uu]);print(x,u[a],NM[i],len(g))
    return mni(np.concatenate(V)),np.concatenate(Fo),np.concatenate(Q),np.concatenate(K),Pa
def segmente(): # capetele segmentelor medulare: discuri cu substanta cenusie in H, din coarnele modelului
    from scipy.spatial import Delaunay
    from skimage.measure import points_in_poly
    I=[i for i,s in enumerate(S) if s['g']=='ms'];L=[];M=[ia(s) for s in S if s['g']=='mg' and not s['id'].startswith('nucleus')];of=np.cumsum([0]+[len(a[0]) for a in M])[:-1];Vm=np.concatenate([a[0] for a in M]);Fm=np.concatenate([a[1]+q for a,q in zip(M,of)])
    def gri(c,vt,y,h): # coarnele taiate de planul discului: distanta cu semn pana la conturul lor
        q=(Vm-c)@vt.T;r=8.;H=.08;n=int(2*r/H);m=np.zeros((n,n),bool);z=np.abs(q[Fm][:,:,2]).min(1)<12
        for a,o in zip(M,of):
            f=a[1]+o;w=taietura(q,f,2,0,1,1e-4,n,n,-r,-r,H)
            if w is not None: m|=w
        m=E(E(~m)<=2)>2 if m.any() else m;d=gf((E(~m,H)-E(m,H)).astype(np.float32),1.2);return mc(d,((y+r)/H).T[::-1],order=1)
    for i in I:
        P,f=ia(S[i]);u,iv=np.unique(np.round(P,3),axis=0,return_inverse=True);g=iv.ravel()[f];e=np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);q,c=np.unique(e,axis=0,return_counts=True);b=q[c==1];n=len(u);k,l=connected_components(sp.csr_matrix((np.ones(len(b)),(b[:,0],b[:,1])),(n,n)),directed=False)
        for a in np.unique(l[b[:,0]]): r=np.unique(b[l[b[:,0]]==a]);L.append((i,u[r],u[r].mean(0)))
    L.sort(key=lambda a:-a[2][1]);V=[];F=[];Q=[];Pa=[];k0=0;fol=set()
    for a in range(len(L)):
        if a in fol: continue
        i,R_,c=L[a];b=next((x for x in range(a+1,len(L)) if x not in fol and np.linalg.norm(L[x][2]-c)<1.5 and L[x][0]!=i),None);j=None if b is None else L[b][0];fol|={a,b}
        if j is None and a==0: j=ID['medulla-oblongata']
        _,_,vt=np.linalg.svd(R_-c);x=(R_-c)@vt[:2].T;o=np.argsort(np.arctan2(x[:,1],x[:,0]));x=x[o];m=np.abs(x).max()+.4;gx=np.stack(np.meshgrid(np.arange(-m,m,.32),np.arange(-m,m,.32)),-1).reshape(-1,2);gx=gx[points_in_poly(gx,x*.97)];y=np.r_[x,gx];h=np.zeros((len(y),1));h[:len(x),0]=((R_[o]-c)@vt[2]);p=c+y@vt[:2]+h*vt[2]
        t=Delaunay(y).simplices;sd=gri(c,vt,y,h);V.append(p);F.append(t+k0);k0+=len(p);Q.append(np.clip(sd,-2.9,2.9));Pa.append((i,-1 if j is None else j,len(t)))
    print('ms',len(Pa),[ (S[a]['id'][-3:],b if b<0 else S[b]['id'][-3:]) for a,b,_ in Pa][:4]);np.savez(W+'out/tai_ms.npz',v=np.concatenate(V),f=np.concatenate(F),q=np.concatenate(Q),p=np.array(Pa))
if __name__=='__main__':
    x=sys.argv[1]
    if x=='ms': segmente()
    elif x=='scrie': # aceeasi codare ca in pack.py: diferente intre varfuri ordonate, octetii pe planuri
        sp_=lambda a,b:np.asarray(a,dtype='<u%d'%b).ravel().view(np.uint8).reshape(-1,b).T.tobytes();zz=lambda a:((a<<1)^(a>>63)).astype(np.uint64);J={}
        def morton(q):
            q=q.astype(np.uint64)>>np.uint64(6);k=np.zeros(len(q),np.uint64)
            for b in range(10):
                for c in range(3): k|=((q[:,c]>>np.uint64(b))&np.uint64(1))<<np.uint64(3*b+c)
            return np.argsort(k,kind='stable')
        for n in('s','d','cbl','bs','ms'):
            z=dict(np.load(W+f'out/tai_{n}.npz'));v,f,p,qv=z['v'],z['f'],[tuple(a) for a in z['p']],z['q'];cv=np.zeros(len(v),int)
            if n in 'sd': a=median(n);f=np.r_[f,a[1]+len(v)];v=np.r_[v,a[0]];qv=np.r_[qv,a[2]];cv=np.r_[cv,a[3]];p+=a[4]
            CV=[];lo=v.min(0);ex=v.max(0)-lo;q=np.round((v-lo)/ex*65535).astype(np.int64);B=bytearray();i=0;P=[];kq=0;Q=[];A=[];T3=[]
            for a,b,m,*al in p: # fiecare pereche are varfurile si triunghiurile ei
                g=f[i:i+m];i+=m;u=np.arange(g.min(),g.max()+1);o=morton(q[u]);rk=np.empty(len(o),int);rk[o]=np.arange(len(o));g=rk[g-u[0]];Q.append(q[u][o]);A.append(qv[u][o]);CV.append(cv[u][o]);k=g.argmin(1);g=np.take_along_axis(g,(k[:,None]+np.arange(3))%3,1);T3.append(g[np.lexsort((g[:,1],g[:,0]))]+kq);kq+=len(u);P.append([S[a]['id'],S[b]['id'] if b>=0 else '',int(m)]+[int(q) for q in al])
            q=np.concatenate(Q);a=np.round((np.concatenate(A)+3)/6*255).astype(np.int64);g=np.concatenate(T3);d=np.diff(q,axis=0,prepend=0);d=((d+32768)%65536)-32768
            for c in range(3): B+=sp_(zz(d[:,c])&np.uint64(65535),2)
            B+=(np.diff(a,prepend=0)&255).astype(np.uint8).tobytes();B+=(np.diff(np.concatenate(CV),prepend=0)&255).astype(np.uint8).tobytes();B+=sp_(zz(np.diff(g[:,0],prepend=0)),4)+sp_(zz(g[:,1]-g[:,0]),4)+sp_(zz(g[:,2]-g[:,0]),4)
            y=gzip.compress(bytes(B),9,mtime=0);open(W+f'site/data/taieturi-{n}.bin','wb').write(y);J[n]=dict(nv=len(q),nt=len(g),b=[round(float(x),2) for x in np.r_[lo,ex]],m=len(y),p=P);print(n,len(q),len(g),len(y))
        json.dump(J,open(W+'site/data/taieturi.json','w'),separators=(',',':'))
    elif x in 'sd':
        h={'s':'L','d':'R'}[x];z=np.load(X+f'pial_{h}.npz');C=np.load(X+'crop.npy');B4=np.load(X+'A400.npy');o4=B4[:3,3]+.4*C[::-1,0];ids=[i for i,s in enumerate(S) if s['g'][:2]=='cx' and s['s']==x]
        P=z['v'].astype(float);i0=np.maximum(((P[:,0].min()-3-o4[0])/.4).astype(int),0);i1=int((P[:,0].max()+3-o4[0])/.4)+1;wm=np.array(np.load(X+'wm.npy',mmap_mode='r')[:,:,i0:i1]).copy()
        # substanta cenusie profunda ramane cenusie si pe taietura
        k,j,i=np.nonzero(wm);p=np.stack([i+i0,j,k],1)*.4+o4;e=et5(p);wm[k,j,i]=~np.isin(G[e],['bg','th','hp','am','di','hy','bn']);g=camp(wm,.4,o4+[i0*.4,0,0]);del p,e,i,j,k;say('alba')
        bun=np.array([a[:2]=='cx' or b.startswith('substantia-alba') or b.startswith(('capsula-extrema','stratum','fasciculus','centrum','forceps','corona','cingulum')) or a=='' for a,b in zip(G,NM)])
        lucru(x,ids,lambda p:ID['substantia-alba-hemispherii-cerebri-'+x],(P,z['f'].astype(np.int64)),.6,5.5,gm=g,adanc=lambda p,l,d:~bun[et5(p)]&(d>1.6))
    elif x=='cbl':
        z=np.load(X+'cbl3.npz');ids=[i for i,s in enumerate(S) if s['g']=='cbl'];P=z['v'].astype(float);H=.4;o=P.min(0)-2;n=np.ceil((P.max(0)+2-o)/H).astype(int)+1
        pw,fw=ia(S[ID['corpus-medullare-cerebelli-arbor-vitae']]);w=umple(ap(Ti,pw),fw,o,n,H)
        for i,s in enumerate(S):
            if s['g']=='cbn': a,b=ia(s);w&=~umple(ap(Ti,a),b,o,n,H)
        cb=ID['corpus-medullare-cerebelli-arbor-vitae'];lucru('cbl',ids,lambda p:cb,(P,z['f'].astype(np.int64)),.5,7.5,gm=camp(w,H,o),tinta=160000,sig=1.2,miez_min=1500)
    elif x=='bs':
        ids=[i for i,s in enumerate(S) if s['g']=='bs'];V,F,L,B=bucati(ids);mari=[ID[a] for a in('mesencephalon','pons','medulla-oblongata')];mici=[i for i in ids if i not in mari];k=np.isin(L,mari);T3=cKDTree(V[k]);l3=L[k]
        # hotarele mezencefal/punte/bulb: plane prin marginile comune ale pieselor
        cen=[];
        for a,b in((0,1),(1,2)):
            pa,pb=[np.round(V[(L==mari[i])&B],2) for i in(a,b)];c=np.array(list(set(map(tuple,pa))&set(map(tuple,pb))));m=c.mean(0);_,_,vt=np.linalg.svd(c-m);w=vt[2];w=w*np.sign(w[2]);cen.append((m,w));print('plan',m,w,np.abs((c-m)@w).max())
        def mz(p):
            r=np.full(len(p),mari[1]);r[(p-cen[0][0])@cen[0][1]>0]=mari[0];r[(p-cen[1][0])@cen[1][1]<0]=mari[2];return r
        gr=[ia(s) for s in S if s['g'] in('bn','cn')];P=V;o=P.min(0)-2;H=.4;n=np.ceil((P.max(0)+2-o)/H).astype(int)+1;w=np.ones(n[::-1],bool)
        for a,b in gr: w&=~umple(ap(Ti,a),b,o,n,H)
        lucru('bs',ids,mz,(V,F),.4,lambda l:np.where(np.isin(l,mici),4.,.5),gm=camp(w,H,o),tinta=60000,sig=.5,miez_min=30)
