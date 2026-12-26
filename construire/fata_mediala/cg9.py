import sys;import numpy as np,pyfqmr
sys.path.insert(0,'/home/user/w/scripts/fata_mediala')
from scipy.ndimage import distance_transform_edt as edt,map_coordinates as mc,label,gaussian_filter as gf
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes
XX='/home/user/w/ex/';z=np.load('/home/user/w/ex/fm/cg_old.npz');o=z['o'];H=float(z['H']);Q=np.load('/home/user/w/ex/fm/cg_f.npz');NIV=2.8
def eu(F): e=np.unique(np.sort(np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]],1),axis=0);return len(np.unique(F))-len(e)+len(F)
def taie(V,F,c): # pastreaza partea cu c>0; varfurile noi stau pe c=0
    s=c>0;k=s[F].sum(1);keep=[F[k==3]];nv=[V];base=len(V);T=F[(k==1)|(k==2)];kk=k[(k==1)|(k==2)];one=np.where(kk==1,s[T].argmax(1),(~s[T]).argmax(1));I=np.arange(len(T));a,b,d=T[I,one],T[I,(one+1)%3],T[I,(one+2)%3]
    E=np.r_[np.sort(np.c_[a,b],1),np.sort(np.c_[a,d],1)];u,inv=np.unique(E,axis=0,return_inverse=True);inv=inv.ravel();t=np.clip(c[u[:,0]]/(c[u[:,0]]-c[u[:,1]]),.02,.98)[:,None];nv.append(V[u[:,0]]*(1-t)+V[u[:,1]]*t);ab,ad=inv[:len(T)]+base,inv[len(T):]+base
    m=kk==1;keep+= [np.c_[a,ab,ad][m],np.c_[ab,b,d][~m],np.c_[ab,d,ad][~m]];return np.concatenate(nv),np.concatenate(keep),(u,t)
def indeseste(V,F,w,L): # muchiile mai lungi de L ale triunghiurilor din w se taie la jumatate, de ambele parti
    for _ in range(4):
        E=np.sort(np.r_[F[w][:,[0,1]],F[w][:,[1,2]],F[w][:,[2,0]]],1);E=np.unique(E,axis=0);E=E[np.linalg.norm(V[E[:,0]]-V[E[:,1]],axis=1)>L]
        if not len(E): break
        n=len(V);K=E[:,0].astype(np.int64)*n+E[:,1];V=np.r_[V,(V[E[:,0]]+V[E[:,1]])/2]
        def mj(a,b): k=np.minimum(a,b).astype(np.int64)*n+np.maximum(a,b);i=np.searchsorted(K,k);i=np.minimum(i,len(K)-1);return np.where(K[i]==k,i+n,-1)
        m=np.stack([mj(F[:,0],F[:,1]),mj(F[:,1],F[:,2]),mj(F[:,2],F[:,0])],1);c=(m>=0).sum(1);out=[F[c==0]];ow=[w[c==0]]
        for r in range(3):
            q=np.roll(m,-r,1);G=np.roll(F,-r,1);s=(c==1)&(q[:,0]>=0);a,b,d=G[s].T;x=q[s,0];out+=[np.c_[a,x,d],np.c_[x,b,d]];ow+=[w[s]]*2
            s=(c==2)&(q[:,2]<0);a,b,d=G[s].T;x,y=q[s,0],q[s,1];out+=[np.c_[x,b,y],np.c_[a,x,y],np.c_[a,y,d]];ow+=[w[s]]*3
        s=c==3;a,b,d=F[s].T;x,y,z_=m[s].T;out+=[np.c_[a,x,z_],np.c_[x,b,y],np.c_[z_,y,d],np.c_[x,y,z_]];ow+=[w[s]]*4;F=np.concatenate(out);w=np.concatenate(ow)
    return V,F
def margini(F): # buclele de margine, in sensul triunghiurilor
    E=np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]];n=F.max()+1;k=E[:,0].astype(np.int64)*n+E[:,1];r=E[:,1].astype(np.int64)*n+E[:,0];b=E[~np.isin(k,r)];nx={}
    for x,y in b.tolist(): nx.setdefault(x,[]).append(y)
    L=[]
    while nx:
        s=next(iter(nx));l=[s]
        while True:
            q=nx.get(l[-1])
            if not q: break
            y=q.pop();
            if not q: del nx[l[-1]]
            if y==s: break
            l.append(y)
        L.append(l)
    return L
def fermoar(P,A,B): # A in sensul lui M, B in sensul lui N (invers); banda dintre ele
    B=B[::-1];pa,pb=P[A],P[B];j=int(np.linalg.norm(pb-pa[0],axis=1).argmin());B=B[j:]+B[:j];pb=P[B];na,nb=len(A),len(B);i=j=0;T=[]
    while i<na or j<nb:
        a,b=A[i%na],B[j%nb];a1,b1=A[(i+1)%na],B[(j+1)%nb];da=np.linalg.norm(P[a1]-P[b]) if i<na else 9e9;db=np.linalg.norm(P[b1]-P[a]) if j<nb else 9e9
        if da<=db: T.append((a1,a,b));i+=1
        else: T.append((a,b,b1));j+=1
    return T
def fa(h):
    fo,f,dif=Q['o'+h],Q['f'+h],Q['d'+h];l,n=label(dif);c=np.bincount(l.ravel())*H**3;c[0]=0;big=(c[l]>MIC)&(np.abs(o[0]+H*np.arange(dif.shape[2]))<XL)[None,None];
    for p,r in BILE.get(h,()): k_,j_,i_=np.ogrid[:dif.shape[0],:dif.shape[1],:dif.shape[2]];big=big|((k_*H+o[2]-p[2])**2+(j_*H+o[1]-p[1])**2+(i_*H+o[0]-p[0])**2<r*r)
    D=edt(~big,sampling=H);m=np.clip((2.4-D)/1.4,0,1);m=m*m*(3-2*m);g=fo+(f-fo)*m
    l,n=label(g>0);k=np.bincount(l.ravel());k[0]=0;g=np.where((g>0)&(l!=k.argmax())&(D<NIV+.6),-.2,g);l,n=label(g<=0);k=np.bincount(l.ravel());k[0]=0;atinge=np.zeros(n+1,bool)
    for s in(l[0],l[-1],l[:,0],l[:,-1],l[:,:,0],l[:,:,-1]): atinge[np.unique(s)]=True
    g=np.where((g<=0)&~atinge[l]&(D<NIV+.6),.2,g)
    P=np.load(XX+f'pial_{h}.npz') if not BK else np.load(f'/home/user/w/ex/fm/bk/pial_{h}.npz');V,F=P['v'].astype(float),P['f'].astype(np.int64);S=np.array(g.shape)
    C=lambda p:mc(D.astype(np.float32),((p-o)/H)[:,::-1].T,order=1,mode='constant',cval=99.)-NIV
    cv=C(V);w=(np.abs(cv[F]).min(1)<2.5)|((cv[F].min(1)<0)&(cv[F].max(1)>0));Vd,Fd=indeseste(V,F,w,.7);V1,F1,(u,t)=taie(Vd,Fd,C(Vd));v,fN,_,_=marching_cubes(g.astype(np.float32),0,gradient_direction='ascent');v=v[:,::-1]*H+o;fN=fN[:,::-1] if 1 else fN
    # orientare la fel ca plasa veche
    vol=lambda V,F:(np.cross(V[F[:,0]],V[F[:,1]])*V[F[:,2]]).sum()
    V2,F2,_=taie(v,fN.astype(np.int64),-C(v));u2,F2=np.unique(F2,return_inverse=True);F2=F2.reshape(-1,3);V2=V2[u2]
    # sensul: normala spre afara
    for nm,VV,FF in(('vechi',V,F),('nou',V2,F2)):
        k=np.random.default_rng(0).integers(0,len(FF),4000);cc=VV[FF[k]].mean(1);ok=((cc>o+1)&(cc<o+(S[::-1]-1)*H-1)).all(1);k,cc=k[ok],cc[ok];nn=np.cross(VV[FF[k,1]]-VV[FF[k,0]],VV[FF[k,2]]-VV[FF[k,0]]);nn/=np.linalg.norm(nn,axis=1,keepdims=True)+1e-12;G_=mc((g if nm=='nou' else fo).astype(np.float32),((cc+.3*nn-o)/H)[:,::-1].T,order=1);print(h,nm,'normala spre afara',round((G_<0).mean(),3),end=' ')
        if (G_<0).mean()<.5 and nm=='nou': F2=F2[:,::-1]
        if nm=='vechi': sens=(G_<0).mean()>.5
    if not sens: F2=F2[:,::-1]
    # numai bucatile care ating marginea
    import scipy.sparse as sp;from scipy.sparse.csgraph import connected_components as cc_
    E=np.r_[F2[:,[0,1]],F2[:,[1,2]]];nc,lb=cc_(sp.coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),(len(V2),)*2),directed=False);LN=margini(F2);cu=set(lb[l_[0]] for l_ in LN);print('\nbucati noi',[(int((lb==i).sum()),i in cu) for i in np.argsort(-np.bincount(lb))[:6]]);F2=F2[np.isin(lb[F2[:,0]],list(cu))]
    LM=margini(F1);print('bucle vechi',sorted(map(len,LM)),'noi',sorted(map(len,LN)),'euler nou',eu(F2),'euler vechi',eu(F),'fara petic',eu(F1))
    return V,F,V1,F1,(u,t),V2,F2,LM,LN,g,D
MIC=float(sys.argv[1]) if len(sys.argv)>1 else 30.;BK=True;XL=9.3;BILE={'R':[((.7,-5.,41.5),3.)]};LIMD=float(sys.argv[2]) if len(sys.argv)>2 else 1.2
def des(p): # linia franta, indesita
    q=np.roll(p,-1,0);return np.concatenate([a+(b-a)*np.linspace(0,1,max(int(np.linalg.norm(b-a)/.05),1),endpoint=False)[:,None] for a,b in zip(p,q)])
def coase(h):
    V,F,V1,F1,ut,V2,F2,LM,LN,g,D=fa(h)
    # rarirea plasei noi, cu marginea pastrata
    u,q=np.unique(F2,return_inverse=True);v2,f2=V2[u],q.reshape(-1,3).astype(np.int32);ar=lambda V,F:np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1).sum()/2
    s=pyfqmr.Simplify();s.setMesh(v2,f2);s.simplify_mesh(target_count=int(ar(v2,f2)/.26),aggressiveness=6,preserve_border=True,verbose=False);v2,f2,_=s.getMesh();f2=f2.astype(np.int64);LN=margini(f2);print(h,'petic mm2',round(ar(v2,f2)),'triunghiuri',len(f2),'bucle',sorted(map(len,LN)))
    nb=len(V1);P=np.r_[V1,v2];T=[F1,f2+nb];lib=set(range(len(LN)))
    for l in sorted(LM,key=len,reverse=True):
        best=None
        for k in lib:
            d=max(cKDTree(des(v2[LN[k]])).query(V1[l])[0].max(),cKDTree(des(V1[l])).query(v2[LN[k]])[0].max())
            if best is None or d<best[0]: best=(d,k)
        if len(l)>200: a_,b_=cKDTree(des(v2[LN[best[1]]])).query(V1[l])[0],cKDTree(des(V1[l])).query(v2[LN[best[1]]])[0];print('   departe M',[(V1[l][i].round(1).tolist(),round(a_[i],2)) for i in np.argsort(-a_)[:5]],'N',[(v2[LN[best[1]]][i].round(1).tolist(),round(b_[i],2)) for i in np.argsort(-b_)[:40:6]],'peste 0,3:',(a_>.3).sum(),(b_>.3).sum())
        if best and best[0]<LIMD: lib.discard(best[1]);T.append(np.array(fermoar(P,l,[x+nb for x in LN[best[1]]])));print('  cusut',len(l),len(LN[best[1]]),round(best[0],2))
        else:
            e=np.ptp(V1[l],axis=0).max();print('  capac',len(l),V1[l].mean(0).round(1),round(e,1));assert e<3;P=np.r_[P,V1[l].mean(0)[None]];T.append(np.array([(l[(i+1)%len(l)],l[i],len(P)-1) for i in range(len(l))]))
    for k in lib: l=[x+nb for x in LN[k]];e=np.ptp(P[l],axis=0).max();print('  capac nou',len(l),P[l].mean(0).round(1),round(e,1));assert e<3;P=np.r_[P,P[l].mean(0)[None]];T.append(np.array([(l[(i+1)%len(l)],l[i],len(P)-1) for i in range(len(l))]))
    G=np.concatenate(T);G=G[(G[:,0]!=G[:,1])&(G[:,1]!=G[:,2])&(G[:,0]!=G[:,2])];print(h,'margini ramase',sum(map(len,margini(G))),'euler',eu(G),'triunghiuri',len(F),'->',len(G))
    E=np.sort(np.r_[G[:,[0,1]],G[:,[1,2]],G[:,[2,0]]],1);_,c=np.unique(E,axis=0,return_counts=True);print('muchii cu alt numar de fete',np.unique(c,return_counts=True))
    viu=np.unique(G);re=np.full(len(P),-1);re[viu]=np.arange(len(viu));return V,F,P,G,viu,re,ut,nb
import io,contextlib
if __name__=='__main__':
    for h in 'LR':
        gata=False
        for XL in(9.3,8.8,8.3,7.8):
            for NIV in(2.8,3.1,2.5):
                b=io.StringIO()
                try:
                    with contextlib.redirect_stdout(b): r=coase(h)
                except AssertionError: print(h,XL,NIV,'nu',b.getvalue().strip().split('\n')[-1]);continue
                V,F,P,G,viu,re,ut,nb=r;np.savez_compressed(f'/home/user/w/ex/fm/cusut_{h}.npz',v=P[viu],f=re[G],viu=viu,n0=len(V),nb=nb);print(h,XL,NIV);print(b.getvalue());gata=True;break
            if gata: break
