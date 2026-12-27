# Fata pedunculului cerebral adusa la marginea tesutului de pe scanarea la 0,2 mm (a cincisprezecea verificare). Spre taietura de sus, forma trunchiului din atlas se rotunjea si se strangea: la z = -14 fata pedunculului era cu
# 2-3 mm inauntrul tesutului, iar partea lui de sus (pedunculi_forme.py) iesea ca un prag. Aceeasi deplasare neteda pentru peduncul, mezencefal, fosa interpedunculara si punte, ca marginile lor sa ramana lipite.
# -> out/rep_zzzzzz_zdz_crus.pkl     python3 crus_fata.py volum_0,5mm.npy ; apoi pedunculi_forme.py, pack.py, taieturi_bs.py
import sys;VOL=sys.argv[1];_A2=sys.argv[2:];sys.argv=['x','proba'];sys.path.insert(0,'/home/user/w/scripts')
import punte_lobuli as PLB;from punte_lobuli import *;import json
from fibre_forme import ultima
REP='rep_zzzzzz_zdz_crus';H=.25;lo=np.array([-29.,-37,-25]);nn=np.array([233,153,93]);o=lo.copy();G3=[lo[a]+H*np.arange(nn[a]) for a in range(3)];z,y,x=np.meshgrid(G3[2],G3[1],G3[0],indexing='ij');PG=np.c_[x.ravel(),y.ravel(),z.ravel()]
OU=np.array([-98.05,-134.05,-72.05]);U_=np.load(W+'ex/u200.npy',mmap_mode='r');a0=np.floor((lo-OU)/.2).astype(int)-4;a1=np.ceil((lo+H*nn-OU)/.2).astype(int)+4;u_=gf(np.asarray(U_[a0[2]:a1[2],a0[1]:a1[1],a0[0]:a1[0]]).astype(np.float32),.8);I=mc(u_,((PG-OU)/.2-a0)[:,::-1].T,order=1,mode='nearest').reshape(x.shape)
OL=np.array([-72,-107.5,-69]);L=np.load(VOL,mmap_mode='r');b0=np.floor((lo-OL)*2).astype(int)-3;b1=np.ceil((lo+H*nn-OL)*2).astype(int)+3;l=np.asarray(L[b0[2]:b1[2],b0[1]:b1[1],b0[0]:b1[0]]).astype(int)
S=json.load(open(W+'site/data/atlas.json'))['structuri'];g=np.array(['-']+[s['g'] for s in S]);ID=np.array(['-']+[s['id'] for s in S]);ok=np.array([a in('bs','bn','cn','di','th','hy','bg','wp','wm') and not str(i).startswith(('substantia-alba-lobi','substantia-alba-temp','putamen','nucleus-caud')) for a,i in zip(g,ID)]);TR=ok[l]
f5=lambda M_:mc(gf(((edt(M_)-edt(~M_))*.5).astype(np.float32),.6),((PG-OL)*2-b0)[:,::-1].T,order=1,mode='nearest').reshape(x.shape);dT=f5(TR)
def curat(M_,rz): q=edt(M_)*H>rz;l_,n_=label(q);c=np.bincount(l_.ravel());c[0]=0;q=l_==c.argmax();return (edt(~q)*H<=rz+.03)&M_
Mb=curat((I>78)&(dT>-.35),1.8);l_,_=label(~Mb);c=np.bincount(l_.ravel());c[0]=10**9;Mb|=c[l_]<4000;Mb=edt(edt(~Mb)*H<1.)*H>=1.;sM=gf(((edt(Mb)-edt(~Mb))*H).astype(np.float32),3.)
gr=np.stack(np.gradient(gf(sM,1.5),H));at=lambda D,p:mc(D,((p-o)/H)[:,::-1].T,order=1,mode='nearest')
def normF(p): # normala fetei libere, din campul de distanta netezit pe 1 mm (coordonate MNI)
    g_=-np.stack([at(d_,p) for d_ in GN],1);return g_/np.maximum(np.linalg.norm(g_,axis=1,keepdims=True),1e-6)
GN=[d_ for d_ in np.gradient(gf(sM,4.),H)][::-1]
r_=lambda x,a,b:(lambda t:t*t*(3-2*t))(np.clip((x-a)/(b-a),0,1))
if __name__=='__main__':
    P={k:ultima(*k,REP) for k in(('Mesencephalon','m'),('Pons','m'),('Basis pedunculi','l'),('Basis pedunculi','r'),('Fossa interpeduncularis','m'))}
    ks=list(P);V=[ap(Ti,np.asarray(P[k]['v'],float)) for k in ks];cu=np.cumsum([0]+[len(v) for v in V]);A=np.concatenate(V);F=np.concatenate([np.asarray(P[k]['f'],np.int64)+a for k,a in zip(ks,cu)])
    e_=cKDTree(A).query_pairs(.03,output_type='ndarray');nu_,iv=cc_(sp.coo_matrix((np.ones(len(e_)),(e_[:,0],e_[:,1])),(len(A),)*2),directed=False);u=np.stack([np.bincount(iv,A[:,c],nu_) for c in range(3)],1)/np.bincount(iv,minlength=nu_)[:,None];FU=iv[F]
    E=np.r_[FU[:,[0,1]],FU[:,[1,2]],FU[:,[2,0]]];M=sp.csr_matrix((np.ones(len(E)*2),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),(len(u),)*2);M.data[:]=1;M=sp.diags(1/np.maximum(np.asarray(M.sum(1)).ravel(),1))@M
    N=norme(u,FU);N0=np.concatenate([np.asarray(P[k]['n'],float) for k in ks])@T[:3,:3];nm=np.stack([np.bincount(iv,N0[:,a],len(u)) for a in range(3)],1);N*=np.where(np.einsum('ij,ij->i',N,nm)<0,-1,1)[:,None]
    ax_=lambda p:np.abs(p[:,0]) # punctele cunoscute: fata laterala si cea dinainte a pedunculului; taietura de sus, partea mediala si tot ce este sub z=-19,5 raman pe loc sau urmeaza vecinii
    oriz=np.hypot(N[:,0],N[:,1]);sus_=N[:,2]>.55;lat=(np.sign(u[:,0])*N[:,0]*np.clip(ax_(u)-6,0,6)/6+N[:,1]*.6)
    e0=at(sM,u);inz=(u[:,2]>-22)&(ax_(u)<28)
    cun=inz&~sus_&(oriz>.6)&(lat>.35)&(u[:,1]>-27)&(ax_(u)>7.5)&(e0>-1.5)&(e0<5.)&(u[:,2]<-10.5) # fata libera a pedunculului
    cap=(sus_&(e0>5.5))|(u[:,2]<-21.5)|(u[:,1]<-31)|((ax_(u)<6)&(u[:,2]<30))
    print('puncte cunoscute',int(cun.sum()),'fixe',int(cap.sum()),'abatere inainte',np.quantile(e0[cun],[.05,.25,.5,.75,.95]).round(2))
    # deplasarea dorita (peste z = -15 cu 0,35 mm inauntru, sub partea plina facuta de pedunculi_forme.py): in plan orizontal, spre margine, pe directia gradientului netezit
    q=u.copy();D_=np.zeros_like(u)
    from scipy.sparse.linalg import splu
    zon=np.flatnonzero((u[:,2]>-22.5)&(u[:,1]>-34));poz=np.full(len(u),-1);poz[zon]=np.arange(len(zon));I_=(sp.eye(len(u))-M).tocsr();Lz=I_[zon][:,zon]
    wk=np.zeros(len(u));wk[cun]=1.;wk*=r_(u[:,2],-21.5,-19.5)*r_(u[:,1],-27,-25);wk[cap]=0
    pen=sp.diags(np.where(cap[zon],1e3,wk[zon]*.35));K=(Lz.T@Lz*200+pen+sp.eye(len(zon))*1e-5).tocsc();lu=splu(K)
    for it in range(7):
        s_=at(sM,q)-.35*r_(q[:,2],-16.2,-14.8);g_=np.stack([at(gr[2-a],q) for a in range(3)],1);g_[:,2]*=.35;g_/=np.maximum(np.linalg.norm(g_,axis=1,keepdims=True),1e-6);t_=D_-g_*np.clip(s_,-1.5,5.)[:,None]*.8 # gradientul creste spre interior
        b_=(np.where(cap,0,wk*.35))[:,None]*np.where(cun[:,None],t_,0);D_[zon]=lu.solve(b_[zon]);q=u+D_
    print('dupa',np.quantile(at(sM,q)[cun],[.05,.25,.5,.75,.95]).round(2),'deplasare cel mult',np.linalg.norm(D_,axis=1).max().round(2))
    w=np.clip(np.linalg.norm(D_,axis=1)/.3,0,1);fn=lambda p:np.cross(p[FU[:,1]]-p[FU[:,0]],p[FU[:,2]]-p[FU[:,0]]);a,b=fn(u),fn(q);print('fete intoarse',int((np.einsum('ij,ij->i',a,b)<0).sum()))
    PLB.H=H;PLB.o=o;PLB.PG=PG;R={};G_=dict(sF=sM,ks=ks,cu=cu,iv=iv,FU=FU,u=u,q=q,w=w,M=M,N=N,V=V,phi=0,ph0=0);scrie(R,P,G_,sM);
    # normalele fetei mutate: ale campului neted (aceleasi ca la partea plina), plus detaliul fin al reliefului vechi
    nF=normF(q);NS=N.copy()
    for _ in range(8): NS=.5*NS+.5*(M@NS)
    NS/=np.maximum(np.linalg.norm(NS,axis=1,keepdims=True),1e-9);wn=(cun&(np.abs(at(sM,q))<.9)).astype(float)*np.clip(w*2,0,1)
    for _ in range(40): wn=.4*wn+.6*(M@wn)
    wn=np.clip(wn*1.15-.1,0,1)
    det=(N0-NS[iv]);det*=np.minimum(1,.35/np.maximum(np.linalg.norm(det,axis=1,keepdims=True),1e-9));nb=(nF[iv]+.6*det)@np.linalg.inv(T[:3,:3]/np.cbrt(np.linalg.det(T[:3,:3])));wv=wn[iv][:,None]
    for k,a_,b_ in zip(ks,cu[:-1],cu[1:]):
        if k in R: n_=np.asarray(R[k]['n'],float)*(1-wv[a_:b_])+nb[a_:b_]*wv[a_:b_];R[k]['n']=(n_/np.maximum(np.linalg.norm(n_,axis=1,keepdims=True),1e-9)).astype(np.float32)
    R={k:{a:v[a] for a in('v','f','n','ao','fid','lim') if a in v} for k,v in R.items()};print(list(R))
    np.savez_compressed(W+'ex/crus_sM.npz',sM=sM,o=o,H=H);pickle.dump(R,open(W+'out/'+REP+'.pkl','wb'));k=np.linalg.norm(D_,axis=1)>.02;np.savez(W+'ex/crus_dep.npz',q=q[k].astype(np.float32),d=D_[k].astype(np.float32)) # deplasarea, pentru taieturi
