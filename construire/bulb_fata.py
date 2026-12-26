# Suprafata bulbului (piramide, olive, tuberculi, marginea laterala), asezata pe marginea tesutului de pe scanarea la 0,2 mm: relieful iesea cu 1-2 mm in afara tesutului la olive si piramide si ramanea
# cu pana la 1 mm inauntru in spate. Pe exemplarul scanat vasele si pia mater au turtit santurile, asa ca relieful nu se inlocuieste, ci se muta intreg: deplasarea este abaterea fata de marginea reala, netezita pe
# 2,5 mm. Sub z=-60 bulbul de pe scanare este indoit, iar modelul este indreptat: acolo forma ramane. Planseul ventriculului IV ramane si el.
# -> out/rep_zzzzzz_zc_bulb.pkl     python3 bulb_fata.py [proba] [volum.npy]    (dupa punte_lobuli.py) ; apoi pack.py, taieturi_bs.py
import sys;_AR=sys.argv[1:];sys.path.insert(0,'/home/user/w/scripts')
import punte_lobuli as PLB;from punte_lobuli import *
import json
VOL=[a for a in _AR if a.endswith('.npy')];VOL=VOL[0] if VOL else '/tmp/acord_vol.npy'
H=.25;lo=np.array([-19.,-56,-66]);nn=np.array([153,157,113]);o=lo.copy();G=[lo[a]+H*np.arange(nn[a]) for a in range(3)];z,y,x=np.meshgrid(G[2],G[1],G[0],indexing='ij')
OU=np.array([-98.05,-134.05,-72.05]);U_=np.load(W+'ex/u200.npy',mmap_mode='r');a0=np.floor((lo-OU)/.2).astype(int)-4;a1=np.ceil((lo+H*nn-OU)/.2).astype(int)+4;u_=gf(np.asarray(U_[a0[2]:a1[2],a0[1]:a1[1],a0[0]:a1[0]]).astype(np.float32),1.);PG=np.c_[x.ravel(),y.ravel(),z.ravel()]
I=mc(u_,((PG-OU)/.2-a0)[:,::-1].T,order=1,mode='nearest').reshape(x.shape)
OL=np.array([-72,-107.5,-69]);L=np.load(VOL,mmap_mode='r');b0=np.floor((lo-OL)*2).astype(int)-3;b0=np.maximum(b0,0);b1=np.ceil((lo+H*nn-OL)*2).astype(int)+3;l=np.asarray(L[b0[2]:b1[2],b0[1]:b1[1],b0[0]:b1[0]]).astype(int)
S=json.load(open(W+'site/data/atlas.json'))['structuri'];g=np.array(['-']+[s['g'] for s in S]);ID=np.array(['-']+[s['id'] for s in S])
gl=g[l];al=ID[l];CB_=(gl=='cbl')|(gl=='cbn')|np.char.startswith(al.astype(str),'corpus-medullare');VE=(gl=='ve');TR=(l>0)&~CB_&~VE&~np.char.startswith(al.astype(str),'nervus')&~np.isin(gl,['vn','ms','me'])
f5=lambda M_:mc(gf(((edt(M_)-edt(~M_))*.5).astype(np.float32),.6),((PG-OL)*2-b0)[:,::-1].T,order=1,mode='nearest').reshape(x.shape)
dT,dC,dV=f5(TR),f5(CB_),f5(VE);PRAG=78.
Mb=(I>PRAG)&(dT>-.5)&(dT>dC)&(dV<.2)
def curat(M_,rz): q=edt(M_)*H>rz;l_,n_=label(q);c=np.bincount(l_.ravel());c[0]=0;q=l_==c.argmax();return (edt(~q)*H<=rz+.03)&M_
Mb=curat(Mb,1.1);l_,_=label(~Mb);c=np.bincount(l_.ravel());c[0]=10**9;Mb|=c[l_]<4000 # golurile inchise
Mb=edt(edt(~Mb)*H<1.4)*H>=1.4 # amprentele vaselor pe suprafata se inchid
sM=gf(((edt(Mb)-edt(~Mb))*H).astype(np.float32),1.6)
PLB.H=H;PLB.o=o;PLB.PG=PG
W4=lambda p:mc(dV,((p-o)/H)[:,::-1].T,order=1,mode='nearest')
cz=lambda p:mc(dC,((p-o)/H)[:,::-1].T,order=1,mode='nearest')
# sus: santul bulbopontin intra cu totul; in fata puntii (y>-31) trecerea este mai jos. Planseul ventriculului IV ramane neatins.
def w0(p): return r(p[:,2],-65.5,-58.)*r(-p[:,2],41.5,46.)*r(-W4(p),1.2,5.)*r(-p[:,1],21.,26.)*r(np.abs(p[:,0])*-1,-18.5,-14.)
val=lambda p:(p[:,2]>-60.5)&(p[:,2]<-43)&(W4(p)<-1.2)&(p[:,1]<-22)&(np.abs(p[:,0])<17.5) # unde marginea de pe scanare se poate folosi; in rest deplasarea este cea a vecinilor si scade treptat la zero
def muta(P,sF,w0_,sg=2.5):
    ks=list(P);V=[ap(Ti,np.asarray(P[k]['v'],float)) for k in ks];cu=np.cumsum([0]+[len(v) for v in V]);A=np.concatenate(V);F=np.concatenate([np.asarray(P[k]['f'],np.int64)+a for k,a in zip(ks,cu)])
    e_=cKDTree(A).query_pairs(.03,output_type='ndarray');nu_,iv=cc_(sp.coo_matrix((np.ones(len(e_)),(e_[:,0],e_[:,1])),(len(A),)*2),directed=False);u=np.stack([np.bincount(iv,A[:,c],nu_) for c in range(3)],1)/np.bincount(iv,minlength=nu_)[:,None];FU=iv[F];E=np.r_[FU[:,[0,1]],FU[:,[1,2]],FU[:,[2,0]]];M=sp.csr_matrix((np.ones(len(E)*2),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),(len(u),)*2);M.data[:]=1;M=sp.diags(1/np.maximum(np.asarray(M.sum(1)).ravel(),1))@M
    N=norme(u,FU);N0=np.concatenate([np.asarray(P[k]['n'],float) for k in ks])@T[:3,:3];nm=np.stack([np.bincount(iv,N0[:,a],len(u)) for a in range(3)],1);N*=np.where(np.einsum('ij,ij->i',N,nm)<0,-1,1)[:,None]
    w=w0_(u);ar=np.bincount(FU.ravel(),np.repeat(np.linalg.norm(np.cross(u[FU[:,1]]-u[FU[:,0]],u[FU[:,2]]-u[FU[:,0]]),axis=1),3),len(u));b=np.flatnonzero((w>.02)&(ar>0));vb=val(u[b])*1.;d=np.clip(la(sF,u[b]),-1.8,1.8)*vb # + : suprafata este inauntrul tesutului
    def med(p,d_,sg_): # medie gaussiana pe suprafata: abaterea si normala
        lo_=p.min(0)-8;n_=np.ceil((p.max(0)+8-lo_)/.4).astype(int);ix=tuple(np.round((p-lo_)/.4).astype(int).T);at=lambda q_:mc(q_,((p-lo_)/.4).T,order=1);out=[]
        for q_,s_ in((d_,sg_),(vb+0*d_,sg_),(N[b,0],1.6),(N[b,1],1.6),(N[b,2],1.6)): D3=np.zeros(tuple(n_),np.float32);np.add.at(D3,ix,ar[b]*q_);out.append(at(gf(D3,s_/.4)))
        nb=np.stack(out[2:],1);return out[0]/np.maximum(out[1],1e-9),nb/np.maximum(np.linalg.norm(nb,axis=1,keepdims=True),1e-9)
    q=u.copy();wb=w[b];k=w>.9;print('varfuri',len(u),'in zona',int(k.sum()),'abatere inainte',np.quantile(la(sF,u[k]),[.05,.25,.5,.75,.95]).round(2))
    ds,nb=med(q[b],d,sg);q[b]+=nb*(ds*wb)[:,None];print('   relieful mutat intreg',np.quantile(la(sF,q[k]),[.05,.25,.5,.75,.95]).round(2))
    for _ in range(3): # ce a ramas in afara tesutului (varful olivei si al piramidei) coboara pe margine; santurile raman
        e=np.clip(la(sF,q[b])+.1,-1.8,0)*vb;ds,nb=med(q[b],e,.8);q[b]+=nb*(ds*wb)[:,None]
    print('   varfurile coborate',np.quantile(la(sF,q[k]),[.05,.25,.5,.75,.95]).round(2),'deplasare',np.linalg.norm(q-u,axis=1).max().round(2))
    return dict(sF=sF,ks=ks,cu=cu,iv=iv,FU=FU,u=u,q=q,w=w,M=M,N=N,V=V,phi=0,ph0=0)
if __name__=='__main__':
    D=pickle.load(open(W+'out/rep_zr.pkl','rb'));PB={('Pons','m'):pickle.load(open(W+'out/rep_zzzzzz_zb_punte.pkl','rb'))[('Pons','m')],('Medulla oblongata','m'):D[('Medulla oblongata','m')]}
    for k in D:
        if k!='noi' and k[0] in('Oliva','Pyramis medullae oblongatae'): PB[k]=D[k]
    for q in D['noi']:
        if q['la'] in('Decussatio pyramidum','Striae medullares ventriculi quarti','Trigonum nervi hypoglossi','Trigonum nervi vagi','Area postrema','Tuberculum gracile','Tuberculum cuneatum','Tuberculum trigeminale','Area vestibularis','Sulcus basilaris pontis'): PB[(q['la'],q['side'])]=q
    G_=muta(PB,sM,w0);R={};scrie(R,PB,G_,sM);R={k:{a:v[a] for a in('v','f','n','ao','fid','lim','vol') if a in v and not(a=='vol')} for k,v in R.items()};print(list(R))
    if 'proba' in _AR: pickle.dump(dict(GB=G_,GC=G_,PC=PB,Mb=Mb,o=o,H=H),open('/tmp/f/bu.pkl','wb'))
    pickle.dump(R,open(W+'out/rep_zzzzzz_zc_bulb.pkl','wb'))
    k=G_['w']>0;np.savez(W+'ex/bulb_dep.npz',q=G_['q'][k].astype(np.float32),d=(G_['q']-G_['u'])[k].astype(np.float32)) # deplasarea, pentru membrana dintre punte si bulb (taieturi_bs.py)
