# Trunchiul: suprafata fara denivelari de scanare, cu piramidele, olivele si picioarele pedunculare ca parti ale ei -> out/rep_b.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
s_=open('/home/user/w/scripts/ex_bs.py').read();exec(s_[:s_.index("f=np.pad(f,2);v,t,_,_=marching_cubes")])
from scipy.spatial import cKDTree
sys.argv=['x','none']
unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
# fata anterioara a puntii (punte bazala) are denivelari de la vase si pia: netezire mai mare acolo decat pe coliculi, olive si piramide
Z_,Y_,X_=np.meshgrid(z,y,x,indexing='ij')
q2=opn(q,gbs(3,1),iterations=5);q2=lcc(q2);g15=gaussian_filter(q2.astype(np.float32),3.8);g8=gaussian_filter(q.astype(np.float32),1.9)
s1=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
wp=s1((Y_+31)/6)*s1((Z_+50)/5)*s1((-17-Z_)/5);wp=np.maximum(wp,s1((np.abs(X_)-11)/4)*s1((Z_+50)/5)*s1((-15-Z_)/5)*s1((Y_+40)/5))
wp=gaussian_filter(wp,2);f1=g15*wp+g8*(1-wp)
f=(f1*w+f0*(1-w))*(1-fu)+np.minimum(f1,np.clip(.5+near*.5,0,1))*fu;f=gaussian_filter(f,.8)
f=np.pad(f,2);v,t,_,_=marching_cubes(f,.5)
l_=sp.csgraph.connected_components(adj(len(v),t),directed=False)[1];big=np.bincount(l_).argmax();t=t[l_[t[:,0]]==big]
v=taubin(v,t,8);v,t=simp(v,t,110000);t=t.astype(np.int64);g=gaussian_filter(f,1.2);nn=-np.stack([map_coordinates(np.gradient(g,axis=a),v.T,order=1) for a in range(3)],1)
nz=unit(nn);o_=gaussian_filter((f>.5).astype(np.float32),4);ao=1-np.clip((map_coordinates(o_,(v+nz*2.5).T,order=1)-.4)*1.4,0,1)*.6
p=(v-2)[:,::-1]*.4+[x[0],y[0],z[0]];vb=mni(p);nb=unit(nz[:,::-1]@T[:3,:3].T)
if (np.cross(vb[t[:,1]]-vb[t[:,0]],vb[t[:,2]]-vb[t[:,0]])*nb[t[:,0]]).sum()<0: t=t[:,::-1]
ks=['173','174','175'];pt=np.concatenate([ap(A,np.argwhere(V==int(k))) for k in ks]);pl=np.concatenate([np.full((V==int(k)).sum(),i) for i,k in enumerate(ks)]);l=pl[cKDTree(pt).query(p-nz[:,::-1]*.8)[1]]
# reliefurile: regiunea de suprafata aflata sub piesa corespunzatoare din Z-Anatomy
N_=Z('N');rel=[('Base of peduncle','Basis pedunculi',0,3.2,.35),('Pyramid of medulla oblongata','Pyramis medullae oblongatae',2,2.4,.3),('Olive','Oliva',2,2.9,.12)];nume=[('E',k) for k in ks]
for key,la,par,dm,co in rel:
    # sablonul este acelasi pe ambele parti (stanga unita cu dreapta oglindita), ca relieful sa iasa simetric
    S2=[]
    for sd in 'lr':
        a,b,_=N_[key+'.'+sd];a=warp(a);n_=vnorm(a,b);S2.append((a,n_*np.sign((n_*(a-a.mean(0))).sum())))
    for j_,sd in enumerate('lr'):
        a=np.r_[S2[j_][0],S2[1-j_][0]*[-1,1,1]];n_=np.r_[S2[j_][1],S2[1-j_][1]*[-1,1,1]];d,i=cKDTree(a).query(vb);k=(d<dm)&((n_[i]*nb).sum(1)>co)&(l==par)&((vb[:,0]>0)==(sd=='l'));print(key,sd,k.sum(),a.min(0).round(),a.max(0).round());l=np.where(k,len(nume),l);nume.append((la,sd))
S_=np.zeros((len(v),len(nume)),np.float32);S_[np.arange(len(v)),l]=1;a=adj(len(v),t);Mx=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32)@a
for _ in range(70): S_=.3*S_+.7*(Mx@S_)
lab=S_.argmax(1)
for _ in range(6): # insule
    e=a.tocoo();k=lab[e.row]==lab[e.col];nc,cc=sp.csgraph.connected_components(sp.csr_matrix((np.ones(k.sum()),(e.row[k],e.col[k])),a.shape),directed=False);sz=np.bincount(cc);first=np.zeros(nc,int);first[cc]=lab;mx=np.zeros(len(nume));np.maximum.at(mx,first,sz);bad=sz[cc]<.5*mx[lab]
    if not bad.any(): break
    S_[bad,lab[bad]]=0;S_[bad]=.2*S_[bad]+(Mx@S_)[bad];lab=S_.argmax(1)
V2,F2,L2=split(vb,t,np.c_[nb,ao],S_,lab);F={}
for i,(la,sd) in enumerate(nume):
    u,ix=np.unique(F2[L2==i],return_inverse=True);k=(NM[('B',sd)][1],'m') if la=='E' else (la,sd);F[k]=dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]),ao=np.clip(V2[u,6],.05,1));print(k,len(ix)//3)
    if la!='E': F[k]['fid']='S'
pickle.dump(F,open(W+'out/rep_b.pkl','wb'));np.savez(W+'out/bs_jos.npz',v=vb,n=nb)
