# Trunchiul cerebral si substanta alba emisferica din creierul ex vivo -> out/b_bs.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/ex_sub.py').read().split("V,A=vol('tpl-MNI152NLin2009cAsym_atlas-MASSP20")[0])
from ex_cx import split,adj
xg=O[0]+.4*np.arange(n.shape[2]);yg=O[1]+.4*np.arange(n.shape[1]);zg=O[2]+.4*np.arange(n.shape[0])
V,A=vol('tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz');BM=np.isin(V,(173,174,175,178));b=box(BM,A,7)
f0=up(BM,A,b,.8);near=edt(f0>=.5)*.4-edt(f0<.5)*.4;M_=np.asarray(m[b]).astype(np.float32);Tb=np.asarray(TT[b])
tis=gaussian_filter(M_,.6)>60;z=zg[b[0]];y=yg[b[1]];x=xg[b[2]]
q=tis&(near>-2.6)&((Tb==4)|(near>.8));q=opn(q,gbs(3,1),iterations=3);q=lcc(q);q=clo(q,gbs(3,1),iterations=2);f1=gaussian_filter(q.astype(np.float32),1.1)
w=np.clip((z+53)/7,0,1);w=(w*w*(3-2*w))[:,None,None];fu=np.clip((z-(-19))/3,0,1)[:,None,None] # sus, spre diencefal, raman la limita aseg
f=(f1*w+f0*(1-w))*(1-fu)+np.minimum(f1,np.clip(.5+near*.5,0,1))*fu
f=np.pad(f,2);v,t,_,_=marching_cubes(f,.5);v=taubin(v,t,6);v,t=simp(v,t,110000);t=t.astype(np.int64);g=gaussian_filter(f,1.);nn=-np.stack([map_coordinates(np.gradient(g,axis=a),v.T,order=1) for a in range(3)],1)
nz=nn/np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);o_=gaussian_filter((f>.5).astype(np.float32),4);ao=1-np.clip((map_coordinates(o_,(v+nz*2.5).T,order=1)-.4)*1.4,0,1)*.6
p=(v-2)[:,::-1]*.4+[x[0],y[0],z[0]];vb=mni(p);nb=nz[:,::-1]@T[:3,:3].T;nb/=np.linalg.norm(nb,axis=1,keepdims=True)
if (np.cross(vb[t[:,1]]-vb[t[:,0]],vb[t[:,2]]-vb[t[:,0]])*nb[t[:,0]]).sum()<0: t=t[:,::-1]
from scipy.spatial import cKDTree
ks=['173','174','175','178'];pt=np.concatenate([ap(A,np.argwhere(V==int(k))) for k in ks]);pl=np.concatenate([np.full((V==int(k)).sum(),i) for i,k in enumerate(ks)]);l=pl[cKDTree(pt).query(p-nz[:,::-1]*.8)[1]]
S_=np.zeros((len(v),4),np.float32);S_[np.arange(len(v)),l]=1;a=adj(len(v),t);Mx=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32)@a
for _ in range(40): S_=.3*S_+.7*(Mx@S_)
S_[:,1]+=0;lab=S_.argmax(1);V2,F2,L2=split(vb,t,np.c_[nb,ao],S_,lab)
for i,k in enumerate(ks):
    if ('B',k) not in NM: print('fara nume',k,(L2==i).sum());continue
    u,ix=np.unique(F2[L2==i],return_inverse=True);ro,la,g_=NM[('B',k)];out.append(dict(src='E',key=k,side='m',ro=ro,la=la,g=g_,v=V2[u,:3],f=ix.reshape(-1,3),n=V2[u,3:6]/np.linalg.norm(V2[u,3:6],axis=1,keepdims=True),ao=np.clip(V2[u,6],.05,1),fid='S',vol=float((V==int(k)).sum())));say(k,len(ix)//3)
# substanta alba emisferica
wm=np.load(X+'wm.npy',mmap_mode='r');h=np.load(X+'h.npy',mmap_mode='r');ase=np.load(X+'aseg400.npy',mmap_mode='r')[tuple(slice(*c) for c in C)]
for q_,s in((1,'l'),(2,'r')):
    k=np.asarray(wm)&(np.asarray(h)==q_)&~np.isin(ase,(4,5,10,11,12,13,14,15,16,26,28,43,44,49,50,51,52,58,60,31,63,30,62,17,18,53,54,24))&(TT!=4)&(TT!=3);xs=np.where(k.any((0,1)))[0];x0=xs[0]-3;k=np.pad(k[:,:,x0:xs[-1]+4],3);k=opn(k,gbs(3,1));k=lcc(k)
    f=gaussian_filter(k.astype(np.float32),.8);v,t,_,_=marching_cubes(f,.5);v=taubin(v,t,6);v,t=fs.simplify(v.astype(np.float32),t.astype(np.int32),target_count=330000,agg=6);v,t=fs.simplify(v,t,target_count=260000,agg=7);v,t=fs.simplify(v,t,target_count=160000,agg=7)
    g=gaussian_filter(f,.7);nn=-np.stack([map_coordinates(np.gradient(g,axis=a),v.T,order=1) for a in range(3)],1);nz=nn/np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);o_=gaussian_filter(k.astype(np.float32),5);ao=1-np.clip((map_coordinates(o_,(v+nz*3).T,order=1)-.35)*1.3,0,1)*.6
    vb=mni((v-3)[:,::-1]*.4+O+[x0*.4,0,0]);nb=nz[:,::-1]@T[:3,:3].T;nb/=np.maximum(np.linalg.norm(nb,axis=1,keepdims=True),1e-9);t=t.astype(np.int64)
    if (np.cross(vb[t[:,1]]-vb[t[:,0]],vb[t[:,2]]-vb[t[:,0]])*nb[t[:,0]]).sum()<0: t=t[:,::-1]
    out.append(dict(src='E',key='wm',side=s,ro='Substanța albă a emisferei',la='Substantia alba hemispherii cerebri',g='wm',v=vb,f=t,n=nb,ao=ao,fid='S',vol=float(k.sum()*.064)));say('SA',s,len(t),out[-1]['vol'])
pickle.dump(out,open(W+'out/b_bs.pkl','wb'))
