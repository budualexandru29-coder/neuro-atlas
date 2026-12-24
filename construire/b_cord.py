import sys;sys.path.insert(0,'/home/user/w/scripts')
sys.argv=['x','none']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
P='/home/user/spinalcordtoolbox/pam50/'
def L(f): i=nib.load(P+f);return np.asarray(i.dataobj,dtype=np.float32),i.affine
K=Z('K');N=Z('N')
# discuri intervertebrale in corp
V=['C2','C3','C4','C5','C6','C7']+[f'T{i}' for i in range(1,13)]+['L1','L2']
nm=lambda v:'Axis (C2)' if v=='C2' else 'Vertebra '+v
def body(v):
    q=K[nm(v)][0];m=q[(np.abs(q[:,0])<9)&(q[:,2]>np.quantile(q[np.abs(q[:,0])<9][:,2],.98)-14)];return np.quantile(m[:,1],.03),np.quantile(m[:,1],.97)
b=[body(v) for v in V];disc=[(b[i][0]+b[i+1][1])/2 for i in range(len(V)-1)]
print([round(x) for x in disc])
D,A=L('template/PAM50_label_disc.nii.gz');dz={int(D[tuple(p)]):ap(A,p)[2] for p in np.argwhere(D>0)}
zk=[-70.]+[dz[i] for i in range(3,22)]           # C2/C3 = eticheta 3 ... L1/L2 = 21
top=mni([[0,-43,-70]])[0];yk=[top[1]]+disc
o=np.argsort(zk);z2y=PchipInterpolator(np.array(zk)[o],np.array(yk)[o]);np.save(W+'out/z2y.npy',np.array([np.array(zk)[o],np.array(yk)[o]]));print(list(zip([round(x) for x in zk],[round(float(y)) for y in yk])))
# linia centrala: bulb (IRM) -> maduva Z-Anatomy
C=N['White matter of spinal cord'][0];ys=np.arange(1062,1532,6.);cz=[];cw=[]
for y in ys:
    s=slab(C,y,8);k=np.polyfit(s[:,1]-y,s[:,2],1)[1];cz.append(k)
B,Ab=vol('tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz');md=mni(pts(B,Ab,[175]));yt=np.arange(1560,1570,3.);mz=[slab(md,y,2.5)[:,2].mean() for y in yt]
g=CubicSpline(np.r_[ys,yt],np.r_[cz,mz]);yy=np.arange(1050,1575,1.);zz=g(yy)
zz=gaussian_filter(np.interp(yy,yy,zz),7,mode='nearest');cen=CubicSpline(yy,zz)
def place(p):                                    # PAM50 mm -> corp
    p=np.asarray(p,float);y=z2y(p[:,2]);s=cen(y,1);n=np.sqrt(1+s*s);dv=(p[:,1]-yc(p[:,2]))
    return np.c_[-p[:,0],y-dv*s/n,cen(y)+dv/n]
cd,A=L('template/PAM50_cord.nii.gz');zs=np.arange(cd.shape[2]);yvox=np.arange(cd.shape[1])
wt=cd.sum(0);have=wt.sum(0)>0;yc_=(wt*yvox[:,None]).sum(0)[have]/wt.sum(0)[have]*A[1,1]+A[1,3];zc_=ap(A,np.c_[zs*0,zs*0,zs])[have][:,2]
yc=lambda z:np.interp(z,zc_,yc_)
step=4
def cmesh(m,target,sig=.7,th=.5,it=3):
    q=np.argwhere(m>.05);z0,z1=q[:,2].min(),q[:,2].max()
    xl,xh=q[:,0].min()-4,q[:,0].max()+5;yl,yh=q[:,1].min()-4,q[:,1].max()+5
    s=m[xl:xh,yl:yh,z0:z1+1];s=np.concatenate([s[:,:,:1]*0,s,s[:,:,:1]*0],2) 
    g=zoom(s,(2,2,1),order=1,grid_mode=True,mode='nearest');g=gaussian_filter(g,(sig*2,sig*2,1.5));
    st=min(step,max(1,s.shape[2]//12));e=np.r_[np.arange(0,g.shape[2]-1,st),g.shape[2]-1];g=g[:,:,e]
    n=int((s>.5).sum()*4/st);t=np.partition(g.ravel(),-n)[-n] if 0<n<g.size else .4;t=float(min(np.clip(t,.1,.6),.6*g.max()))
    v,f,_,_=marching_cubes(np.pad(g,1),t);v-=1
    v=np.c_[(v[:,0]+.5)/2-.5+xl,(v[:,1]+.5)/2-.5+yl,np.interp(v[:,2],np.arange(len(e)),e)+z0-1]
    v=place(ap(A,v));vl=float((m>.5).sum()*.125);v,f=simp(v,f,target);return v,orient(v,f),vl
for i in range(0,36,2):
    for j,s in((i,'l'),(i+1,'r')):
        m,_=L(f'atlas/PAM50_atlas_{j:02d}.nii.gz');v,f,vl=cmesh(m,5200);add('P',str(i),s,v,f,'S',vol=vl)
        if i==4: print('lateral CST',s,'x mediu',v[:,0].mean())
S,_=L('template/PAM50_spinal_levels.nii.gz')
seg=[f'C{i}' for i in range(1,9)]+[f'T{i}' for i in range(1,13)]+[f'L{i}' for i in range(1,6)]+[f'S{i}' for i in range(1,6)]
for i,n in enumerate(seg,1):
    m=(np.round(S)==i).astype(np.float32);
    if m.sum()<20: print('mic',n,m.sum());continue
    v,f,vl=cmesh(m,900,sig=.8);r={'C':'cervical','T':'toracal','L':'lombar','S':'sacral'}[n[0]];l={'C':'cervicale','T':'thoracicum','L':'lumbale','S':'sacrale'}[n[0]]
    v_=mv=round((b_:=0));out.append(dict(src='P',key=n,side='m',ro=f'Segmentul medular {n} ({r})',la=f'Segmentum medullae spinalis {l} {n}',g='ms',v=v,f=f,n=None,fid='S',vol=vl))
print('maduva y',min(r['v'][:,1].min() for r in out),max(r['v'][:,1].max() for r in out))
# structuri din modelul Z-Anatomy aduse in aceeasi sectiune
hw=lambda z:np.interp(z,zc_,[np.ptp(np.argwhere(cd[:,:,k].any(1)))*.25 for k in zs[have]]);hd=lambda z:np.interp(z,zc_,[np.ptp(np.argwhere(cd[:,:,k].any(0)))*.25 for k in zs[have]])
yg=np.linspace(-540,-70,400);yv=z2y(yg);y2z=lambda y:np.interp(y,yv,yg)
CB={}
for y in np.arange(1060,1536,5.): s=slab(C,y,6);k=np.polyfit(s[:,1]-y,s[:,2],1);r=(s[:,2]-np.polyval(k,s[:,1]-y));CB[y]=(k[1],np.quantile(np.abs(s[:,0]),.98),np.quantile(np.abs(r),.98))
cy=np.array(list(CB));cv=np.array(list(CB.values()))
for key,ro,la,g in(('Posterior spinocerebellar tract','Tract spinocerebelos posterior (Flechsig)','Tractus spinocerebellaris posterior','mw'),('Posterolateral tract','Tract dorsolateral (Lissauer)','Tractus posterolateralis','mw'),('Intermediolateral nucleus','Nucleu intermediolateral (simpatic)','Nucleus intermediolateralis','mg'),('Intermediomedial nucleus','Nucleu intermediomedial','Nucleus intermediomedialis','mg'),('Nucleus proprius','Nucleu propriu al cornului posterior','Nucleus proprius','mg'),('Central canal','Canal central (ependimar)','Canalis centralis','ve')):
    q,f,_=N[key];q=q.copy();ok=q[:,1]<1531;f=f[ok[f].all(1)]
    kz,kw,kd=[np.interp(q[:,1],cy,cv[:,i]) for i in range(3)];z=y2z(q[:,1]);x=q[:,0]/kw*hw(z);d=(q[:,2]-kz)/kd*hd(z)*.95
    s=cen(q[:,1],1);n=np.sqrt(1+s*s);v=np.c_[x,q[:,1]-d*s/n*0,cen(q[:,1])+d*1.0]
    for s_,mm in((('l',v[f][:,:,0].mean(1)>0),('r',v[f][:,:,0].mean(1)<0)) if key!='Central canal' else (('m',np.ones(len(f),bool)),)):
        u,i=np.unique(f[mm],return_inverse=True);a,b2=simp(v[u],i.reshape(-1,3),3500);out.append(dict(src='N',key=key,side=s_,ro=ro,la=la,g=g,v=a,f=orient(a,b2),n=None,fid='P',vol=None))
pickle.dump((yy,zz),open(W+'out/cen.pkl','wb'))
pickle.dump(out,open(W+'out/b_cord.pkl','wb'));print(len(out),sum(len(r['f']) for r in out))
