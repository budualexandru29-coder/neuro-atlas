# Formele 3D ale catorva nuclei, aduse la hotarele vazute pe scanare (aceleasi cu cele din sectiuni, retusuri.py): amigdala se opreste in fata la linia alba dintre ea si scoarta, nucleul accumbens se opreste medial
# la fasia alba dintre el si aria subcalosa. Fata se muta treptat, pe cativa mm, deci forma ramane neteda si peretii comuni ai nucleilor raman comuni.
# Scrie out/rep_zzzzzz_y_hotare.pkl.      python3 hotare3d.py [volum.npy]
import sys,json,gzip,pickle;AR=sys.argv[1:];sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,map_coordinates as mc
from scipy.interpolate import RegularGridInterpolator as RGI
import trimesh
from scipy.spatial import cKDTree as KD
O=np.array([-72,-107.5,-69]);Z_,Y_,X_=305,369,289;ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];NR={k:i for i,k in enumerate(ID)}
if AR: L=np.load(AR[0])
else: N=X_*Y_*Z_;b=np.frombuffer(gzip.decompress(open(W+'site/data/etichete.bin','rb').read()),np.uint8);L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z_,Y_,X_)
AF=np.load(W+'out/amigdala_fata.npz');D=pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb'));P=pickle.load(open(W+'out/rep_zzzzz_perforata.pkl','rb'));OUT={}
def gata(k,m,q,v0=None): # normalele si volumul noi, restul (culoarea de umbra, distanta pana la hotar) ramane
    v=mni(q);M=trimesh.Trimesh(v,np.asarray(m['f']),process=False);n=np.asarray(M.vertex_normals,np.float32);r={a:b for a,b in m.items() if a not in('v','n')};r.update(v=v.astype(np.float32),n=n)
    if r.get('vol') is not None or k[0]=='Nucleus accumbens': r['vol']=float(r['vol']*abs(M.volume)/abs(trimesh.Trimesh(np.asarray(m['v']),np.asarray(m['f']),process=False).volume)) if k[0].startswith('Corpus') else float((L==NR[re.sub(' ','-',k[0].lower())+'-'+{'l':'s','r':'d'}[k[1]]]).sum()/8)
    else: r.pop('vol',None)
    OUT[k]=r
def strange(p,s_): # muta varfurile p (mm MNI) in spatele liniei
    XF,ZF=AF['x'+s_],AF['z'+s_];g=np.c_[p[:,2].clip(ZF[0],ZF[-1]),p[:,0].clip(XF[0],XF[-1])];yf=RGI((ZF,XF),AF['y'+s_])(g);fr=RGI((ZF,XF),AF['f'+s_])(g);d=p[:,1]-yf
    q=p.copy();e=np.where(d>-4,-4+(d+4)*4/(4+fr),d);e=np.where(e>-1,-1+(1-np.exp(-(e+1).clip(0)*1.2))/1.2,e);q[:,1]=yf+np.minimum(np.where(fr>.05,e,d),d);return q # ce mai iese peste linie se culca pe ea
for s_,sd in(('s','l'),('d','r')):
    m=D[('Corpus amygdaloideum',sd)];p0=ap(Ti,np.asarray(m['v'],float));p1=strange(p0,s_);M=trimesh.Trimesh(p1,np.asarray(m['f']),process=False);XF,ZF=AF['x'+s_],AF['z'+s_]
    # colturile subtiri ramase lateral: grosimea in adancimea y sub 2 mm -> netezire locala
    f3=np.asarray(m['f']);s=np.concatenate([p1,p1[f3].mean(1)]);a=np.round((s[:,0]-XF[0])*2).astype(int);b=np.round((s[:,2]-ZF[0])*2).astype(int);k=(a>=0)&(a<len(XF))&(b>=0)&(b<len(ZF));hi=np.full((len(ZF),len(XF)),-99.);lo=-hi;np.maximum.at(hi,(b[k],a[k]),s[k,1]);np.minimum.at(lo,(b[k],a[k]),s[k,1]);ok=hi>-50;sub=np.where(ok&(np.abs(XF)[None]>25)&(ZF[:,None]>-22),np.clip((2.6-(hi-lo))/1.2,0,1),0)
    from scipy.ndimage import grey_dilation as gd
    w=RGI((ZF,XF),gf(gd(sub,(5,5)),1.2))(np.c_[p1[:,2].clip(ZF[0],ZF[-1]),p1[:,0].clip(XF[0],XF[-1])])*(p1[:,1]>-6.5);w=np.clip(1.6*w,0,1)
    e=M.edges_unique;n=np.bincount(e.ravel(),minlength=len(p1));q=p1.copy()
    for _ in range(60): h=np.zeros_like(q);np.add.at(h,e[:,0],q[e[:,1]]);np.add.at(h,e[:,1],q[e[:,0]]);q+=.5*w[:,None]*(h/n[:,None]-q)
    kd=KD(p1);DQ=q-p1;print(sd,'colt netezit',(w>.1).sum(),'varfuri, cel mult',np.linalg.norm(DQ,axis=1).max().round(2))
    for k,m in D.items():
        if k=='noi' or k[1]!=sd or not re.match('(Nucleus amygdalae|Area amygdaloidea|Corpus amygdaloideum|Area transitionis cort)',k[0]): continue
        p=ap(Ti,np.asarray(m['v'],float))
        if k[0].startswith('Area amygdaloidea'): # aria amigdaliana anterioara ramane in fata nucleilor, lipita de linie
            f_=RGI((ZF,XF),AF['y'+s_]);c_=np.round(p[:,[2,0]]).astype(int);d_=p[:,1]-f_(np.c_[p[:,2].clip(ZF[0],ZF[-1]),p[:,0].clip(XF[0],XF[-1])]);u_,j_=np.unique(c_,axis=0,return_inverse=True);j_=j_.ravel();lo_=np.full(len(u_),99.);np.minimum.at(lo_,j_,d_);T_=KD(u_);dd,ii=T_.query(p[:,[2,0]],k=min(9,len(u_)));ww=np.exp(-dd**2/3);z=p.copy();z[:,1]-=((lo_[ii]-.1).clip(0)*ww).sum(1)/ww.sum(1)
            if np.abs(z-p).max()>.3: gata(k,m,z);print(k,'mutata cel mult',np.abs(z-p).max().round(2),'mm; volum',m.get('vol'),'->',OUT[k].get('vol'))
            continue
        z=strange(p,s_)
        if k[0].startswith('Corpus'): z=q
        else: dd,ii=kd.query(z,k=6);ww=1/(dd+.05)**2;z=z+(DQ[ii]*ww[...,None]).sum(1)/ww.sum(1)[:,None]*np.clip(1.5-dd[:,:1],0,1)
        mv=np.linalg.norm(z-p,axis=1)
        if mv.max()>.6: gata(k,m,z);print(k,'varfuri mutate',(mv>.1).sum(),'cel mult',mv.max().round(2),'mm; volum',m.get('vol'),'->',OUT[k].get('vol'))
# nucleul accumbens: marginea mediala din hotarta etichetelor
for s_,sd,sg in(('s','l',-1),('d','r',1)):
    m=P[('Nucleus accumbens',sd)];p=ap(Ti,np.asarray(m['v'],float));t=p[np.asarray(m['f'])];s=np.concatenate([p,*[t@np.array(w) for w in((1/3,1/3,1/3),(.6,.2,.2),(.2,.6,.2),(.2,.2,.6))]])
    gy=O[1]+.5*np.arange(Y_);gz=O[2]+.5*np.arange(Z_);e=np.full((Z_,Y_),99.);np.minimum.at(e,(np.round((s[:,2]-O[2])*2).astype(int),np.round((s[:,1]-O[1])*2).astype(int)),s[:,0]*sg)
    a=L==NR['nucleus-accumbens-'+s_];x=O[0]+.5*np.arange(X_);n=np.where(a.any(2),np.where(a,(x*sg)[None,None],99).min(2)-.25,99.);ok=(e<90)&(n<90);d=np.where(ok,n-e,0).clip(-.5,5);w=gf(ok.astype(float),2.2);d=np.where(w>.03,gf(d,2.2)/np.maximum(w,.03),0);e2=np.where(e<90,e,0);we=gf((e<90).astype(float),1.2);e2=np.where(we>.03,gf(e2,1.2)/np.maximum(we,.03),0)
    f=lambda A,q:mc(A,[(q[:,2]-O[2])*2,(q[:,1]-O[1])*2],order=1);de=np.maximum(f(d,p),0);ad=(p[:,0]*sg-f(e2,p)).clip(0);q=p.copy();q[:,0]+=sg*de*np.clip(1-ad/7,0,1)
    M=trimesh.Trimesh(q,np.asarray(m['f']),process=False);E_=M.edges_unique;N_=np.bincount(E_.ravel(),minlength=len(q)).clip(1);bd=np.zeros(len(q),bool);u,c=np.unique(np.sort(M.edges,1),axis=0,return_counts=True);bd[u[c==1]]=True # muchia comuna cu ceilalti nuclei ramane pe loc
    def neted(q,L_):
        w=np.clip(np.linalg.norm(q-p,axis=1)/.5,0,1);h=np.bincount(E_[:,0],w[E_[:,1]],len(q))+np.bincount(E_[:,1],w[E_[:,0]],len(q));w=np.clip(w+1.5*h/N_,0,1)*~bd
        for l_ in L_: h=np.zeros_like(q);np.add.at(h,E_[:,0],q[E_[:,1]]);np.add.at(h,E_[:,1],q[E_[:,0]]);q=q+l_*w[:,None]*(h/N_[:,None]-q)
        return q
    q=neted(q,[.5]*25)
    # apoi marginea de jos, la fel, pe z
    t=q[np.asarray(m['f'])];s=np.concatenate([q,*[t@np.array(w) for w in((1/3,1/3,1/3),(.6,.2,.2),(.2,.6,.2),(.2,.2,.6))]]);e=np.full((Y_,X_),99.);np.minimum.at(e,(np.round((s[:,1]-O[1])*2).astype(int),np.round((s[:,0]-O[0])*2).astype(int)),s[:,2])
    n=np.where(a.any(0),np.where(a,gz[:,None,None],99).min(0)-.25,99.);ok=(e<90)&(n<90);d=np.where(ok,n-e,0).clip(-.5,4);w=gf(ok.astype(float),1.6);d=np.where(w>.03,gf(d,1.6)/np.maximum(w,.03),0);e2=np.where(e<90,e,0);we=gf((e<90).astype(float),1.);e2=np.where(we>.03,gf(e2,1.)/np.maximum(we,.03),0)
    f=lambda A,q:mc(A,[(q[:,1]-O[1])*2,(q[:,0]-O[0])*2],order=1);de=np.maximum(f(d,q),0);ad=(q[:,2]-f(e2,q)).clip(0);q[:,2]+=de*np.clip(1-ad/6,0,1)
    q=neted(neted(q,[.5]*8),(.5,-.52)*8)
    gata(('Nucleus accumbens',sd),m,q);print('accumbens',sd,'mutat cel mult',np.linalg.norm(q-p,axis=1).max().round(2),'mm')
pickle.dump(OUT,open(W+'out/rep_zzzzzz_y_hotare.pkl','wb'));print(len(OUT))
