# Volumul pentru sectiuni: creierul ex vivo la 0,5 mm (mozaicuri WebP) + etichete la 0,5 mm. Se ruleaza dupa pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import json,gzip,io,time
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates,gaussian_filter,distance_transform_edt as edt
from PIL import Image
X=W+'ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
D=json.loads(open(W+'site/data/atlas.json',encoding='utf8').read())['structuri'];ID={(e['la'],e['s']):i+1 for i,e in enumerate(D)};SD={'l':'s','r':'d','m':'','v':'v'}
org=np.array([-72.,-107.5,-69.]);dim=(289,369,305);st=.5 # x,y,z
C=np.load(X+'crop.npy');B4=np.load(X+'A400.npy');O4=B4[:3,3]+.4*C[::-1,0]
gx,gy,gz=[org[i]+st*np.arange(dim[i]) for i in range(3)]
def samp(f,order=1,mode='constant'): # camp pe grila 0,4 decupata -> grila 0,5 (z,y,x)
    out=np.empty((dim[2],dim[1],dim[0]),f.dtype if order==0 else np.float32);yy,xx=np.meshgrid((gy-O4[1])/.4,(gx-O4[0])/.4,indexing='ij')
    for k,z in enumerate((gz-O4[2])/.4):
        z0=max(int(z)-2,0);s=np.asarray(f[z0:z0+6]);
        if s.shape[0]<2: out[k]=0;continue
        out[k]=map_coordinates(s.astype(np.float32) if order else s,[np.full(yy.shape,z-z0),yy,xx],order=order,mode=mode)
    return out
m=np.load(X+'m400.npy',mmap_mode='r')[tuple(slice(*c) for c in C)];T4=np.load(X+'T.npy',mmap_mode='r');n4=np.load(X+'n400.npy',mmap_mode='r')
N=samp(n4);M=samp(m);T5=samp(T4,0)
w4=gaussian_filter((T5==4).astype(np.float32),3);N=N*(1-w4)+w4*(M-98)/42;del w4 # in trunchi normalizarea pe emisfere lasa o treapta pe linia mediana
g=np.where(M>58,np.clip(74+N*92,26,250),np.clip((M-44)*1.6,0,26)).astype(np.float32);say('gri')
L=np.zeros(N.shape,np.uint16)
P=lambda f:pickle.load(open(W+'out/b_'+f+'.pkl','rb'))
lab=lambda r:ID[(r['la']+(')' if r['la'].count('(')>r['la'].count(')') else ''),SD[r['side']])]
def upl(mask,A,sig=.7): # masca -> camp neted pe grila 0,5, doar in cutia ei
    q=np.argwhere(mask);lo=np.maximum(np.ceil((ap(A,q).min(0)-2-org)/st),0).astype(int);hi=np.minimum(np.floor((ap(A,q).max(0)+2-org)/st)+1,dim).astype(int)
    if (hi<=lo).any(): return None
    q0=np.maximum(q.min(0)-4,0);sub=gaussian_filter(np.pad(mask[tuple(slice(a,b+5) for a,b in zip(q0,q.max(0)))].astype(np.float32),2),sig);iv=np.linalg.inv(A);z,y,x=np.meshgrid(gz[lo[2]:hi[2]],gy[lo[1]:hi[1]],gx[lo[0]:hi[0]],indexing='ij')
    return (slice(lo[2],hi[2]),slice(lo[1],hi[1]),slice(lo[0],hi[0])),map_coordinates(sub,(ap(iv,np.stack([x,y,z],-1).reshape(-1,3))-q0+2).T,order=1).reshape(z.shape)
def solid(r): # voxelii din interiorul unei suprafete inchise (paritate pe raze z)
    v=(ap(Ti,r['v'])-org)/st;f=r['f'];lo=np.maximum(np.floor(v.min(0)),0).astype(int);hi=np.minimum(np.ceil(v.max(0)).astype(int)+1,dim);sh=(hi-lo)[::-1]
    if (sh<=0).any(): return None
    d=np.zeros((sh[0]+1,sh[1],sh[2]),np.int16);t=v[f]-lo;mn=np.ceil(t[...,:2].min(1)-1e-3).astype(int);mx=np.floor(t[...,:2].max(1)+1e-3).astype(int)
    for w in range(int((mx-mn).max(initial=0)[0] if 0 else (mx-mn)[:,0].max())+1):
        for h in range(int((mx-mn)[:,1].max())+1):
            px=mn[:,0]+w;py=mn[:,1]+h;ok=(px<=mx[:,0])&(py<=mx[:,1])&(px>=0)&(py>=0)&(px<sh[2])&(py<sh[1])
            if not ok.any(): continue
            a,b,c=t[ok,0],t[ok,1],t[ok,2];x=px[ok]+1.3e-4;y=py[ok]+2.7e-4;de=(b[:,1]-c[:,1])*(a[:,0]-c[:,0])+(c[:,0]-b[:,0])*(a[:,1]-c[:,1]);de=np.where(np.abs(de)<1e-9,1e-9,de)
            u=((b[:,1]-c[:,1])*(x-c[:,0])+(c[:,0]-b[:,0])*(y-c[:,1]))/de;v2=((c[:,1]-a[:,1])*(x-c[:,0])+(a[:,0]-c[:,0])*(y-c[:,1]))/de;i=(u>=0)&(v2>=0)&(u+v2<=1);zz=u*a[:,2]+v2*b[:,2]+(1-u-v2)*c[:,2];k=np.clip(np.ceil(zz[i]),0,sh[0]).astype(int);np.add.at(d,(k,py[ok][i],px[ok][i]),1)
    return (slice(lo[2],hi[2]),slice(lo[1],hi[1]),slice(lo[0],hi[0])),(np.cumsum(d,0)[:-1]%2)==1
# 1. substanta alba si cenusie
wm=samp(np.load(X+'wm.npy',mmap_mode='r').astype(np.float32) if 0 else np.load(X+'wm.npy').astype(np.float32))>.5;gm=samp(np.load(X+'gm.npy').astype(np.float32))>.5;h5=samp(np.load(X+'h.npy',mmap_mode='r'),0)
bs=P('bs');cb=P('cbl2')
for r in bs:
    if r['key']=='wm': L[wm&(h5==(1 if r['side']=='l' else 2))&(T5!=3)&(T5!=4)]=lab(r)
say('alba');cx=P('cortex');pv=np.concatenate([ap(Ti,r['v'][::2]) for r in cx]);pl=np.concatenate([np.full(len(r['v'][::2]),lab(r)) for r in cx]);ph=np.concatenate([np.full(len(r['v'][::2]),1 if r['side']=='l' else 2) for r in cx])
gm&=~wm&(M>60)&(T5!=3)&(T5!=4)
for q in(1,2):
    i=np.argwhere(gm&(h5==q));k=ph==q;d,j=cKDTree(pv[k]).query(i[:,::-1]*st+org,distance_upper_bound=4.5,workers=4);ok=np.isfinite(d);i=i[ok];L[tuple(i.T)]=pl[k][j[ok]]
say('cortex')
E=np.load(X+'suit.npz');K=[str(x) for x in E['k']];LL=E['L'];mm=(LL>0)&(LL<29);j=edt(~mm,return_distances=False,return_indices=True);iv=np.linalg.inv(E['A'])
c=np.argwhere((T5==3)&(M>66));p=np.clip(np.round(ap(iv,c[:,::-1]*st+org)).astype(int),0,np.array(LL.shape)-1);k=LL[tuple(j[:,p[:,0],p[:,1],p[:,2]])];nm={}
for l in open(W+'scripts/names1.txt',encoding='utf8'):
    if l[0]=='C': a=l.rstrip('\n').split('|');nm[a[1]]=a[3]
lut=np.array([0]+[ID.get((nm[x.split('|')[0]],SD[x.split('|')[1]]),0) for x in K]);L[tuple(c.T)]=lut[k]
o2=np.load(X+'cb_org.npy');A2=np.load(X+'A200.npy');OO=A2[:3,3]+.2*o2[::-1];cw=np.load(X+'cb_wm.npy');f=(c[:,::-1]*st+org-OO)/.2;fi=np.round(f).astype(int);ok=((fi>=0)&(fi<np.array(cw.shape)[::-1])).all(1);w=np.zeros(len(c),bool);w[ok]=cw[tuple(fi[ok][:,::-1].T)];del cw
wid=[lab(r) for r in cb if r['key']=='wm'][0];L[tuple(c[w].T)]=wid;say('cerebel')
# 2. suprafete inchise: trunchi, apoi nuclei si ventriculi, de la mare la mic
prio=[r for r in bs if r['key']!='wm']
V,A=vol('tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz')
best=np.full(L.shape,.35,np.float32)
for r in prio:
    b,f=upl(V==int(r['key']),A);f=f+.05*(T5[b]==4);u=(f>best[b])&(M[b]>58)&((T5[b]==4)|(f>.6));L[b][u]=lab(r);best[b][u]=f[u]
del best
R=[r for q in('sub','ex','cbl2','allen','hip') if os.path.exists(W+f'out/b_{q}.pkl') for r in P(q) if r['g'] in('bg','am','hp','th','di','hy','bn','cbn','ve','wc') and r.get('vol') and 'f' in r]
seen={}
for r in R: seen[(r['la'],r['side'])]=r # ultima sursa castiga
for q in('cbl','z'):
    for r in P(q):
        if r['g'] in('bg','di','cbn','ve') and 'f' in r and 'hypophysis' not in r['la'] and (r['la'],r['side']) not in seen and (r['la'],SD[r['side']]) in ID: seen[(r['la'],r['side'])]=dict(r,vol=r.get('vol') or 100)
asc={e['id'] for e in D if e.get('asc')}
reg=lambda r:'regio' in r['la'] and r['g']=='hy' # regiunile hipotalamusului raman dedesubt, nucleii se scriu peste ele
R=[r for r in seen.values() if reg(r) or D[lab(r)-1]['id'] not in asc];R.sort(key=lambda r:(not reg(r),-r['vol']))
for r in R:
    s=solid(r)
    if s is None: continue
    b,i=s
    if r['g'] in('hp','am','th'): i=i&(M[b]>58)
    L[b][i]=lab(r)
say('nuclei',len(R))
# 3. scriere
# netezirea limitelor dintre etichete: vot majoritar 3x3x3, repetat
from scipy.ndimage import binary_closing,binary_fill_holes,uniform_filter
def vot(L,n=2):
    for _ in range(n):
        e=np.zeros(L.shape,bool)
        for a in range(3):
            q=np.diff(L.astype(np.int32),axis=a)!=0;i=[slice(None)]*3;i[a]=slice(0,-1);e[tuple(i)]|=q;i[a]=slice(1,None);e[tuple(i)]|=q
        e[[0,-1]]=0;e[:,[0,-1]]=0;e[:,:,[0,-1]]=0
        for part in np.array_split(np.argwhere(e),24):
            z,y,x=part.T;V=np.stack([L[z+a,y+b,x+c] for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1)],1);c=np.zeros(V.shape,np.uint8)
            for k in range(27): c+=(V==V[:,k:k+1])
            c[:,13]+=2;L2=V[np.arange(len(V)),c.argmax(1)];part_=(z,y,x);yield_.append((part_,L2))
        for q,v in yield_: L[q]=v
        yield_.clear()
yield_=[]
mici=np.bincount(L.ravel());fix=mici[L]<1500;L0=L.copy();vot(L);L[fix]=L0[fix];del L0,fix;say('vot') # structurile foarte mici raman neatinse
tis=(T5>0)&((T5!=4)|(gz[:,None,None]>-55));dg=edt(L==0)*st;g[(dg>3)|~tis]=0;g[(L>0)&(g<8)&~np.isin(L,[ID[(e['la'],e['s'])] for e in D if e['g']=='ve'])]=70
cl=np.pad(g>25,12)[::2,::2,::2];cl=edt(edt(~cl)<=5)>5.5;cl=np.kron(cl,np.ones((2,2,2),bool))[12:12+g.shape[0],12:12+g.shape[1],12:12+g.shape[2]];g[cl]=np.maximum(g[cl],21);del cl # lichidul din santuri si ventriculi ramane negru, nu gol
u=g.astype(np.uint8);cols=6;rows=int(np.ceil(dim[2]/cols/9));per=cols*rows;tot=0
import glob
for f in glob.glob(W+'site/data/irm*'): os.remove(f)
nf=0
for k in range(0,dim[2],per):
    im=np.zeros((rows*dim[1],cols*dim[0]),np.uint8)
    for q in range(min(per,dim[2]-k)): y,x=divmod(q,cols);im[y*dim[1]:(y+1)*dim[1],x*dim[0]:(x+1)*dim[0]]=u[k+q]
    Image.fromarray(im).convert('RGB').save(W+f'site/data/irm-{nf}.webp',quality=int(os.environ.get('Q','62')),method=5);tot+=os.path.getsize(W+f'site/data/irm-{nf}.webp');nf+=1
b=L.astype('<u2').tobytes();b=np.frombuffer(b,np.uint8).reshape(-1,2).T.tobytes();z=gzip.compress(b,9,mtime=0);open(W+'site/data/etichete.bin','wb').write(z)
json.dump(dict(dim=list(dim),org=org.tolist(),pas=st,col=cols,rand=rows,fis=nf,marime=tot+len(z)),open(W+'site/data/irm.json','w'));np.save(X+'L5.npy',L);np.save(X+'g5.npy',u);say('irm MB',tot/1e6,nf,'etichete MB',len(z)/1e6,len(np.unique(L))-1)
ar=set(np.unique(L).tolist());lack=[e['id'] for i,e in enumerate(D) if e['g'] in('bg','am','hp','th','di','hy','bn','cbn','ve','cxf','cxp','cxt','cxo','cxi','cxl','cbl') and i+1 not in ar];print('fara voxeli',lack)
