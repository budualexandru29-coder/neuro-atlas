# Structuri profunde redesenate pe creierul ex vivo (0,4 mm; dintatul la 0,2 mm), pornind de la etichetele MNI -> out/b_ex.pkl
import sys;sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
import time
from scipy.ndimage import label,distance_transform_edt as edt,binary_opening as opn,binary_closing as clo,generate_binary_structure as gbs,map_coordinates
X=W+'ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=np.load(X+'crop.npy');C0=C[:,0];n=np.load(X+'n400.npy',mmap_mode='r');m=np.load(X+'m400.npy',mmap_mode='r')[tuple(slice(*c) for c in C)];TT=np.load(X+'T.npy',mmap_mode='r');B4=np.load(X+'A400.npy')
O=B4[:3,3]+.4*C0[::-1] # MNI al voxelului 0 (x,y,z)
def box(mask,A,pad): # cutia in grila 0,4 pentru o masca de 1 mm
    p=ap(A,np.argwhere(mask));lo=np.floor((p.min(0)-pad-O)/.4).astype(int)[::-1];hi=np.ceil((p.max(0)+pad-O)/.4).astype(int)[::-1]+1
    return tuple(slice(max(a,0),min(b,s)) for a,b,s in zip(lo,hi,n.shape))
def up(mask,A,b,sig=.6): # camp 0..1 neted in cutie
    I=np.linalg.inv(A);f=gaussian_filter(mask.astype(np.float32),sig);g=[O[2-a]+.4*np.arange(b[a].start,b[a].stop) for a in range(3)];z,y,x=np.meshgrid(*g,indexing='ij')
    q=ap(I,np.stack([x,y,z],-1).reshape(-1,3)).T;return map_coordinates(f,q,order=1).reshape(z.shape)
def surf(f,b,lvl=.5,tri=.35,it=6,step=.4,org=None):
    f=np.pad(f,2);v,t,_,_=marching_cubes(f,lvl);v=taubin(v,t,it);p=(v-2)[:,::-1]*step+(O+.4*np.array([b[2].start,b[1].start,b[0].start]) if org is None else org);vol_=float((f>lvl).sum()*step**3);v=mni(p)
    ar=np.linalg.norm(np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]]),axis=1).sum()/2;v,t=simp(v,t,max(400,ar/tri));return v,t,vol_
def lcc(q,frac=0):
    l,k=label(q);s=np.bincount(l.ravel());s[0]=0;return l==s.argmax() if not frac else (s>frac*s.max())[l]
V,A=vol('tpl-MNI152NLin2009cAsym_atlas-MASSP20_res-1_dseg.nii.gz');S,As=vol('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz')
def put(src,key,side,r,fid='S'): add(src,key,side,r[0],r[1],fid,vol=r[2]);out[-1]['src']='E';say(key,side,round(r[2]),len(r[1]))
if 1:
    for s,(cd,pt,ac,cl,pe) in(('l',(1,38,40,30,11)),('r',(2,39,41,31,12))):
        al=np.isin(V,[cd,pt,ac,pe,pe-2]);b=box(al,A,5);N=gaussian_filter(np.asarray(n[b]).astype(np.float32),.8);F={k:up(V==k,A,b) for k in(cd,pt,ac)};pal=up(np.isin(V,[pe,pe-2]),A,b);vent=np.asarray(m[b])<66
        din={k:edt(F[k]>=.5)*.4-edt(F[k]<.5)*.4 for k in F};own=np.stack([din[k] for k in(cd,pt,ac)]).argmax(0)
        for i,(k,key) in enumerate(((cd,'caudate'),(pt,'putamen'),(ac,'nucleus-accumbens'))):
            lim,tr={'caudate':(-1.2,.6),'putamen':(-1.2,.5),'nucleus-accumbens':(-.8,.5)}[key];q=(din[k]>lim)&(N>tr)&(own==i)&(pal<.5)&~vent;q|=(din[k]>1.6)&~vent&(N>.15);q=clo(q,gbs(3,1),iterations=1)&~vent&(own==i);q=lcc(opn(q,gbs(3,1),iterations=2));q=lcc(clo(q,gbs(3,1),iterations=2)&~vent&(own==i));st=q if i==0 else st|q;put('M',key,s,surf(gaussian_filter(q.astype(np.float32),1.),b))
        fp={k:up(V==k,A,b) for k in(pe,pe-2)};dp={k:edt(fp[k]>=.5)*.4-edt(fp[k]<.5)*.4 for k in fp};op=np.stack([dp[pe],dp[pe-2]]).argmax(0)
        for i,(k,key) in enumerate(((pe,'globus-pallidus-externa'),(pe-2,'globus-pallidus-interna'))):
            q=(op==i)&~st&(((dp[k]>-1.)&(N<.06))|(dp[k]>.9));q=lcc(opn(q,gbs(3,1),iterations=2));put('M',key,s,surf(gaussian_filter(q.astype(np.float32),1.3),b))
        put_=edt(~st)*.4;bp=b
        # claustru: foaie luminoasa intre capsula externa si extrema
        b=box(V==cl,A,4);N=np.asarray(n[b]).astype(np.float32);f=up(V==cl,A,b);d=edt(f<.35)*.4;th_=gaussian_filter(N,.6)-gaussian_filter(N,4);ins=np.asarray(np.load(X+'aseg400.npy',mmap_mode='r')[tuple(slice(b[a].start+C0[a],b[a].stop+C0[a]) for a in range(3))])
        near=edt(f>=.35)*.4-edt(f<.35)*.4;dst=np.full(n.shape,9.,np.float32);dst[bp]=put_;gmc=np.asarray(np.load(X+'gm.npy',mmap_mode='r')[b])&(gaussian_filter(N,1.)>.62);q=(near>-3.2)&(dst[b]>.7)&(dst[b]<4.6)&(th_>.012)&(N>.06)&~gmc;q&=~opn(q,gbs(3,1),iterations=4)&~np.isin(ins,(3,42,12,51));q=lcc(clo(q,gbs(3,1),iterations=2),.15);put('M','claustrum',s,surf(gaussian_filter(q.astype(np.float32),.8),b,.42))
    # ventriculi: lichid (intunecat) langa eticheta aseg
    for key in [k for s_,k in NM if s_=='A']:
        ro=NM[('A',key)]
        if ro[2]!='ve' or 'plex' in ro[0].lower(): print('sar',key,ro);continue
        p=key.split('/')
        for q_,s in zip(p,'lr' if len(p)>1 else 'm'):
            mk=np.isin(S,[int(x) for x in q_.split(',')]);b=box(mk,As,5);f=up(mk,As,b);near=edt(f>=.5)*.4-edt(f<.5)*.4;fl=np.asarray(m[b])<66
            q=(near>(-2.6 if s!='m' else -1.2))&fl;q=clo(q,gbs(3,1),iterations=2);q|=(near>.6)&fl;q=lcc(q);
            if s!='m':
                x=O[0]+.4*np.arange(b[2].start,b[2].stop);q&=(x<.2 if s=='l' else x>-.2)[None,None]
            q=opn(q,gbs(3,1));q=lcc(q);put('A',key,s,surf(gaussian_filter(q.astype(np.float32),.9),b))
out=[r for r in out if 'laustrum' not in r['la']] # claustrul ex vivo iese incomplet (~150 mm3), ramane cel din MASSP
pickle.dump(out,open(W+'out/b_ex.pkl','wb'));say(len(out))
