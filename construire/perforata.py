# Substanta perforata anterioara: tesutul cenusiu de sub putamen, nucleul accumbens si nucleii bazali, intre trigonul olfactiv, tractul optic, uncus si limen insulae,
# pe unde intra arterele striate laterale. Pe scanare se vad acolo gaurile vaselor. Atlasul scoartei nu o are: in stanga o trecea la aria subcalosa, in dreapta la girusurile orbitale.
# -> out/perforata.npz (masca la 0,5 mm pentru sectiuni si ce ramane dedesubt), out/rep_zzzzz_perforata.pkl (forma 3D si scoarta fara fasia aceea)
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba'];import os,json,gzip,re
from common import *
from scipy.ndimage import distance_transform_edt as edt,gaussian_filter as gf,label,binary_opening,binary_closing
D='/home/user/neuro-atlas/data/';q=json.load(open(D+'irm.json'));X,Y,Z=q['dim'];O=np.array(q['org'],float);N=X*Y*Z;b=np.frombuffer(gzip.decompress(open(os.environ.get('ETI',D+'etichete.bin'),'rb').read()),np.uint8);L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
ID=['']+[s['id'] for s in json.load(open(D+'atlas.json'))['structuri']];NR={k:i for i,k in enumerate(ID)};g5=np.load(W+'ex/g5.npy').astype(np.float32);gm=gf(g5,.5)
ZI=slice(int((-32-O[2])*2),int((4-O[2])*2));YI=slice(int((-14-O[1])*2),int((20-O[1])*2));SL=(ZI,YI,slice(None));A=L[SL];g=gm[SL]
zz=(O[2]+.5*np.arange(Z))[ZI][:,None,None];yy=(O[1]+.5*np.arange(Y))[YI][None,:,None];xx=(O[0]+.5*np.arange(X))[None,None]
et=lambda r:np.array([i for i,k in enumerate(ID) if i and re.search(r,k)])
def fata(ax,c): # marginea din spate a trigonului olfactiv si a girusurilor orbitale, citita pe feliile coronale si pe tavanul cisternei
    return np.full(np.shape(ax),6.3) if c=='s' else np.interp(ax,[9,11.5,13.5,16,20,24.5,30],[7.3,7.2,5.8,4.4,4.2,6.6,7.5])
CONTUR={'s':[(9,7),(13,6.7),(17,6.7),(21,6.7),(24.5,6.6),(26,5.2),(24.5,2.8),(22,.6),(19,-.6),(16.5,-2),(14.8,-3.3),(13,-2.1),(11,-.3),(9.3,1.3),(8,3.4),(8,5.3)],
 'd':[(8.6,7.3),(11.6,7.7),(14,6.2),(16,4.8),(18,4.5),(20,4.5),(22.5,5.8),(24.6,6.2),(25.2,4.6),(24.3,2.6),(22,.5),(19.5,-.5),(17.5,-1.8),(15.6,-3.1),(13.5,-1.7),(11.6,0),(10,1.8),(8.6,3.9),(8,5.6)]}
med=lambda y:np.interp(y,[3.5,5.5],[8.3,10.]) # spre linia mediana: bandeleta diagonala si aria subcalosa
if __name__=='__main__':
    APS=np.zeros(A.shape,np.uint8);REST=np.zeros(A.shape,np.uint8) # APS: 1 stanga, 2 dreapta; REST: 1 substanta innominata, 2 uncus, 3 lichid/vas
    ap_=et('^(arteri|rami|ramus|circulus|vena|chiasma|tractus-opt|bulbus|nervus)')
    csf=((A==0)|np.isin(A,ap_))&(g<62);l,_=label(csf);c=np.bincount(l.ravel());c[0]=0;csf=l==c.argmax();d,ix=edt(~csf,return_indices=True,sampling=.5);kz=np.arange(A.shape[0])[:,None,None];
    sus_=np.zeros(csf.shape,bool);jos_=sus_.copy()
    for i in range(1,15): sus_[:-i]|=csf[i:]
    for i in range(1,6): jos_[i:]|=csf[:-i]
    sub=~sus_&(((kz-ix[0])*.5>=.45*d)|jos_) # deasupra cisternei; ce este sub cisterna este uncusul
    for n,c in enumerate('sd'):
        ax=xx*(-1 if c=='s' else 1);E=et(f'^(area-subcallosa|gyri-orbitales|sulcus-olfactorius|substantia-alba-basalis.*|substantia-alba-lobi-frontalis.*|substantia-alba-hemispherii.*)-{c}$')
        cx=et(f'^(area-subcallosa|gyri-orbitales|sulcus-olfactorius)-{c}$');MD=med(yy)
        R=(ax>MD)&(ax<30)&(yy>-3.1)&(yy<fata(ax,c))&(zz<-9.5)&(zz>-26)
        e=R&np.isin(A,E);t=e&(g>=60);E2=et(f'^(putamen|nucleus-accumbens|nuclei-cholinergici.*|capsula-externa.*|fasciculus-uncinatus.*|corpus-amygdaloideum)-{c}$');sus=R&np.isin(A,E2)&(ax<24.5)&(yy>-2.6)&(g>=60)&sub&(d<=1.1) # nucleii nu ating suprafata: primul milimetru este substanta perforata
        adanc=np.interp(yy,[1.5,4.5],[2.4,6.]);m=(t&sub&(d<=adanc))|sus;m=binary_closing(m,iterations=2)&(m|(R&(g>=60)&(np.isin(A,E)|np.isin(A,E2))));UP=globals().setdefault('UP',{});UP[c]=m
        un=R&np.isin(A,cx)&~sub&(g>=60)&(zz<-13);APS[m]=n+1
        # aria subcalosa/girusurile orbitale ramase in regiune
        r=(ax>MD)&(ax<31)&(yy>-14)&(yy<fata(ax,c))&(zz<-6)&(zz>-26)&np.isin(A,cx)&~m
        REST[r]=1;REST[r&un]=2;REST[r&(g<60)]=3
        print(c,'APS mm3',m.sum()/8,'innominata',(REST[r]==1).sum()/8,'uncus',(REST[r]==2).sum()/8,'lichid',(REST[r]==3).sum()/8,[(ID[k],round(v/8,1)) for k,v in zip(*np.unique(A[m],return_counts=True))])
        m2=(ax>MD)&(yy>=fata(ax,c))&(yy<11)&(ax<31)&(zz<-11)&np.isin(A,et(f'^area-subcallosa-{c}$'));REST[m2]=np.where((ax<22)|(zz<-19),4,5)*np.ones(A.shape,int)[m2] if 0 else (np.broadcast_to(np.where(ax<22,4,5),A.shape)[m2]) # inaintea ei: trigonul olfactiv si limen insulae
    # bucatile mici desprinse trec la ce au in jur
    for n in(1,2):
        l,k=label(APS==n,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0;mic=(s<s.max())[l]&(APS==n);REST[mic]=1;APS[mic]=0
    np.savez_compressed(W+'out/perforata.npz',aps=APS,rest=REST,o=[O[0],O[1]+YI.start*.5,O[2]+ZI.start*.5])
    V=L.copy();P=V[SL];T_=['nervus-ischiadicus-s','nervus-ischiadicus-d'];P[APS==1]=NR[T_[0]];P[APS==2]=NR[T_[1]]
    for k,v in{1:'ligamentum-denticulatum-s',2:'adenohypophysis',3:'truncus-brachiocephalicus',4:'sulcus-olfactorius-s',5:'sulcus-circularis-insulae-pars-anterior-s'}.items(): P[REST==k]=NR[v]
    np.save('/tmp/aps/L.npy',V)
def finala(la,sd,pana='rep_zzzzz_perforata'): # ultima varianta a unei piese inaintea acestui pas
    import glob;r=None
    for p in('cortex','bs','ex','cbl2','allen','hip','sub','cbl','tracts','cord','z','tal'):
        f=W+f'out/b_{p}.pkl'
        if r is None and os.path.exists(f):
            for x in pickle.load(open(f,'rb')):
                if x['la'].replace(')','')==la and x['side']==sd: r=dict(x);break
    for f in sorted(glob.glob(W+'out/rep_*.pkl')):
        if os.path.basename(f)>=pana: break
        m=pickle.load(open(f,'rb')).get((la,sd))
        if m is not None: r={**{k:x for k,x in r.items() if k not in('v','f','n','ao','lim','dist')},**m}
    return r
def taie(v,f,at,phi): # taie exact pe phi=0; intoarce cele doua parti (phi<=0, phi>0) cu atributele interpolate
    v=np.asarray(v,float);f=np.asarray(f,np.int64);phi=np.where(np.abs(phi)<1e-4,1e-4,phi);s=phi>0;V=[v];AT={k:[np.asarray(a,float)] for k,a in at.items()};nou={};n=len(v);P=[[],[]]
    def mij(a,b):
        nonlocal n
        k=(min(a,b),max(a,b))
        if k not in nou:
            a,b=k;t=phi[a]/(phi[a]-phi[b]);V.append((v[a]+t*(v[b]-v[a]))[None])
            for q in AT.values(): q.append((q[0][a]+t*(q[0][b]-q[0][a]))[None])
            nou[k]=n;n+=1
        return nou[k]
    for t in f:
        q=s[t]
        if q.all() or not q.any(): P[int(q[0])].append(t);continue
        i=int(np.flatnonzero(q==(q.sum()==1))[0]);a,b,c=t[i],t[(i+1)%3],t[(i+2)%3];x,y=mij(a,b),mij(a,c);P[int(s[a])].append((a,x,y));P[int(s[b])]+=[(x,b,c),(x,c,y)]
    V=np.concatenate(V);AT={k:np.concatenate(a) for k,a in AT.items()};o=[]
    for p in P:
        p=np.asarray(p,np.int64).reshape(-1,3);u,i=np.unique(p,return_inverse=True);o.append(dict(v=V[u],f=i.reshape(-1,3),**{k:a[u] for k,a in AT.items()}))
    return o
def uneste(*L_): # lipeste piese cu varfuri comune
    L_=[x for x in L_ if len(x['f'])];o=np.r_[0,np.cumsum([len(x['v']) for x in L_])];v=np.concatenate([x['v'] for x in L_]);f=np.concatenate([x['f']+a for x,a in zip(L_,o)]);_,ix,iv=np.unique(np.round(v,2),axis=0,return_index=True,return_inverse=True);iv=iv.ravel();f=iv[f];f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]
    return dict(v=v[ix],f=f,**{k:np.concatenate([np.asarray(x[k]) for x in L_])[ix] for k in L_[0] if k not in('v','f')})
if __name__=='__main__':
    s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
    from scipy.ndimage import zoom,map_coordinates as mc
    R={'noi':[]};NOTA='Zona de la baza creierului prin care intră arterele striate laterale, care hrănesc nucleii bazali și capsula internă. Se află între trigonul olfactiv, chiasma optică și uncus.'
    for n,c in enumerate('sd'):
        sd='lr'[n];sg=-1 if c=='s' else 1;M=APS==n+1;w=np.argwhere(M);a,b_=w.min(0)-6,w.max(0)+7;B=M[tuple(slice(i,j) for i,j in zip(a,b_))];o0=np.array([O[0],O[1]+YI.start*.5,O[2]+ZI.start*.5])+a[::-1]*.5
        F_=zoom(gf(B.astype(np.float32),.8),2.5,order=1,grid_mode=False);H=.5*(np.array(B.shape)-1)/(np.array(F_.shape)-1);U=F_>.42;hh=.2
        # forma: conturul zonei (citit pe scanare), fata de jos = tavanul cisternei la 0,2 mm, fata de sus = baza nucleilor
        from PIL import Image,ImageDraw
        from scipy.interpolate import splprep,splev
        C_=np.array(CONTUR[c],float);k_,_=splprep([np.r_[C_[:,0],C_[0,0]],np.r_[C_[:,1],C_[0,1]]],s=.25,per=1);e_=np.array(splev(np.linspace(0,1,400),k_)).T;hh=.2;x0,y0=8.,-6.;nx,ny=110,76
        im=Image.new('1',(nx*4,ny*4));ImageDraw.Draw(im).polygon([tuple((w_-[x0,y0])/hh*4+2) for w_ in e_],fill=1);zo=np.asarray(im.resize((nx,ny),Image.BOX) if 0 else im)[2::4,2::4]
        XX,YY=np.meshgrid(x0+hh*np.arange(nx),y0+hh*np.arange(ny));OU=np.array([-98.05,-134.05,-72.05]);UU=np.load(W+'ex/u200.npy',mmap_mode='r');i3=lambda v,a_:int(round((v-OU[a_])/.2));z0=-27.;xs=[i3(v*sg,0) for v in x0+hh*np.arange(nx)]
        Q=np.asarray(UU[i3(z0,2):i3(-9.,2),i3(y0,1):i3(y0,1)+ny,min(xs):max(xs)+1]).astype(np.float32);Q=Q[:,:,::sg];Q*=200/np.percentile(Q,99);Q=gf(Q,.8);l,_=label(Q<75);s=np.bincount(l.ravel());s[0]=0;cs=l==s.argmax();ny_=Q.shape[0];tp=np.where(cs.any(0),ny_-1-cs[::-1].argmax(0),-1);hb=np.where(tp>=0,z0+tp*.2+.1,np.nan)
        from scipy.ndimage import median_filter
        bun=np.isfinite(hb)&zo;d_,ix_=edt(~bun,return_indices=True);h0=np.where(bun,hb,0)[tuple(ix_)];md=median_filter(h0,11,mode='nearest');h0=np.clip(h0,md-.5,md+.7);wm=lambda a_,s_:gf(a_*zo,s_)/np.maximum(gf(zo.astype(float),s_),1e-6);jo=wm(h0,1.6)
        jz_=np.round((YY-(O[1]+YI.start*.5))*2).astype(int);jx_=np.round((XX*sg-O[0])*2).astype(int);col=M[:,jz_,jx_];kk=np.arange(M.shape[0])[:,None,None];su=np.where(col.any(0),np.where(col,kk,-1).max(0),-1);su_=np.where(su>=0,O[2]+(ZI.start+su)*.5+.25,np.nan);bu=np.isfinite(su_)&zo;d_,ix_=edt(~bu,return_indices=True);sz=wm(median_filter(np.where(bu,su_,0)[tuple(ix_)],13),4.);sz=np.maximum(sz,jo+1.)
        ed=edt(zo)*hh;r_=np.clip(1-np.clip(ed/.9,0,1),0,1);g_=np.sqrt(np.clip(1-r_**2,0,1));mij=np.minimum(jo+.75,(jo+sz)/2);sz=mij+(sz-mij)*g_;jo=mij-(mij-jo)*np.maximum(g_,.55)
        nz=int((sz[zo].max()-jo[zo].min())/hh)+20;o0=np.array([x0,y0,jo[zo].min()-10*hh]);zg=(o0[2]+hh*np.arange(nz))[:,None,None];U=(zg>=jo)&(zg<=sz)&zo;U=np.pad(U,6);o0=o0-6*hh;print(c,'grosime',np.percentile((sz-jo)[zo],[5,50,95]).round(2),'volum',(U.sum()*hh**3).round(1))
        q=plasa(U,np.asarray(o0),hh,.25,.12,3600)
        q['v']=np.asarray(q['v'],float)*[sg,1,1]
        if sg<0: q['f']=np.asarray(q['f'])[:,::-1]
        v=ap(T,np.asarray(q['v'],float));R['noi'].append(dict(src='E',key='APS',side=sd,ro='Substanță perforată anterioară',la='Substantia perforata anterior',g='bg',c='#b08aa6',fid='S',vol=round(float(M.sum()/8)),nota=NOTA,ao=None,v=np.asarray(v,np.float32),f=q['f'],n=None))
        ax=lambda P:P[:,0]*sg
        zona=lambda P:np.minimum.reduce([ax(P)-med(P[:,1]),fata(ax(P),c)-P[:,1],30-ax(P),-10.5-P[:,2]])
        X_={};tot=0
        for la in('Area subcallosa','Gyri orbitales','Sulcus olfactorius'):
            r=finala(la,sd);at={k:r[k] for k in('n','ao') if r.get(k) is not None};P=ap(Ti,np.asarray(r['v'],float));k,x=taie(r['v'],r['f'],at,zona(P));t=x['v'][x['f']];ar=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2;print(c,la,'scos',round(ar,1),'mm2');X_[la]=k
        if c=='s': # bucata dinaintea ei trece de la aria subcalosa la santul olfactiv si la limen insulae
            k=X_['Area subcallosa'];at={q_:k[q_] for q_ in('n','ao')};P=ap(Ti,k['v']);k,x=taie(k['v'],k['f'],at,np.minimum(ax(P)-10,-10.5-P[:,2]));P=ap(Ti,x['v']);so,ci=taie(x['v'],x['f'],{q_:x[q_] for q_ in('n','ao')},ax(P)-22)
            X_['Area subcallosa']=k;X_['Sulcus olfactorius']=uneste(X_['Sulcus olfactorius'],so);r=finala('Sulcus circularis insulae, pars anterior',sd);X_['Sulcus circularis insulae, pars anterior']=uneste({q_:np.asarray(r[q_]) for q_ in('v','f','n','ao')},ci)
        if c=='s': # bucata din operculul orbital, dincolo de santul lateral, era numita planum polare
            r=finala('Planum polare',sd);at={q_:np.asarray(r[q_],float) for q_ in('n','ao')};P=ap(Ti,np.asarray(r['v'],float));k,x=taie(r['v'],r['f'],at,np.minimum.reduce([P[:,0]+37.2,P[:,1]-13,P[:,2]+28]));print('planum polare -> girusuri orbitale, fete',len(x['f']));X_['Planum polare']=k;X_['Gyri orbitales']=uneste(X_['Gyri orbitales'],x)
        for la,x in X_.items(): x=uneste(x);x['n']=x['n']/(np.linalg.norm(x['n'],axis=1,keepdims=True)+1e-9);R[(la,sd)]=x
        # nucleii care ajungeau pana la suprafata urca pana deasupra ei
        top=np.full(M.shape[1:],-99.);kk=np.arange(M.shape[0])[:,None,None];top=np.where(M.any(0),(np.where(M,kk,-1)).max(0),-1);ok=top>=0;h=(O[2]+(ZI.start+top)*.5+.25)
        wt=gf(ok.astype(float),1.);h=gf(np.where(ok,h,0.),1.)/np.maximum(wt,1e-6);jos=np.where(M.any(0),np.where(M,kk,999).min(0),999);jz=O[2]+(ZI.start+jos)*.5-.6
        # si nu ies nici prin scoarta din jur: inaltimea fetei de jos a invelisului (scoarta + substanta perforata), pe o grila de 0,25 mm
        import trimesh
        def puncte(v,f): v=ap(Ti,np.asarray(v,float));m=trimesh.Trimesh(v,np.asarray(f),process=False);return trimesh.sample.sample_surface(m,int(m.area*90),seed=1)[0]
        PZ=[puncte(R['noi'][-1]['v'],R['noi'][-1]['f'])]
        for la in('Area subcallosa','Gyri orbitales','Sulcus olfactorius','Sulcus circularis insulae, pars anterior','Gyrus rectus'):
            r=R.get((la,sd)) or finala(la,sd)
            if r is None: print('lipsa',la);continue
            PZ.append(puncte(r['v'],r['f']))
        PZ=np.concatenate(PZ);PZ[:,0]*=sg;PZ=PZ[(PZ[:,0]>2)&(PZ[:,0]<32)&(PZ[:,1]>-5)&(PZ[:,1]<15)&(PZ[:,2]<-9)&(PZ[:,2]>-27)];zc=np.full((80,120),np.inf);np.minimum.at(zc,(((PZ[:,1]+5)*4).astype(int),((PZ[:,0]-2)*4).astype(int)),PZ[:,2]);are=np.isfinite(zc);dn,ixn=edt(~are,sampling=.25,return_indices=True);zf=np.where(are,zc,0)[tuple(ixn)];zf=gf(median_filter(zf,5),1.);bun=dn<1.6
        for la in('Putamen','Nucleus accumbens','Nuclei cholinergici prosencephali basalis','Globus pallidus lateralis'):
            r=finala(la,sd);P=ap(Ti,np.asarray(r['v'],float));i=np.clip(np.round((P[:,:2]-[O[0],O[1]+YI.start*.5])*2).astype(int),0,[X-1,M.shape[1]-1]);u=ok[i[:,1],i[:,0]]&(P[:,2]>jz[i[:,1],i[:,0]]-1);dz=np.where(u,np.clip(h[i[:,1],i[:,0]]-P[:,2],0,2.2),0);iy=((P[:,1]+5)*4).astype(int);jx=((P[:,0]*sg-2)*4).astype(int);q_=(iy>=0)&(iy<80)&(jx>=0)&(jx<120)&(P[:,2]<-9);iy=np.clip(iy,0,79);jx=np.clip(jx,0,119);e_=zf[iy,jx]+.5-P[:,2];iz=q_&bun[iy,jx]&(e_>0)&(e_<3.2);print(c,la,'iesea din invelis',(iz&(e_>.5)).sum(),'varfuri, max',(e_[iz].max()-.5).round(2) if iz.any() else 0);dz=np.maximum(dz,np.where(iz,e_,0))
            if (dz>.05).sum()==0: print(la,'nu atinge');continue
            from scipy.spatial import cKDTree
            K=cKDTree(P);j=np.flatnonzero(K.query_ball_point(P,2.,return_length=True)>0);d2=dz.copy()
            for q_ in np.flatnonzero(cKDTree(P[dz>.05]).query(P)[0]<2.): e_=K.query_ball_point(P[q_],1.);d2[q_]=max(dz[q_],dz[e_].mean())
            P[:,2]+=d2;print(c,la,'varfuri urcate',(dz>.05).sum(),'max',dz.max().round(2));m={k:r[k] for k in('f','n','ao','lim','dist') if r.get(k) is not None};R[(la,sd)]=dict(v=np.asarray(ap(T,P),np.float32),**m)
    pickle.dump(R,open(W+'out/rep_zzzzz_perforata.pkl','wb'));print([k if k!='noi' else [(x['la'],x['side'],len(x['v'])) for x in v] for k,v in R.items()])
