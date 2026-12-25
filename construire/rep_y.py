# Structuri care lipseau din encefal -> out/rep_y.pkl (cheia `noi`): nucleii pontini, separati direct din creierul scanat la 0,2 mm; formatia reticulara, nucleii parabrahiali si laterodorsal tegmental
# din atlasul Harvard al retelei de trezire (AAN v2, CC0), aduse in spatiul modelului; venele cerebrale profunde, urmarite prin lumenul lor pe acelasi creier scanat
import sys;sys.path.insert(0,'/home/user/w/scripts')
_a=sys.argv[:]
from rep_x import baza,tub,grila,corp,CN,E_
from rep_n import *
from scipy.ndimage import distance_transform_edt as edt
from skimage.graph import route_through_array
import nibabel as nib
sys.argv=_a
X=W+'ex/';A2=np.load(X+'A200.npy');U2=np.load(X+'u200.npy',mmap_mode='r');O2=A2[:3,3]
def bloc(lo,hi): # bucata din creierul scanat (0,2 mm) si originea ei
    a=np.floor((np.asarray(lo)-O2)/.2).astype(int);b=np.ceil((np.asarray(hi)-O2)/.2).astype(int)+1;return np.asarray(U2[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32),O2+a*.2
def tx6(p): # 2009c -> MNI152 (NLin6), pentru atlasul AAN
    global _tr
    import h5py
    if '_tr' not in globals():
        _tr=[]
        with h5py.File(TF+'tpl-MNI152NLin6Asym_from-MNI152NLin2009cAsym_mode-image_xfm.h5') as h:
            G=h['TransformGroup']
            for k in sorted(G,key=int):
                t=G[k]['TransformType'][()][0].decode()
                if 'Composite' in t: continue
                g=lambda a:G[k][a][()] if a in G[k] else G[k][a.replace('Trans','Tran')][()]
                _tr.append((t,g('TransformParameters'),g('TransformFixedParameters')))
    q=np.asarray(p,float)*[-1,-1,1]
    for t,pr,fx in _tr[::-1]:
        if 'Displacement' in t:
            sz=fx[:3].astype(int);D=fx[9:18].reshape(3,3);d=pr.reshape(sz[2],sz[1],sz[0],3);ix=((q-fx[3:6])@D)/fx[6:9];q=q+np.stack([map_coordinates(d[...,c],ix[:,::-1].T,order=1,mode='nearest') for c in range(3)],1)
        else: M=pr[:9].reshape(3,3);c=fx[:3];q=(q-c)@M.T+c+pr[9:12]
    return q*[-1,-1,1]
def teava(P,R,lat=10,pas=.6): # tub inchis de-a lungul unui traseu, in coordonatele corpului: varfuri, triunghiuri, normale
    P=np.asarray(P,float);R=np.broadcast_to(np.asarray(R,float),(len(P),));t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];n=max(int(t[-1]/pas),3);u=np.linspace(0,t[-1],n+1);P=PchipInterpolator(t,P)(u);R=PchipInterpolator(t,R)(u)
    d=unit(np.gradient(P,axis=0));a=np.cross(d[0],[0,0,1.] if abs(d[0,2])<.9 else [1.,0,0]);a/=np.linalg.norm(a);V=[];N_=[];th=np.linspace(0,2*np.pi,lat,endpoint=False)
    for p,q,r in zip(P,d,R): a=a-q*(a@q);a/=np.linalg.norm(a);b=np.cross(q,a);k=np.cos(th)[:,None]*a+np.sin(th)[:,None]*b;V.append(p+k*r);N_.append(k)
    n=len(P);V=np.concatenate(V+[P[:1]-d[:1]*R[0]*.7,P[-1:]+d[-1:]*R[-1]*.7]);N_=np.concatenate(N_+[-d[:1],d[-1:]]);i,j=np.meshgrid(np.arange(n-1),np.arange(lat),indexing='ij');a=(i*lat+j).ravel();b=(i*lat+(j+1)%lat).ravel();F=np.r_[np.c_[a,b,b+lat],np.c_[a,b+lat,a+lat]];j=np.arange(lat);F=np.r_[F,np.c_[np.full(lat,n*lat),(j+1)%lat,j],np.c_[np.full(lat,n*lat+1),(n-1)*lat+j,(n-1)*lat+(j+1)%lat]]
    c=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]);
    if (c*N_[F[:,0]]).sum()<0: F=F[:,::-1]
    return V,F,N_
def slab_(r,tinta): # o retea atat de fina se simplifica in pasi, altfel se opreste prea devreme
    import fast_simplification as fs
    v,f=r['v'].astype(np.float32),r['f'].astype(np.int32)
    for ag in(6,7,8,9):
        if len(f)>1.08*tinta: v,f=fs.simplify(v,f,target_count=tinta,agg=ag)
    d,j=__import__('scipy.spatial',fromlist=['cKDTree']).cKDTree(r['v']).query(v);n=np.asarray(r['n'])[j];return dict(v=v.astype(float),f=f.astype(np.int64),n=n)
def aduna(L):
    k=np.cumsum([0]+[len(a[0]) for a in L]);return dict(v=np.concatenate([a[0] for a in L]),f=np.concatenate([a[1]+q for a,q in zip(L,k)]),n=np.concatenate([a[2] for a in L]))
# puncte citite pe felii coronale la 0,2 mm (x>0 dreapta); raza lumenului in mm
VENE={
'Vena cerebri interna':{'l':([(-1.9,-1.2,6.),(-.9,-3.5,9.8),(-.4,-8,12.8),(-.4,-12,13.3),(-.7,-16,13.9),(-1.5,-20,14.2),(-1.5,-24,13.),(-1.4,-28,9.5),(-1.3,-31,5.2),(-1.,-34,3.2),(-.2,-36.5,2.7),(.4,-39,2.4),(.9,-42,2.6)],[.55,.55,.6,.65,.7,.75,.85,1.,1.1,1.15,1.2,1.2,1.2]),
 'r':([(1.6,-.3,6.2),(.7,-1.3,7.2),(.6,-2.8,9.9),(.6,-4,10.8),(.5,-8,14.2),(.4,-12,15.2),(.5,-16,15.2),(1.2,-20,14.7),(2.6,-24,13.5),(3.,-28,9.5),(3.9,-31,5.6),(4.2,-34,3.8),(4.6,-36.5,3.8),(5.,-39,3.2),(4.,-41.6,3.2),(1.7,-43.,3.6)],[.5,.45,.5,.55,.6,.65,.7,.8,.95,1.,1.1,1.2,1.1,.95,.95,1.])},
'Vena thalamostriata superior':{'l':([(-19.5,-26,19.5),(-18.,-20,21.7),(-15.5,-14,22.2),(-12.6,-8,20.3),(-9.6,-4,16.4),(-7.5,-1,13.2),(-5.4,.6,9.5),(-3.4,.6,5.6),(-1.9,-1.2,6.)],[.35,.45,.5,.55,.7,.85,.75,.6,.55]),
 'r':([(20.5,-26,20.5),(18.6,-20,22.3),(16.2,-14,22.8),(13.6,-8,20.8),(11.4,-4,17.3),(10.,-.5,13.8),(7.2,.8,9.8),(3.6,.6,6.2),(1.6,-.3,6.2)],[.35,.45,.5,.55,.65,.7,.7,.6,.55])},
'Vena basalis':{'l':([(-12.5,1,-13.5),(-11.5,-6,-15.),(-12.5,-12,-17.),(-15.,-17,-15.5),(-16.3,-22,-12.),(-14.8,-28,-7.5),(-12.2,-33,-5.),(-8.5,-38,-1.),(-4.,-41.5,1.5),(.9,-43,3.)],[.45,.55,.65,.7,.75,.8,.85,.9,.95,1.]),
 'r':([(13.5,1,-13.5),(12.5,-6,-15.),(10.,-12,-20.5),(16.,-17,-15.5),(17.5,-22,-12.),(15.5,-29,-5.8),(12.4,-34,-4.6),(9.,-38,-1.),(5.,-42,1.8),(1.2,-43,3.2)],[.45,.55,.65,.7,.75,.8,.85,.9,.95,1.])}}
def urmareste(P,R,strict): # drumul prin lichid si lumen (intunecat pe scanare) intre punctele citite
    P=np.array(P,float);B,o=bloc(P.min(0)-7,P.max(0)+7);B=gaussian_filter(B,.6)[::2,::2,::2];H=.4
    if strict>1.5: ix=edt(gaussian_filter(B,1.)>62,return_distances=False,return_indices=True);k=np.round((P-o)/H).astype(int);q=ix[:,k[:,2],k[:,1],k[:,0]].T[:,::-1]*H+o;print('  mutate',np.linalg.norm(q-P,axis=1).round(1));P[1:-1]=q[1:-1]
    c=1+np.clip((B-52)/12,0,None)**2*3;out=[P[0]];rr=[R[0]]
    for a,b,ra,rb in zip(P[:-1],P[1:],R[:-1],R[1:]):
        i,j=[np.clip(np.round((q-o)/H).astype(int)[::-1],0,np.array(B.shape)-1) for q in(a,b)];q,_=route_through_array(c,i,j,fully_connected=True,geometric=True);q=np.array(q)[:,::-1]*H+o
        t=np.linspace(0,1,len(q))[:,None];l=a+(b-a)*t;d=q-l;m=np.linalg.norm(d,axis=1,keepdims=True);q=l+d*np.minimum(1,strict/np.maximum(m,1e-6));out+=list(q[1:]);rr+=list(ra+(rb-ra)*t[1:,0])
    out=np.array(out);rr=np.array(rr)
    for _ in range(40 if strict>1.5 else 14): out[1:-1]=.25*out[:-2]+.5*out[1:-1]+.25*out[2:]
    k=np.r_[np.arange(0,len(out)-1,3),len(out)-1];v=map_coordinates(B,((out-o)/H)[:,::-1].T,order=1);return out[k],rr[k],v
if __name__=='__main__':
    noi=[];B=pickle.load(open('/tmp/By.pkl','rb')) if os.path.exists('/tmp/By.pkl') and 'rapid' in sys.argv else baza('y')
    pickle.dump(B,open('/tmp/By.pkl','wb'));get=lambda la,s:next(r for r in B if r['la'].lower()==la.lower() and r['side']==s);M=lambda r:ap(Ti,np.asarray(r['v'],float));fv=lambda r:np.asarray(r['f'],np.int64)
    add=lambda la,ro,s,g,c,nota,**d:noi.append({**dict(src='E',key='y_'+la,side=s,ro=ro,la=la,g=g,c=c,nota=nota,fid='R',ao=None),**d})
    # ---- trunchiul: volumul lui si nucleii deja asezati
    H=.25;o=np.array([-20.,-52.,-72.]);n=np.array([int(40/H)+1,int(46/H)+1,int(72/H)+1]);Q=[r for r in B if r['g']=='bs'];k=np.cumsum([0]+[len(r['v']) for r in Q]);TR=umple(np.concatenate([M(r) for r in Q]),np.concatenate([fv(r)+a for r,a in zip(Q,k)]),o,n,H);OC=np.zeros_like(TR)
    for r in B:
        if r['g'] in('bn','cn','ve') and 'lines' not in r and r['la']!='Substantia grisea centralis':
            v=M(r)
            if v[:,2].max()>o[2] and v[:,2].min()<o[2]+72: OC|=umple(v,fv(r),o,n,H)
    r=get('Substantia grisea centralis','m');OC|=umple(M(r),fv(r),o,n,H);lib=E_(TR)*H>.4;lib&=~OC;G=grila(o,n,H);print('trunchi',TR.sum()*H**3,'liber',lib.sum()*H**3)
    # ---- AAN, din masti de 1 mm
    g=G[lib].reshape(-1,3);q=tx6(g);F={}
    def aan(k,s):
        i=nib.load(W+f'aan/AAN_{k}_{"L" if s=="l" else "R"}_MNI152_1mm_v2p0.nii');a=np.asarray(i.dataobj).astype(np.float32);p=(q-i.affine[:3,3])@np.linalg.inv(i.affine[:3,:3]).T;b=gaussian_filter(np.repeat(np.repeat(np.repeat(a,2,0),2,1),2,2),1.1);return map_coordinates(b,(p*2+.5).T,order=1)
    LM={'Formatio reticularis pontis, pars caudalis':[(3.2,-34.8,-34.5),(3.3,-36.2,-39),(3.3,-37.4,-43)],'Formatio reticularis medullae oblongatae':[(3.3,-38.6,-46),(3.3,-40.4,-51),(3.1,-42.2,-56),(2.9,-43.6,-61)]};RZ={'Formatio reticularis pontis, pars caudalis':[(1.9,2.,1.8),(2.2,2.3,2.),(2.,2.,1.8)],'Formatio reticularis medullae oblongatae':[(2.,1.9,1.8),(2.4,2.3,2.),(2.3,2.1,2.),(1.7,1.6,1.8)]}
    INF={'mRt':('Formatio reticularis mesencephali','Formația reticulară a mezencefalului','#b98a4e','Parte din sistemul activator ascendent: trimite semnale spre talamus și prozencefalul bazal și ține scoarța trează. Leziunea bilaterală produce comă.'),
     'PnO':('Formatio reticularis pontis, pars oralis','Formația reticulară pontină, partea orală','#a5753f','Ține de sistemul activator ascendent și participă la trecerea în somnul cu mișcări rapide ale ochilor.'),
     'PBC':('Nuclei parabrachiales','Nucleii parabrahiali','#c9704e','Înconjoară pedunculul cerebelos superior. Primesc de la nucleul tractului solitar gustul și informația viscerală și reglează respirația; sunt importanți pentru starea de veghe.'),
     'LDTg':('Nucleus tegmentalis laterodorsalis','Nucleul tegmental laterodorsal','#8d6fc0','Nucleu colinergic, împreună cu cel pedunculopontin: activează talamusul în starea de veghe și în somnul REM.'),
     'Formatio reticularis pontis, pars caudalis':('Formatio reticularis pontis, pars caudalis','Formația reticulară pontină, partea caudală','#94682f','De aici pornește tractul reticulospinal medial, care crește tonusul mușchilor extensori. Lângă nucleul abducens se află centrul privirii orizontale.'),
     'Formatio reticularis medullae oblongatae':('Formatio reticularis medullae oblongatae','Formația reticulară a bulbului','#836036','Cuprinde nucleul gigantocelular, de unde pornește tractul reticulospinal lateral, și grupurile de neuroni care controlează respirația și circulația.')}
    for s,m in(('l',-1),('r',1)):
        fld={k:aan(k,s) for k in('LDTg','PBC','PnO','mRt')}
        for k in LM: fld[k]=.5+.5*tub(g[None,None],None,None,np.array(LM[k])*[m,1,1],np.array(RZ[k]))[0,0] if 0 else None
        ca=np.zeros(TR.shape,np.float32);L=np.zeros(TR.shape,np.uint8);K=list(fld)
        for i,k in enumerate(K):
            if fld[k] is None: c=.5+.5*tub(G,o,H,np.array(LM[k])*[m,1,1],np.array(RZ[k]));c[~lib]=0
            else: c=np.zeros(TR.shape,np.float32);w=fld[k]/max(fld[k].max(),.3) if k in('LDTg','PBC') else fld[k];c[lib]=np.where(w>(.42 if k in('LDTg','PBC') else .5),np.maximum(w,.501),0)
            u=(c>.5)&(c>ca);ca[u]=c[u];L[u]=i+1
        L[(G[...,0]*m)<.35]=0
        for i,k in enumerate(K):
            u=L==i+1;l,c=label(u);z=np.bincount(l.ravel());z[0]=0;u=l==z.argmax();r=plasa(u,o,H,.3,.1,ntri=int(np.clip(u.sum()*H**3*22,900,3600)));la,ro,c_,no=INF[k];vv=vol_(r['v'],r['f'])[0];print(la,s,round(vv,1),r['v'].min(0).round(),r['v'].max(0).round(),'bucati',c);add(la,ro,s,'bn',c_,no,**corp(r),vol=vv,src='D' if fld[k] is not None else 'E')
    # ---- nucleii pontini: substanta cenusie (deschisa la culoare pe scanare) dintre fibrele bazei puntii
    I,oi=bloc((-16,-36,-49),(16,-11,-19));loc=gaussian_filter(I,.7)-gaussian_filter(I,6);z,y,x=np.meshgrid(*[np.arange(a)*.2 for a in I.shape],indexing='ij');z+=oi[2];y+=oi[1];x+=oi[0]
    yb=np.interp(z,[-49,-46,-40,-34,-28,-24,-21,-19],[-31.5,-33.,-34.2,-32.4,-29.2,-25.8,-22.5,-20.])+np.clip(np.abs(x)-5,0,9)*np.interp(z,[-40,-30,-24],[.1,.12,.35]);c=((np.stack([x,y,z],-1)-o)/H)[...,::-1];D=map_coordinates(E_(TR)*H,np.moveaxis(c,-1,0),order=1)
    zona=(y>yb)&(D>1.2)&(np.abs(x)<np.interp(z,[-48,-42,-32,-24,-20],[9,12.5,13.5,13,11]))&(np.abs(x)>.15)&(z>-47.5)
    prag=np.quantile(loc[zona],.62);P_=zona&(loc>prag);print('zona bazei',zona.sum()*.008,'cenusiu',P_.sum()*.008)
    for s,m in(('l',-1),('r',1)):
        u=P_&(x*m>0);l,c=label(u);b=np.bincount(l.ravel());b[0]=0;u=(b>400)[l];f=gaussian_filter(np.where(u,1.,0).astype(np.float32),.8);r=plasa(f>.42,oi,.2,.24,.1,ntri=42000);r=slab_(r,42000);vv=u.sum()*.008;print('nuclei pontis',s,vv,len(r['f']));add('Nuclei pontis','Nucleii pontini',s,'bn','#c58a57','Stație între scoarță și cerebel: primesc fibrele corticopontine și trimit axoni care trec linia mediană și formează pedunculul cerebelos mijlociu. Sunt împrăștiați între fibrele bazei punții, de aceea forma lor este o rețea.',**corp(r),vol=vv,fid='S')
    # ---- venele profunde
    no={'Vena cerebri interna':('Vena cerebrală internă','Se formează la orificiul interventricular și merge înapoi pe plafonul ventriculului III. Cele două vene se unesc în vena cerebrală mare.'),'Vena thalamostriata superior':('Vena talamostriată superioară','Trece prin șanțul dintre talamus și nucleul caudat, lângă stria terminală, și adună sângele capsulei interne și al nucleului caudat.'),'Vena basalis':('Vena bazală (Rosenthal)','Începe lângă substanța perforată anterioară, ocolește pedunculul cerebral și se varsă în vena cerebrală mare.')}
    TRS=[]
    for la,d in VENE.items():
        for s,(P,R) in d.items():
            p,r,v=urmareste(P,R,4. if la=='Vena basalis' else 1.);print(la,s,'intensitate mediana',np.median(v).round(),'in tesut',(v>75).mean().round(2),'lungime',np.linalg.norm(np.diff(p,axis=0),axis=1).sum().round());TRS.append((la+s,p,r));a=teava(mni(p),r*.98);add(la,no[la][0],s,'vn','#4a6299',no[la][1],v=a[0],f=a[1],n=a[2])
    p=np.array([(.9,-41.4,2.6),(.9,-43.6,3.3),(.6,-46.2,2.),(.2,-48.6,-.4)]);a=teava(mni(p),[1.3,1.5,1.6,1.6]);add('Vena cerebri magna','Vena cerebrală mare (Galen)','m','vn','#3f578f','Trunchi scurt, sub spleniul corpului calos. Primește venele cerebrale interne și venele bazale și se continuă cu sinusul drept.',v=a[0],f=a[1],n=a[2])
    # sinusurile mediane din sursa treceau prin mezencefal si prin cerebel: sinusul drept merge pe creasta cortului, cel occipital pe creasta occipitala interna
    R_={};pune=lambda la,p,r:(lambda a:R_.__setitem__((la,'m'),dict(v=a[0],f=a[1],n=a[2],ao=None,fid='R')))(teava(mni(np.array(p,float)),r,lat=12))
    pune('Sinus rectus',[(.2,-48.2,-.2),(0,-51,-.9),(0,-56,-2.),(0,-62,-4.7),(0,-68,-8.4),(0,-74,-11.8),(0,-80,-16.2),(0,-86,-19.8),(0,-90.5,-25.5)],[1.6,1.7,1.7,1.8,1.8,1.9,2.,2.1,2.2])
    pune('Sinus occipitalis',[(0,-90,-29.5),(0,-87.5,-34.5),(0,-83.5,-40),(0,-81,-46),(0,-78.,-52),(0,-73,-58),(0,-66,-62.5)],[1.1,1.1,1.,.95,.9,.8,.6])
    v=M(get('Sinus sagittalis inferior','m'));q=[(0,y,v[np.abs(v[:,1]-y)<1.2][:,2].mean()) for y in range(28,-30,-4) if (np.abs(v[:,1]-y)<1.2).sum()>3];q=[t for t in q if t[1]<24 or t[2]>12];print('sagital inferior',np.round(q,1).tolist());pune('Sinus sagittalis inferior',[(0,31.5,3.),(0,28.5,12.)]+[t for t in q if t[1]<=22]+[(0,-34,25.6),(0,-41,21.6),(0,-47,15.),(0,-50,8.),(0,-50.2,2.),(.1,-49.3,-.4)],np.linspace(.55,1.05,2+len([t for t in q if t[1]<=22])+6))
    pickle.dump(TRS,open('/tmp/trs.pkl','wb'));pickle.dump({**R_,'noi':noi},open(W+'out/rep_y.pkl','wb'));print(len(noi),'structuri',sum(len(r['f']) for r in noi))
