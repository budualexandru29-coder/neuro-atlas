# Radicele pe toata lungimea maduvei, ligamentele dintate, nucleul olivar inferior plisat (din scanarea la 0,2 mm); apoi strange totul in out/rep_zr.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from taieturi import *
from skimage.measure import marching_cubes
from scipy.ndimage import binary_dilation
from ex_cx import adj
import fast_simplification as fs
unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
Q=pickle.load(open(X+'rel4.pkl','rb'));y,P,NE,NF=Q['y'],Q['P'],Q['NE'],Q['NF'];NR=P.shape[1];G=lambda i:S[ID[i]]
def pe(yq,idx,m): # punct pe suprafata maduvei: inaltime, indice pe jumatatea de contur, partea
    a=np.interp(yq,y,np.arange(len(y)));a0=int(np.clip(a,0,len(y)-2));t=a-a0;j0=int(idx);s=idx-j0;f=lambda j:P[a0,j]*(1-t)+P[a0+1,j]*t;q=f(j0)*(1-s)+f(j0+1)*s;return q*[m,1,1]
def comp(i): v,f=ia(G(i))[:2];c=connected_components(adj(len(v),f),directed=False)[1];return np.array([v[c==k].mean(0) for k in range(c.max()+1) if (c==k).sum()>20])
hot=[(k[0][-2:].strip(),r['v'][:,1].min(),r['v'][:,1].max()) for k,r in pickle.load(open(W+'out/rel_ms.pkl','rb')).items()];SEG={k.split(' ')[-1]:(a,b) for (k,_),(_,a,b) in zip(pickle.load(open(W+'out/rel_ms.pkl','rb')),hot)}
def tuburi(L,ns=5): # L: (linie, raze) -> o singura suprafata
    V,F,N=[],[],[];k=0;an=np.linspace(0,2*np.pi,ns,endpoint=False)
    for c,r in L:
        t=unit(np.gradient(c,axis=0));u=unit(np.cross(t,[0,0,1.]));w=np.cross(t,u);d=np.cos(an)[None,:,None]*u[:,None]+np.sin(an)[None,:,None]*w[:,None];v=c[:,None]+d*r[:,None,None];m=len(c);V+=[v.reshape(-1,3),c[[0,-1]]+np.stack([-t[0]*r[0]*.6,t[-1]*r[-1]*.6])];N+=[d.reshape(-1,3),-t[:1],t[-1:]]
        i=np.arange(m-1)[:,None]*ns;j=np.arange(ns)[None];q=(j+1)%ns;f=np.r_[np.stack([i+j,i+q,i+ns+q],-1).reshape(-1,3),np.stack([i+j,i+ns+q,i+ns+j],-1).reshape(-1,3),np.c_[np.full(ns,m*ns),q[0],j[0]],np.c_[np.full(ns,m*ns+1),(m-1)*ns+j[0],(m-1)*ns+q[0]]]
        F.append(f+k);k+=m*ns+2
    V,F,N=np.concatenate(V),np.concatenate(F),np.concatenate(N);return V,(F if (np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F[:,0]]).sum()>0 else F[:,::-1]),N
yy,zz=pickle.load(open(W+'out/cen.pkl','rb'));cz=lambda v:np.interp(v,yy,zz)
def cale(p,pas): p=np.array(p,float);t=np.r_[0,np.cumsum(np.maximum(np.linalg.norm(np.diff(p,axis=0),axis=1),1e-3))];u=np.linspace(0,t[-1],max(9,int(t[-1]/pas)));return PchipInterpolator(t,p)(u)
OUT={};LV=['C%d'%i for i in range(2,9)]+['T%d'%i for i in range(1,13)]+['L1','L2'];r=np.random.default_rng(1)
for sd,s,m in(('l','s',1),('r','d',-1)):
    g_=comp('ganglia-spinalia-'+s);g_=g_[np.argsort(-g_[:,1])];print(len(g_),'ganglioni');assert len(g_)==21
    for nume,ant in(('Radices anteriores nervorum spinalium',1),('Radices posteriores nervorum spinalium',-1)):
        L=[]
        for n,g in zip(LV,g_):
            a,b=SEG[n];nf={1:{'C':6,'T':4,'L':6},-1:{'C':8,'T':6,'L':7}}[ant][n[0]]
            for q in range(nf):
                f=(q+.5)/nf;yq=b-(b-a)*(.04+.92*f)+r.normal()*.12;idx=np.interp(yq,y,Q['al' if ant>0 else 'pl'])
                if ant>0: idx+=(-1.1 if q%2 else 1.1)+r.normal()*.25
                p0=pe(yq,idx,m);w=abs(pe(yq,NE*.55,m)[0]);ys_=min(yq,1e9);g1=g+[0,0,ant*(.7 if ant>0 else .4)];o_=(f-.5);L_=max(yq-g[1],1.5);x1=m*(w+1.1);dep=p0[2]-cz(yq)
                P_=[p0-unit((p0-[0,yq,cz(yq)])*[1,0,1])*.25,p0+unit((p0-[0,yq,cz(yq)])*[1,0,1])*.18-[0,.35,0],[m*max(w*.96,abs(p0[0])+.4),yq-min(L_*.13,3)-.4,cz(yq)+dep*.86]]
                if L_>26: P_+=[[x1+m*o_*.5,yq-L_*.35,cz(yq-L_*.35)+ant*1.7-o_*.5],[x1+m*(.4+o_*.7),g[1]+max(min(L_*.3,17),15),cz(g[1]+17)+ant*1.6-o_*.6]]
                yt=min(yq*.35+g[1]*.65+.5,g[1]+7);P_+=[g1*.55+np.array([x1,g[1]+(yt-g[1])/.45*.9,cz(g[1])+ant*1.5])*.45+[0,-o_*1.1,o_*.5],g1+[0,-o_*.7,o_*.4]]
                c=cale(P_,1.9);t=np.linspace(0,1,len(c));L.append((c,np.interp(t,[0,.12,.6,1],[.15,.17,.23,.30])))
        V,F,N=tuburi(L);OUT[nume,sd]=dict(v=V,f=F,n=N,ao=None);say(nume,sd,len(F))
# ---------- ligamentele dintate: o foita de pia de la fata laterala a maduvei la dura, cu 21 de dinti intre radacini
v=ia(G('dura-mater-spinalis'))[0];noi=[];gs=[comp('ganglia-spinalia-'+s) for s in 'sd']
for sd,s,m in(('l','s',1),('r','d',-1)):
    a=np.sort([SEG[n][0] for n in ['C1']+LV[:-1]])[::-1];ys_=np.arange(a[-1]-6,SEG['C1'][1]-2,.7);k=np.array([min(range(NE),key=lambda j:-abs(pe(h,j,m)[0])) for h in ys_]).astype(float);k=gf(k,6);med=np.array([pe(h,i,m) for h,i in zip(ys_,k)])
    dw=np.array([np.quantile(np.abs(v[np.abs(v[:,1]-h)<2.5][:,0]),.93) if (np.abs(v[:,1]-h)<2.5).sum()>5 else np.nan for h in ys_]);dw=np.interp(ys_,ys_[dw==dw],dw[dw==dw]);dw=gf(dw,5)
    d=np.min(np.abs(ys_[:,None]-a[None]),1);l=np.maximum(dw-np.abs(med[:,0]),.6);h=.45+np.maximum(l-.45,0)*np.exp(-(d/1.15))*1.0;NX=6;u=np.linspace(0,1,NX);C=med[:,None]+u[None,:,None]*h[:,None,None]*np.array([m,0,0]);C-=np.array([m*.15,0,0])
    n,q=C.shape[:2];z=.07*np.array([0,0,1]);A=np.r_[(C+z).reshape(-1,3),(C-z).reshape(-1,3)];i=np.arange(n-1)[:,None]*q;j=np.arange(q-1)[None];T1=np.r_[np.stack([i+j,i+j+1,i+q+j+1],-1).reshape(-1,3),np.stack([i+j,i+q+j+1,i+q+j],-1).reshape(-1,3)]
    e=np.r_[np.arange(n)*q+q-1];Bz=np.r_[np.c_[e[:-1],e[1:],e[1:]+n*q],np.c_[e[:-1],e[1:]+n*q,e[:-1]+n*q]];N=np.r_[np.tile([0,0,1.],(n*q,1)),np.tile([0,0,-1.],(n*q,1))];F=np.r_[T1 if np.cross(A[T1[0,1]]-A[T1[0,0]],A[T1[0,2]]-A[T1[0,0]])[2]>0 else T1[:,::-1],(T1[:,::-1] if np.cross(A[T1[0,1]]-A[T1[0,0]],A[T1[0,2]]-A[T1[0,0]])[2]>0 else T1)+n*q,Bz]
    noi.append(dict(src='R',key='lig_dintat',side=sd,ro='Ligament dințat',la='Ligamentum denticulatum',g='me',c='#d9cdb4',nota='Foiță a piei mater care pleacă de pe fața laterală a măduvei și se prinde de dura mater prin 21 de dinți. Stă între rădăcinile anterioare și cele posterioare și ține măduva pe mijlocul canalului.',v=A,f=F,n=N,ao=None,fid='R',vol=None));say('ligament',sd,len(F),'distanta pana la dura',np.quantile(l,[.1,.5,.9]).round(1))
# ---------- nucleul olivar inferior: lama cenusie plisata, asa cum se vede pe scanare
u=np.load(X+'u200.npy',mmap_mode='r');OX=np.array([-98.05,-134.05,-72.05]);H=.2;lo=np.array([-11.,-43.5,-64]);i0=np.round((lo-OX)/H).astype(int);n=np.array([110,70,95]);o=OX+i0*H;U=u[tuple(slice(a,a+b) for a,b in zip(i0[::-1],n[::-1]))].astype(np.float32);Q2=np.load(X+'rel2.npz');k,j,i=np.meshgrid(*[np.arange(q) for q in U.shape],indexing='ij');p=np.stack([i,j,k],-1)*H+o;D=mc(Q2['D'].astype(np.float32),((p-Q2['o'])/H).reshape(-1,3).T[::-1],order=1).reshape(U.shape)
c=gf(U,.6)-gf(U,(5.5,5.5,5.5));x,y_,z=np.moveaxis(p,-1,0);x=x+.4 # linia mediana a creierului scanat este usor deplasata
zc=np.clip((z+54.3)/7.4,-1,1);el=((np.abs(x)-5.3)/3.6)**2+((y_-np.interp(z,[-62,-55,-48],[-39.3,-37.5,-35.6]))/3.5)**2+((z+54.3)/7.6)**2
for sd,mk in(('l',x<0),('r',x>0)):
    m=(c>5.5)&(el<1)&mk&(D>.45);l,_=label(m,np.ones((3,3,3)));b=np.bincount(l.ravel());b[0]=0;m=np.isin(l,np.where(b>max(60,.02*b.max()))[0]);f=np.minimum(gf(np.where(m,1.,0.).astype(np.float32),.75),1);f[D<.3]=0;v,t,_,_=marching_cubes(np.pad(f,2),.42);v-=2;t=t.astype(np.int64)
    cc=connected_components(adj(len(v),t),directed=False)[1];b=np.bincount(cc[t[:,0]]);t=t[b[cc[t[:,0]]]>150];q,t=np.unique(t,return_inverse=True);v=v[q];t=t.reshape(-1,3);v,t=fs.simplify(v.astype(np.float32),t.astype(np.int32),target_count=16000,agg=5);t=t.astype(np.int64);gr=-np.stack([mc(np.gradient(gf(f,.6),axis=a),v.T,order=1) for a in range(3)],1)
    pp=v[:,::-1]*H+o;nn=unit(gr[:,::-1]);
    if (np.cross(pp[t[:,1]]-pp[t[:,0]],pp[t[:,2]]-pp[t[:,0]])*nn[t[:,0]]).sum()<0: t=t[:,::-1]
    OUT['Nucleus olivaris inferior',sd]=dict(v=mni(pp),f=t,n=unit(nn@T[:3,:3].T),ao=None,src='E',fid='S',vol=float(m.sum()*H**3));say('oliva',sd,len(t),'mm3',round(m.sum()*H**3,1),pp.min(0).round(1),pp.max(0).round(1),b[b>150])
# ---------- structurile noi ale trunchiului
RO={'Decussatio pyramidum':('Decusația piramidelor','#c98a74','Aici se încrucișează 80-90% din fibrele corticospinale. De aceea o leziune deasupra ei dă deficit motor de partea opusă.'),
'Fossa interpeduncularis':('Fosa interpedunculară','#b98f86','Între cei doi pedunculi cerebrali. Pe marginea ei iese nervul oculomotor (III), iar prin fundul perforat intră ramuri din artera cerebrală posterioară.'),
'Sulcus basilaris pontis':('Șanț bazilar','#c79a80','Șanț pe linia mediană a punții, în care stă artera bazilară.'),
'Lamina tecti mesencephali':('Lama cvadrigemină (tectul)','#e0a878','Are doi coliculi superiori, pentru reflexele vizuale, și doi inferiori, pentru auz. Brațele coliculilor îi leagă de corpii geniculați. Sub coliculii inferiori iese nervul trohlear (IV), singurul care iese posterior.'),
'Eminentia medialis':('Eminența medială','#d7a35c','Relief al podelei ventriculului IV, între șanțul median și șanțul limitant.'),
'Colliculus facialis':('Colicul facial','#cf6f5a','Relief produs de genunchiul nervului facial, care ocolește nucleul nervului abducens. O leziune aici dă paralizie facială periferică și deficit de privire laterală de aceeași parte.'),
'Area vestibularis':('Aria vestibulară','#7fa3b8','Lateral de șanțul limitant. Sub ea se află nucleii vestibulari.'),
'Striae medullares ventriculi quarti':('Striile medulare ale ventriculului IV','#e6d3a6','Fascicule de fibre care trec transversal peste podeaua ventriculului IV, spre cerebel. Despart partea pontină a fosei romboide de cea bulbară.'),
'Trigonum nervi hypoglossi':('Trigonul nervului hipoglos','#a3b86c','Relief produs de nucleul nervului hipoglos (XII).'),
'Trigonum nervi vagi':('Trigonul nervului vag','#8a86b8','Relief cenușiu produs de nucleul dorsal al vagului (X).'),
'Area postrema':('Aria postrema','#b0647c','Zonă fără barieră hematoencefalică, lângă obex. Conține zona declanșatoare a vărsăturii.'),
'Tuberculum gracile':('Tuberculul gracil','#6f9fc0','Relief produs de nucleul gracil: tactul fin și propriocepția membrului inferior.'),
'Tuberculum cuneatum':('Tuberculul cuneat','#8fc0c9','Relief produs de nucleul cuneat: tactul fin și propriocepția membrului superior.'),
'Tuberculum trigeminale':('Tuberculul trigeminal','#c9b36f','Relief produs de tractul și nucleul spinal al nervului trigemen: durerea și temperatura feței.')}
B=pickle.load(open(W+'out/rel_bs.pkl','rb'))
for (la,sd),q in B.items():
    if la in RO: noi.append(dict(q,src='E',key='rel_'+la,side=sd,la=la,ro=RO[la][0],g='bs',c=RO[la][1],nota=RO[la][2],vol=None,fid='R'))
    else: OUT[la,sd]=q
OUT.update(pickle.load(open(W+'out/rel_ms.pkl','rb')));OUT['noi']=noi;pickle.dump(OUT,open(W+'out/rep_zr.pkl','wb'));say('structuri inlocuite',len(OUT)-1,'noi',len(noi))
