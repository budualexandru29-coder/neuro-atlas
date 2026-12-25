# Sectiunea transversala a maduvei: contururi netede pe niveluri, din PAM50 (tracturi, substanta cenusie, contur) -> site/data/maduva-sectiuni.json
# Un singur hemicorp (cele doua jumatati mediate); pagina il oglindeste. Unitati: 0,01 mm; x lateral, y anterior, fata de centrul maduvei.
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np,json,nibabel as nib,pickle
from scipy.ndimage import gaussian_filter as gf,gaussian_filter1d,map_coordinates,distance_transform_edt as edt,label
from scipy.interpolate import PchipInterpolator
from skimage.measure import find_contours,approximate_polygon
from multiprocessing import Pool
P='/home/user/spinalcordtoolbox/pam50/';W='/home/user/w/'
L=lambda f:np.asarray(nib.load(P+f).dataobj,np.float32)[40:101,40:101]
cd,gm,S=L('template/PAM50_cord.nii.gz'),L('template/PAM50_gm.nii.gz'),np.round(L('template/PAM50_spinal_levels.nii.gz')).astype(np.uint8);at=np.stack([L(f'atlas/PAM50_atlas_{i:02d}.nii.gz') for i in range(36)]);x0=30 # indicele liniei mediane dupa decupaj
px=.04;XX=np.arange(0,9,px);YY=np.arange(-7,7,px) # grila fina in mm
lat=np.array([(np.argwhere(cd[:,:,z]>0)[:,1]*cd[:,:,z][cd[:,:,z]>0]).sum()/max(cd[:,:,z].sum(),1e-6) if cd[:,:,z].any() else 30 for z in range(991)])
lat=gaussian_filter1d(lat,6)
def camp(V,z,sig=.55): # felie netezita, simetrizata, pe grila fina [y,x]
    s=V[:,:,max(z-4,0):z+5].mean(2) if V.ndim==3 else V;s=gf(s.astype(np.float32),sig)
    y,x=np.meshgrid(YY/.5+lat[z],XX/.5,indexing='ij');return .5*(map_coordinates(s,[x0+x,y],order=3,mode='constant')+map_coordinates(s,[x0-x,y],order=3,mode='constant'))
sd=lambda m:np.where(m,edt(m)-.5,-edt(~m)+.5)*px
def poli(c,t=.0,tol=.012,amin=.03,sus=None): # contururile campului c>t, ca poligoane inchise in 0,01 mm
    o=[]
    for q in find_contours(np.pad(c,1,constant_values=-9.),t):
        y,x=(q-1).T;y=y*px+YY[0];x=np.maximum(x*px,0);a=.5*abs(np.dot(x[:-1],y[1:])-np.dot(x[1:],y[:-1]))
        if a<amin: continue
        p=approximate_polygon(np.c_[x,y],tol);o.append((a,np.round(p[:-1]*100).astype(int).ravel().tolist()))
    o.sort(key=lambda k:-k[0]);return [p for _,p in o[:sus]]
nivel=lambda z:int(np.bincount(S[:,:,z][S[:,:,z]>0]).argmax()) if (S[:,:,z]>0).any() else (30 if z<100 else 1)
ZJ=96
KEY=[0,2,4,6,8,10,12,14,16,18,20,22,24,26,28]
# pana la ce segment coboara fiecare tract (sablonul le continua mecanic pana la capat): rubrospinal, tectospinal si reticulospinal lateral C8; corticospinal anterior si fasciculul longitudinal medial T6
JOS={4:8,12:8,5:8,11:14,14:14}
def felie(z,n0=None):
    if z<ZJ and n0 is None: # sub S1 sablonul nu mai are tracturi: forma de la ultimul nivel complet, adusa la marimea conturului
        lat_=[(gf(camp(cd,q,.8),1)>.5).sum()**.5 for q in(z,ZJ)];e=lat_[0]/lat_[1]
        if e<.12: return None
        R=felie(ZJ,nivel(z));m=lambda p:[int(round(a*e)) for a in p]
        for a in('c','g','i','cc','sp'): R[a]=m(R[a])
        R['gz']=[m(p) for p in R['gz']];R['lin']=[m(p) for p in R['lin']];R['t']={a:[m(p) for p in b] for a,b in R['t'].items()};R['lit']=[[a,*m(b)] for a,*b in R['lit']];R['w']=[[*m(b[:2]),b[2]] for b in R['w']];R['z']=z;R['x']=1;return R
    n=n0 or nivel(z);Y,X=np.meshgrid(YY,XX,indexing='ij');c=camp(cd,z,.8);C=c>.5
    cy=float(YY[C.any(1)].mean());th=np.arctan2(X,-(Y-cy));e_=np.linspace(0,np.pi,361);co=np.argwhere(edt(C)==1);tc=th[tuple(co.T)];rc=np.hypot(X,Y-cy)[tuple(co.T)];o=np.argsort(tc);re=np.interp(e_,tc[o],rc[o]);re=gaussian_filter1d(re,17,mode='mirror') # contur neted in coordonate polare
    C=gf(sd(np.hypot(X,Y-cy)<np.interp(th,e_,re)),1.5)
    if (C>0).sum()*px*px<1: return None
    w=X[(C>0)].max();k=w/6. # scara fata de maduva cervicala
    g=camp(gm,z,.45);G=sd(g>.47);G=gf(G,2.5);com=(G[:,0]>0)&(C[:,0]>0);yc=float(YY[com].mean()) if com.any() else 0.;ya=float(YY[com].max()) if com.any() else .5;yp=float(YY[com].min()) if com.any() else -.5
    G=np.maximum(G,np.minimum(.32*k-np.abs(Y-yc),1.1*k-X)*1.);G=np.minimum(G,C-.12*k)
    iml=None
    if 9<=n<=22: # cornul lateral
        r=(np.abs(Y-(yc-.05*k))<.06);xl=float(X[r&(G>0)].max());e=.42*k-np.hypot((X-xl-.02*k)/1.25,(Y-(yc-.05*k)));h=np.clip(.5+.5*(G-e)/(.3*k),0,1);G=G*h+e*(1-h)+.3*k*h*(1-h)*.7;iml=.27*k-np.hypot((X-xl-.02*k)/1.25,Y-(yc-.05*k))
    G=np.minimum(G,C-.1*k)
    # fisura mediana anterioara
    yf=float(YY[(C[:,0]>0)].max());fis=.05*k+.16*k*np.clip((Y-ya)/max(yf-ya,.1),0,1.3)**1.5;fi=np.where(Y>ya+.28*k,X-fis,np.hypot(X,Y-(ya+.28*k))-.05*k);C2=np.minimum(C,fi);C2=np.where(Y>ya,gf(C2,.8),C2)
    F=np.stack([.5*(camp(at[i],z,.4)+camp(at[i+1],z,.4)) for i in range(0,36,2)]) # simetrizarea este in camp()
    F[5]*=2.6;F[13]*=1.35 # cele doua fascicule reticulospinale subtiri, altfel acoperite de vecini
    for i,m in JOS.items():
        if n>m: F[i]=0
    l=F.argmax(0);alb=(C2>0)&(G<.0)&(F.max(0)>.12)
    lab=np.full(l.shape,-1);wm=F[:15].argmax(0);dG=np.maximum(-G,0)
    lab=np.where(alb&(dG>np.where((wm==5)|(wm==13),.09,.17)*k)&((l<15)|(dG>.38*k)),wm,-1)
    if n>=15: lab[lab==1]=0 # fasciculul cuneat exista doar deasupra T6
    # Lissauer: de la varful cornului posterior la suprafata
    q=np.argwhere((G>0)&(X>.8*k));t=q[np.argmin(YY[q[:,0]]*1.-.15*XX[q[:,1]])];ax,ay=XX[t[1]],YY[t[0]];b=np.argwhere((C>0)&(C<.08));bx,by=XX[b[:,1]],YY[b[:,0]];o=np.argmin(np.hypot(bx-ax-.05,by-ay+.1));ux,uy=bx[o]-ax,by[o]-ay;L=max(ux*ux+uy*uy,1e-3);tt=np.clip(((X-ax)*ux+(Y-ay)*uy)/L,0,1);dl=np.hypot(X-ax-tt*ux,Y-ay-tt*uy);lis=(dl<.24*k)&alb;lab[lis]=20
    # tracturile spinocerebeloase ocupa marginea laterala a cordonului: cel posterior (Flechsig) pana la mijlocul ei, cel anterior (Gowers) mai departe, de la L2 in sus.
    # Sablonul le muta cu cateva grade de la un nivel la altul, de aceea aici limitele sunt unghiuri fixe fata de centrul maduvei
    q=lab==3;G3=F[:15].copy();G3[3]=0;lab[q]=G3.argmax(0)[q];ung=np.degrees(np.arctan2((Y-cy)*w/(C[:,0]>0).sum()/px*2,X)) # raportat la turtirea sectiunii
    if n<=22: m=(C<np.clip((23-n)/3,.35,1)*.62*k)&(X>w*.3);lab[np.isin(lab,(2,3,4,6))&m&(ung<-6)]=21;lab[np.isin(lab,(2,3,4,6,7))&m&(ung>=-6)&(ung<34)]=3
    out={};MM={}
    for i in list(range(15))+[20,21]:
        m=lab==i
        if m.sum()*px*px<.03*k: continue
        a,nn=label(m);zz=np.bincount(a.ravel());zz[0]=0;m=np.isin(a,np.flatnonzero(zz>=max(.3*zz.max(),8)));f=gf(sd(m),2.4);p=poli(f,.05*k*min(1.,m.sum()*px*px/(.8*k*k)) if i!=14 else .02,amin=.02*k*k,sus=2)
        if p: out[str({20:'L',21:'P'}.get(i,i*2))]=p;MM[i]=f>.045*k
    # somatotopie: linii de separare si litere
    reg='C' if n<=8 else 'T' if n<=20 else 'L' if n<=25 else 'S';lit=[];lin=[]
    def imparte(m,t,lt,inv=False): # t creste de la prima la ultima litera
        v=np.sort(t[m]);N=len(lt)
        for j in range(1,N):
            th=v[int(len(v)*j/N)];
            for q in find_contours(np.where(m,t,np.nan),th):
                if len(q)*px>.35*k: q=q*px;u=approximate_polygon(np.c_[q[:,1],q[:,0]+YY[0]],.02);lin.append(np.round(u*100).astype(int).ravel().tolist())
        for j,a in enumerate(lt):
            s=m&(X>.03)&(t>=v[int(len(v)*j/N)])&(t<=v[min(int(len(v)*(j+1)/N),len(v)-1)]);dd=edt(np.pad(s,1))[1:-1,1:-1];u=np.unravel_index((dd-.02*np.hypot(*(np.indices(s.shape)-np.argwhere(s).mean(0)[:,None,None]))).argmax(),s.shape);lit.append([a,int(round(XX[u[1]]*100)),int(round(YY[u[0]]*100)),int(round(dd.max()*px*100))])
    jos={'C':'CTLS','T':'TLS','L':'LS','S':'S'}[reg];ext=np.maximum(C,.02);rr=dG/(dG+ext)
    if 0 in MM:
        top=X/np.maximum(yp+1.1*k-Y,.05);a={'C':'SLT','T':'SLT' if n<=14 else 'SLT','L':'SL','S':'S'}[reg]
        if len(a)>1: imparte(MM[0],top,a)
        if 1 in MM: imparte(MM[1],top,'TC' if n<=8 else 'T') if n<=8 else None
    if 2 in MM and len(jos)>1: imparte(MM[2],rr,jos)
    if 6 in MM and len(jos)>1: imparte(MM[6],rr,jos)
    Z=F[15:18].argmax(0);gz=[poli(gf(sd((G>0)&(Z==i)),1.5),0,.02,.02,1) for i in range(3)]
    # peretele: 40 de puncte pe jumatate de contur (din posterior spre anterior) si tractul de sub fiecare
    a_=np.linspace(0,np.pi,40);ra=np.interp(a_,e_,re);par=[]
    for a,rr_ in zip(a_,ra):
        c_='';
        for q_ in(.3*k,.5*k):
            u=(int(np.clip((cy-np.cos(a)*(rr_-q_)-YY[0])/px,0,len(YY)-1)),int(np.clip(np.sin(a)*(rr_-q_)/px,0,len(XX)-1)))
            i=next((i for i in MM if MM[i][u]),None)
            if i is not None: c_={20:'L',21:'P'}.get(i,str(i*2));break
        par+=[[int(round(np.sin(a)*rr_*100)),int(round((cy-np.cos(a)*rr_)*100)),c_]]
    ar=lambda p:p[0] if p else []
    return dict(z=z,n=n,c=ar(poli(C2,0,.012)),g=ar(poli(G,0,.012)),gz=[ar(p) for p in gz],i=ar(poli(iml,0,.012,.01)) if iml is not None else [],cc=[int(yc*100),int(11*k)],sp=[int(yp*100),int(YY[C[:,0]>0].min()*100)],t=out,lit=lit,lin=lin,w=par)
if __name__=='__main__':
    zs=list(range(44,990,6)) if len(sys.argv)<2 else [int(a) for a in sys.argv[1:]]
    with Pool(3) as p: R=[r for r in p.map(felie,zs) if r]
    pickle.dump(R,open(W+'out/m_sect.pkl','wb'));
    # nivelul fiecarei sectiuni in corp: aceeasi asezare pe discurile intervertebrale ca in b_cord.py
    z2y=PchipInterpolator(*np.load(W+'out/z2y.npy'))
    for r in R: r['y']=round(float(z2y(r['z']*.5-561.84)),2)
    R.sort(key=lambda r:-r['y'])
    for r in R: r['w']=[[a,b] for a,b,_ in r['w']]+[[c for *_,c in r['w']]]
    e=[r['w'][-1] for r in R]
    for i,r in enumerate(R): r['w'][-1]=[max(set(v:=[q[k] for q in e[max(i-4,0):i+5]]),key=v.count) for k in range(40)]
    for r in R:
        e=r['w'][-1]
        for k in range(40): e[k]=e[k] or next((e[j] for d in range(1,4) for j in(k-d,k+d) if 0<=j<40 and e[j]),'')
    ar_=lambda p:abs(np.dot(p[::2],np.roll(p[1::2],-1))-np.dot(p[1::2],np.roll(p[::2],-1)))/2e4
    for r in R:
        if 'L' in r['t']:
            r['t']['L']=[p for p in r['t']['L'] if ar_(p)>.05]
            if not r['t']['L']: del r['t']['L']
    # un tract nu dispare intre doua niveluri in care exista: golurile scurte iau conturul celui mai apropiat nivel
    for k in {k for r in R for k in r['t']}:
        a=[i for i,r in enumerate(R) if k in r['t']]
        for p,q in zip(a,a[1:]):
            for i in range(p+1,q): R[i]['t'][k]=R[p if i-p<=q-i else q]['t'][k]
        print(k,'niveluri',len(a),'goluri',a[-1]-a[0]+1-len(a),R[a[0]]['n'],R[a[-1]]['n'])
    s=json.dumps(R,separators=(',',':'));open(W+'site/data/maduva-sectiuni.json','w').write(s);print(len(R),len(s)/1e6,R[0]['y'],R[-1]['y'],[(r['n'],len(r['t'])) for r in R][::12])
