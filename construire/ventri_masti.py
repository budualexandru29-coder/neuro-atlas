# Mastile ventriculilor (rulat de ventri.py)
X_=W+'ex/';o=np.array([-46.,-92.,-62.]);n=np.array([368,496,384]);MZ=[o[k]+h*np.arange(n[k]) for k in(2,1,0)]
A2=np.load(X_+'A200.npy')[:3,3];U=np.load(X_+'u200.npy',mmap_mode='r');A4=np.load(X_+'A400.npy')[:3,3];AS=np.load(X_+'aseg400.npy',mmap_mode='r')
i0=[int((m[0]-a)/.2)-4 for m,a in zip(MZ,A2[::-1])];i1=[int((m[-1]-a)/.2)+6 for m,a in zip(MZ,A2[::-1])];su=np.asarray(U[i0[0]:i1[0],i0[1]:i1[1],i0[2]:i1[2]])
from scipy.ndimage import zoom,affine_transform
off=[(m[0]-a)/.2-i for m,a,i in zip(MZ,A2[::-1],i0)];I=affine_transform(gf(su.astype(np.float32),.6),[h/.2]*3,off,output_shape=tuple(n[::-1]),order=1)
ix=[np.round((m-a)/.4).astype(int) for m,a in zip(MZ,A4[::-1])];A=np.asarray(AS[ix[0]][:,ix[1]][:,:,ix[2]]);x=MZ[2][None,None,:];y=MZ[1][None,:,None];z=MZ[0][:,None,None]
say('imagine',np.percentile(I[A==4],[5,50,95]).round(),np.percentile(I[A==2],[5,50]).round(),np.percentile(I[A==3],[5,50]).round())
EX=lambda M,r:E(~M)<=r;INC=lambda M,r:E(EX(M,r))>r
def corp(rx,exc=''): # mastile structurilor vecine din model
    M=np.zeros(tuple(n[::-1]),bool)
    for s in SS:
        if re.match(rx,s['id']): P,f=ia(s);M|=umple(ap(Ti,P),f,o,n,h)
    return M
DA=I<70;OUT={}
VEC=corp(r'(thalamus|hippocampus|corpus-amygdaloideum|nucleus-caudatus)-[sd]$|fornix$|corpus-callosum-(truncus|genu|rostrum|splenium)|commissura-ant|hypothalamus-[sd]$');TR=corp(r'(pons|mesencephalon|medulla-oblongata|lamina-tecti|colliculus-(sup|inf))|lobul.*cerebelli|corpus-medullare|substantia-grisea-centralis');say('vecini')
def mare(M,k=1): l,_=label(M,np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;t=np.argsort(-c)[:6];say('  bucati mm3',(c[t]*h**3).round(1).tolist());return l==t[0]
AF=EX((A==0)|(A==24),0)
def creste(S0,r,int_): # lichidul din imagine legat de samanta, la cel mult r mm de ea
    P=DA&EX(S0,r)&int_|S0;l,_=label(P);u=np.unique(l[S0]);return np.isin(l,u[u>0])
def drum(M,a,b,raza,cost): # leaga punctul a de b prin locul cel mai intunecat
    from skimage.graph import route_through_array
    g=lambda p:tuple(int(round((p[k]-o[k])/h)) for k in(2,1,0));lo=np.maximum(np.minimum(g(a),g(b))-np.array([14,14,14]),0);hi=np.minimum(np.maximum(g(a),g(b))+15,M.shape);w=tuple(slice(p,q) for p,q in zip(lo,hi));T_,c=route_through_array(cost[w],np.array(g(a))-lo,np.array(g(b))-lo,geometric=True);p=gf(np.array(T_,float),[5,0]);p[0],p[-1]=T_[0],T_[-1]
    t=np.ones([q-r for r,q in zip(lo,hi)],bool);q=np.concatenate([np.linspace(u,v,4) for u,v in zip(p,p[1:])]).round().astype(int);t[tuple(q.T)]=False;M[w]|=E(t)<=raza;return (p[::4]+lo)[:,::-1]*h+o
TR=EX(E(TR)>.45,.5);cost=1+np.clip(I-45,0,160)/12;ext=(A==0)|(A==24);SAC=INC(np.isin(A,(2,41,4,43,5,44,31,63,30,62,77,17,53,18,54,251,252,253,254,255)),.4);GM=np.isin(A,(3,42))
OUT={}
def lateral(sd):
    k,lat=dict(s=((4,5,31),x<0),d=((43,44,63),x>0))[sd];c,t,pl=k;S1=INC(np.isin(A,k)&lat,.6)
    M=creste(S1&~VEC,1.8,lat&~np.isin(A,(14,15,24,0))&(np.abs(x)>.8)&~VEC)
    # cornul occipital: lumenul continua in substanta alba mai departe decat segmentarea grosiera
    P=EX(E(DA&lat&~GM&~ext&~VEC&(y<-45)&EX(S1,22))>.3,.45)&lat&(y<-45)&DA;l,_=label(P|M);M|=(l==np.bincount(l[M]).argmax())&P
    # cornul temporal: lichidul si plexul din jurul fetelor superioara si laterala ale hipocampului
    P=(I<88)&lat&~VEC&~ext&~GM&(y<-3)&(z<3)&EX(A==t,5.)&(np.abs(x)>19);P=EX(E(P)>.3,.4)&P|(A==t)&~VEC;l,_=label(P);u=np.unique(l[A==t]);C=INC(np.isin(l,u[u>0]),1.3)&~VEC&~ext&lat;M=INC(M,1.)&~VEC&lat|C
    for _ in range(4): # bucatile ramase despartite se leaga prin lumenul ingust
        l,q=label(M,np.ones((3,3,3)));cc=np.bincount(l.ravel());cc[0]=0;t_=[a for a in np.argsort(-cc) if cc[a]*h**3>20];say(sd,'bucati',(cc[t_]*h**3).round(1).tolist());M=np.isin(l,t_)
        if len(t_)<2: break
        a=l==t_[0];r=M&~a;p=np.stack(np.nonzero(r),1);d,j=KD(np.stack(np.nonzero(a),1)[::3]).query(p[::2]);b=np.stack(np.nonzero(a),1)[::3][j[d.argmin()]];q=p[::2][d.argmin()];f=lambda v:v[::-1]*h+o;w=drum(M,f(q),f(b),1.5,cost+np.where(VEC,30,0)+np.where(ext,20,0));say('  legat',d.min()*h,f(q).round(1).tolist(),f(b).round(1).tolist())
    return M&~VEC
from concurrent.futures import ThreadPoolExecutor as TP
with TP(2) as p: OUT['s'],OUT['d']=p.map(lateral,'sd')
S3=INC((A==14)&(np.abs(x)<5),.5);M3=mare(INC(creste(S3&~VEC,1.5,~np.isin(A,(4,43,0,24))&(np.abs(x)<4.5)&~VEC&(z>-19)),.5)&~VEC);LB=OUT['s']|OUT['d'];M3&=~LB
S4=INC((A==15),.5);M4=mare(INC(creste(S4&DA,1.8,~ext&(z<-13)&(z>-57)&(np.abs(x)<18)&(y<-28)),.5)&(I<95))
F=lambda M,g:(lambda q:np.array([(q[k]).mean() for k in range(3)])[::-1]*h+o)([a for a in np.nonzero(M&g)]);p3=np.stack(np.nonzero(M3),1);fz=p3[np.argmin((p3[:,1]*h+o[1])+.6*(p3[:,0]*h+o[2]))][::-1]*h+o;p4=np.stack(np.nonzero(M4),1);sus=p4[np.argmax(p4[:,0])][::-1]*h+o;say('V3 capat posterior',fz,'V4 varf',sus)
AQ=np.zeros_like(M3);w=drum(AQ,fz,sus,.72,cost+np.where(np.abs(x)>1.8,40,0));say('apeduct',w[::6].round(1).tolist());
for sd,q in(('s',-1),('d',1)): # gaurile interventriculare
    a=np.stack(np.nonzero(OUT[sd]&(y>-8)&(y<12)&(z<14)),1);b=np.stack(np.nonzero(M3&(z>-6)&(y>-6)),1);d,j=KD(b).query(a);k=(d+0*a[:,0]).argmin();B_=np.zeros_like(M3);f=lambda v:v[::-1]*h+o;w=drum(B_,f(a[k]),f(b[j[k]]),1.,cost);say('Monro',sd,d.min()*h,f(a[k]).round(1).tolist(),f(b[j[k]]).round(1).tolist());OUT[sd]|=B_&~M3
np.savez_compressed('/tmp/au/vent0.npz',I=I.clip(0,255).astype(np.uint8),VEC=VEC,TR=TR,Ms=OUT['s'],Md=OUT['d'],M3=M3,M4=M4,Ma=AQ)
