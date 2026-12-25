# Nervii si vasele, redesenate ca tuburi continue din liniile centrale (tub.py): imbinari line, capete rotunjite, traseu corectat langa creierul ex vivo -> out/rep_t.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter1d,median_filter
R=pickle.load(open(W+'out/tub.pkl','rb'));BS=pickle.load(open(W+'out/b_bs.pkl','rb'));CO=pickle.load(open(W+'out/b_cord.pkl','rb'))
unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
arc=lambda c:np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))]
def esant(c,r,ds): # esantionare uniforma pe un spline care trece prin puncte
    s=arc(c);k=np.r_[True,np.diff(s)>1e-4];c,r,s=c[k],r[k],arc(c[k]);L=s[-1];n=int(np.clip(np.ceil(L/ds),4,4000))+1;t=np.linspace(0,L,n)
    P=CubicSpline(np.sqrt(s) if 0 else s,c)(t) if len(c)>3 else np.c_[[np.interp(t,s,c[:,i]) for i in range(3)]].T
    lin=np.c_[[np.interp(t,s,c[:,i]) for i in range(3)]].T;d=np.linalg.norm(P-lin,axis=1);rr=np.interp(t,s,r);P=np.where((d<rr*1.5)[:,None],P,lin);return P,rr
def nt(c,sig): # netezire cu capete fixe
    if len(c)<5: return c
    m=min(len(c)-1,int(4*sig)+1);p=np.pad(c,((m,m),)+((0,0),)*(c.ndim-1),mode='reflect',reflect_type='odd');return gaussian_filter1d(p,sig,axis=0,mode='nearest')[m:-m]
class Tub:
    def __init__(s,la,side,g,c,r): s.la,s.side,s.g,s.r0=la,side,g,float(np.median(r));s.ds=float(np.clip(.7*s.r0,.12,1.));s.c,s.r=esant(np.asarray(c,float),np.asarray(r,float),s.ds);s.g=='vn' and setattr(s,'r',gaussian_filter1d(s.r,9,mode='nearest'));s.g in('ar','vn') and setattr(s,'c',nt(s.c,2.2));s.net();s.cap=['liber','liber']
    def net(s): s.c=nt(s.c,1.6);s.r=np.maximum(gaussian_filter1d(median_filter(s.r,3,mode='nearest') if len(s.r)>9 else s.r,2.2,mode='nearest'),.04)
    def muta(s,e,P,L): # capatul e ajunge in P; deplasarea scade lin pe lungimea L
        a=arc(s.c);d=a if e==0 else a[-1]-a;L=min(L,a[-1]*.9);w=np.clip(1-d/L,0,1);w=w*w*(3-2*w);s.c=s.c+w[:,None]*(np.asarray(P)-s.c[0 if e==0 else -1])
    def raza(s,e,rn,L):
        a=arc(s.c);d=a if e==0 else a[-1]-a;w=np.clip(1-d/max(L,1e-6),0,1);w=w*w*(3-2*w);s.r=s.r*(1-w)+rn*w
    def dir(s,e): k=min(4,len(s.c)-1);return unit(s.c[0]-s.c[k]) if e==0 else unit(s.c[-1]-s.c[-1-k])
def cale(P,ds=.4): P=np.array(P,float);t=np.r_[0,np.cumsum(np.sqrt(np.linalg.norm(np.diff(P,axis=0),axis=1)))];cs=CubicSpline(t,P);u=np.linspace(0,t[-1],400);q=cs(u);a=arc(q);n=max(int(a[-1]/ds),5);x=np.linspace(0,a[-1],n+1);return np.c_[[np.interp(x,a,q[:,i]) for i in range(3)]].T
TT=[];BL=[]
if not R[('Nervus cochlearis','r')]['tub']: R[('Nervus cochlearis','r')]['tub']=[(c*[-1,1,1],r_) for c,r_ in R[('Nervus cochlearis','l')]['tub']]
for (la,sd),x in R.items():
    if la.startswith(('Nervus, bulbus','Nervus opticus','Tractus opticus','Radices anteriores','Radices posteriores','Cauda equina','Radix sensoria','Radix motoria','Nervus trigeminus')): continue
    for c,r in x['tub']:
        if len(c)>=3 and arc(c)[-1]>.5: TT.append(Tub(la,sd,x['g'],c,r))
    for a,b in x['bloc']: BL.append((la,sd,x['g'],a,b))
_q=[(la,sd,g,a,b) for la,sd,g,a,b in BL if la=='Arteria communicans anterior'];BL=[x for x in BL if x[0]!='Arteria communicans anterior']
for la,sd,g,a,b in _q: c=cale([[-4.1,1618.9,28.4],[-1.5,1618.4,28.9],[1.5,1618.4,28.9],[4.,1618.9,28.4]],.4);TT.append(Tub(la,sd,g,c,np.full(len(c),.7))) # intre cele doua cerebrale anterioare, unde se termina segmentele A1
print(len(TT),'tuburi',len(BL),'blocuri')
# ---------- traseul nervilor cranieni langa trunchiul real ----------
bs=[r for r in BS if r['g']=='bs'];Vb=np.concatenate([r['v'] for r in bs]);Nb=np.concatenate([r['n'] for r in bs]);tb=cKDTree(Vb)
def sd(p,k=10): d,i=tb.query(p,k=k);w=1/(d+.05);return (((p[:,None]-Vb[i])*Nb[i]).sum(2)*w).sum(1)/w.sum(1),unit((Nb[i]*w[...,None]).sum(1))
pr=lambda p:Vb[tb.query(p)[1]]                     # punctul de pe suprafata trunchiului
M=lambda *q:mni(np.array([q],float))[0]
og=lambda p:np.array(p)*[-1,1,1]
def impinge(c,r,dela,it=60,j=.25): # de la indicele `dela` inainte, linia ramane in afara trunchiului
    for _ in range(it):
        s,n=sd(c);k=(s<r+j)&(np.arange(len(c))>=dela);
        if not k.any(): break
        c=c+(np.where(k,r+j-s,0)*.6)[:,None]*n;m=c.copy();m[1:-1]=.25*c[:-2]+.5*c[1:-1]+.25*c[2:];w=np.clip((np.arange(len(c))-dela)/4,0,1)[:,None];c=c*(1-w)+m*w
    return c
rp=lambda n,*kv:np.interp(np.linspace(0,1,n),[k for k,_ in kv],[v for _,v in kv])
tubs=lambda la,sd:sorted([t for t in TT if t.la.startswith(la) and t.side==sd],key=lambda t:-arc(t.c)[-1])
nou=[]
for sd_,m in(('l',1),('r',-1)):
    X=lambda p:np.array(p,float)*[m,1,1]
    # III: din fosa interpedunculara, pe langa hipofiza, spre fisura orbitara
    t=tubs('Nervus oculomotorius',sd_)[0]
    if t.c[0][2]>t.c[-1][2]: t.c=t.c[::-1];t.r=t.r[::-1]
    e=pr(X(M(-4.5,-21,-20)));i=np.argmax(t.c[:,2]>22);rest=t.c[i:];c=np.r_[cale([t.c[0],t.c[0]*.45+e*.55+[0,-.3,0],e,e+[m*1.5,-.5,4],X([8.5,1603.5,8]),rest[0]]),rest[1:]];k=np.argmin(np.linalg.norm(c-e,axis=1));c=impinge(c,.9,k+2);n=len(c);a=arc(c);t.c=c;t.r=np.interp(a,[0,a[k],a[k]+4,a[k]+22,a[k]+45,a[-1]],[.3,.9,.95,.9,.45,.2]);t.ds=.4
    for q in tubs('Nervus oculomotorius',sd_)[1:]:
        if np.abs(q.c[:,2]).max()<25 and q.c[:,2].max()<5: q.x=1            # radicule desenate prin mijlocul puntii
    # IV: iese dorsal, sub coliculul inferior, ocoleste pedunculul
    t=tubs('Nervus trochlearis',sd_)[0]
    if t.c[0][2]>t.c[-1][2]: t.c=t.c[::-1];t.r=t.r[::-1]
    e=pr(X(M(-4,-38,-20)));i=np.argmax(t.c[:,2]>20);rest=t.c[i:];l1=pr(X(M(-16,-31,-20)));l2=pr(X(M(-18,-22,-20)));l3=pr(X(M(-15,-13,-22)));c=np.r_[cale([t.c[0],t.c[0]*.4+e*.6,e,l1*.5+e*.5+[0,0,-2],l1+[m*1.,0,-.5],l2+[m*1.2,0,0],l3+[m*1.2,-.5,1],rest[0]]),rest[1:]];k=np.argmin(np.linalg.norm(c-e,axis=1));c=impinge(c,.45,k+2);a=arc(c);t.c=c;t.r=np.interp(a,[0,a[k],a[-1]],[.25,.45,.2]);t.ds=.3
    # V: radacina senzitiva si cea motorie, ganglionul in cavumul lui Meckel, apoi cele trei ramuri
    e=pr(X(M(-16.5,-21,-33.5)));ga=X([21.,1589.5,3.]);fo=X([23.0,1576.7,15.3]);nuc=e*.62+X([7,1592,-22])*.38;d=unit(ga-e)
    nr=sd(e[None])[1][0];c=cale([nuc,e-nr*1.-d*2.5,e+nr*.4+d*1.5,e+nr*1.4+d*7,ga]);k=np.argmin(np.linalg.norm(c-e,axis=1));c=impinge(c,2.,k+2);a=arc(c);nou.append(('Radix sensoria nervi trigemini',sd_,c,np.interp(a,[0,a[k]-4,a[k]-.5,a[k]+3.5,a[-1]-3,a[-1]],[.8,2.2,2.5,1.95,1.9,2.3])))
    of=np.array([-m*1.6,1.9,.3]);c=cale([nuc+of,e+of*1.25-nr-d*2,e+nr*.5+d*1.5+of*1.3,e+nr*1.4+d*7+of*1.1,ga*.4+e*.6+of,ga+[-m*1.4,-1.5,1],ga*.5+fo*.5+[-m*1.3,-.4,0]]);k=np.argmin(np.linalg.norm(c-e-of,axis=1));c=impinge(c,.6,k+2);nou.append(('Radix motoria nervi trigemini',sd_,c,rp(len(c),(0,.4),(.2,.6),(1,.55))))
    c=cale([ga-d*2.2,ga,ga+unit(fo-ga)*4,fo*.75+ga*.25,fo]);a=arc(c);nou.append(('Nervus trigeminus (V)',sd_,c,np.interp(a,[0,1.5,3.5,6,9,a[-1]],[2.1,3.,3.1,2.5,1.9,1.7])))
    for la,zt,r1,of in(('Nervus ophthalmicus',30,1.15,[-m*.8,1.6,1.2]),('Nervus maxillaris',30,1.45,[m*.3,.3,1.8])):
        t=[t for t in tubs(la,sd_) if np.linalg.norm(t.c-X([10.3,1602.9,-6.9]),axis=1).min()<1.5][0]
        if t.c[0][2]>t.c[-1][2]: t.c=t.c[::-1];t.r=t.r[::-1]
        i=np.argmax(t.c[:,2]>zt);s0=ga+np.array(of);c=np.r_[cale([ga,s0,s0*.5+t.c[i]*.5,t.c[i],t.c[min(i+4,len(t.c)-1)]]),t.c[min(i+4,len(t.c)-1)+1:]];a=arc(c);t.c=c;w=np.clip(1-(a-6)/45,0,1);t.r=np.interp(a,np.linspace(0,a[-1],len(t.r)),t.r)*(1-w)+r1*w;t.ds=.5
    for la in('Divisio anterior nervi mandibularis','Divisio posterior nervi mandibularis','Ramus meningeus nervi maxillaris'):
        for t in tubs(la,sd_):
            for e_ in(0,-1):
                if np.linalg.norm(t.c[e_]-fo)<1.5 and not la.startswith('Ramus'): t.raza(e_,1.25 if 'post' in la else 1.05,14)
    # VI, VII, VIII...: portiunea de dupa iesire nu mai trece prin punte
    for la in('Nervus abducens','Nervus facialis','Nervus vestibulocochlearis','Nervus glossopharyngeus','Nervus vagus','Nervus accessorius','Nervus hypoglossus'):
        for t in tubs(la,sd_):
            s,_=sd(t.c);ins=s<0
            if not ins.any() or ins.all(): continue
            if ins[-1] and not ins[0]: t.c=t.c[::-1];t.r=t.r[::-1];ins=ins[::-1]
            if not ins[0]: continue
            if la=='Nervus abducens': # iese din santul bulbopontin si urca pe fata anterioara a puntii
                I=np.where((np.abs(Vb[:,0]-m*4.6)<.5)&(np.abs(Vb[:,1]-1580.6)<.5)&(Vb[:,2]>-22))[0]
                if not len(I): I=np.where((np.abs(Vb[:,0]-m*4.6)<1.5)&(np.abs(Vb[:,1]-1580.6)<1.5)&(Vb[:,2]>-26))[0]
                e=Vb[I[Vb[I,2].argmax()]];f1=pr(e+[m*.4,6,9]);f2=pr(e+[m*1.2,13,14]);i=np.argmax(t.c[:,2]>16);t.c=np.r_[cale([t.c[0],e-[0,0,1.5],e+[0,-.2,1.2],f1+[0,0,1.2],f2+[0,.5,1.6],t.c[i]]),t.c[i+1:]];a=arc(t.c);t.r=np.interp(a,[0,8,a[-1]-20,a[-1]],[.35,.6,.45,.2]);k=np.argmin(np.linalg.norm(t.c-e,axis=1))
            else: k=np.where(~ins)[0][0]
            t.c=impinge(t.c,np.minimum(t.r,.6),k+2)
for la,sd_,c,r in nou: t=Tub(la,sd_,'nc',c,r);TT.append(t)
TT=[t for t in TT if not hasattr(t,'x')]
# ---------- maduva: radacinile pleaca din segmentul lor si coboara pana la ganglion; coada de cal ----------
seg={r['key']:r['v'] for r in CO if r['g']=='ms'};Vc=np.concatenate(list(seg.values()));tc=cKDTree(Vc);yy,zz=pickle.load(open(W+'out/cen.pkl','rb'));cz=lambda y:np.interp(y,yy,zz)
ys={k:(v[:,1].min()+v[:,1].max())/2 for k,v in seg.items()}
hw=lambda y:np.array([np.abs(Vc[np.abs(Vc[:,1]-y)<3][:,0]).max(initial=.8),np.ptp(Vc[np.abs(Vc[:,1]-y)<3][:,2])/2 if (np.abs(Vc[:,1]-y)<3).any() else .8])
LV=['C%d'%i for i in range(2,9)]+['T%d'%i for i in range(1,13)]+['L1','L2'];GG={}
for sd_,m in(('l',1),('r',-1)):
    G=sorted([a.mean(0) for la,s,g,a,b in BL if la=='Ganglia spinalia' and s==sd_],key=lambda p:-p[1]);assert len(G)==21
    for nume,ant in(('Radices anteriores nervorum spinalium',1),('Radices posteriores nervorum spinalium',-1)):
        for n,g in zip(LV,G):
            y0=min(ys[n],g[1]+75 if n[0]!='L' else 9e9);w,d=hw(y0);nf=3 if n[0]!='T' else 2;h=(5.5 if n[0]=='C' else 8 if n[0]=='T' else 4)
            for q in range(nf): # radacina se rasfira in cateva filamente, ca in realitate
                yq=y0+(q-(nf-1)/2)*h/nf*1.1;z=cz(yq);p0=np.array([m*w*(.42 if ant>0 else .52),yq,z+ant*d*.72]);g1=g+[0,0,ant*(.7 if ant>0 else .4)]
                L=max(yq-g[1],2);x1=m*(w+1.2);ym=yq-min(L*.35,8)
                P=[p0,[m*w*.95,yq-min(L*.12,3),z+ant*d*.75]]
                if L>26: P+=[[x1,yq-L*.35,cz(yq-L*.35)+ant*1.6],[x1+m*.4,g[1]+max(min(L*.3,17),15),cz(g[1]+17)+ant*1.6]]
                yt=min(yq*.35+g[1]*.65+.5,g[1]+7);P+=[g1*.55+np.array([x1,g[1]+(yt-g[1])/.45*.9,cz(g[1])+ant*1.5])*.45,g1]
                c=cale(P,.8);TT.append(Tub(nume,sd_,'pr',c,rp(len(c),(0,.24),(.5,.32),(1,.5))))
    # coada de cal
    C_=[(c if c[0][1]>c[-1][1] else c[::-1]) for c,r in R[('Cauda equina','m')]['tub'] if m*c.mean(0)[0]>0];lung=max(C_,key=lambda c:np.ptp(c[:,1]));o=np.argsort(lung[:,1]);cx=lambda y:np.interp(y,lung[o,1],lung[o,2])
    ram=sorted([c for c in C_ if abs(abs(c[0][0])-1.7)<.4 and np.ptp(c[:,1])<60],key=lambda c:-c[0][1]);dupa=[c for c in C_ if abs(abs(c[0][0])-1.7)>=.4]
    for n,c in zip(['L3','L4','L5','S1','S2','S3','S4'],ram):
        for ant in(1,-1):
            for q in range(2):
                y0=ys[n]+(q-.5)*2.5;w,d=hw(y0);z=cz(y0);k='L3L4L5S1S2S3S4'.index(n)//2;x=m*(4.6-.55*k);dz=ant*(.8+.25*k)+(q-.5)*.9;yb=c[0][1]
                P=[[m*w*.5,y0,z+ant*d*.7],[m*w*1.02,y0-4,z+ant*d*.8]]
                for f_ in(.25,.55,.85): yv=y0-4+(yb+8-y0+4)*f_;zc=cx(yv) if yv<1138 else cz(yv)*max(0,(yv-1138)/30)+cx(1138)*(1-min(1,max(0,(yv-1138)/30)));P.append([x+(q-.5)*m*.7,yv,zc+dz])
                P+=[c[2]+[0,(q-.5)*.6,ant*.45],c[len(c)//2]+[0,0,ant*.35],c[-1]];z_=cale(P,.9);TT.append(Tub('Cauda equina','m','pr',z_,rp(len(z_),(0,.26),(.6,.34),(1,.42))))
    for c in dupa: TT.append(Tub('Cauda equina','m','pr',c,np.full(len(c),.45)))
y=np.linspace(min(ys.values())-1,875,60);c=np.c_[y*0,y,[cx(v) if v<1100 else cz(v) for v in y]];c[:,2]=nt(c[:,2],3);TT.append(Tub('Cauda equina','m','pr',c,rp(60,(0,.6),(.1,.35),(1,.3)))) # filul terminal
# ---------- imbinari ----------
SIS={'ar':0,'vn':1};sis=lambda t:SIS.get(t.g,2)
for S_ in(0,1,2):
    Q=[t for t in TT if sis(t)==S_]
    ctr=[a.mean(0) for la,s,g,a,b in BL if SIS.get(g,2)==S_];rb=[np.ptp(a,0).min()/2 for la,s,g,a,b in BL if SIS.get(g,2)==S_]
    # 1) capat la capat
    E_=[(t,e) for t in Q for e in(0,1)];P=np.array([t.c[0 if e==0 else -1] for t,e in E_]);rr=np.array([t.r[0 if e==0 else -1] for t,e in E_]);T3=cKDTree(P);cand=[]
    for i,j in T3.query_pairs(max(4*np.median(rr),2.)):
        a,b=E_[i],E_[j];d=np.linalg.norm(P[i]-P[j])
        if a[0] is b[0] or d>1.3*(rr[i]+rr[j])+.15: continue
        u=-(a[0].dir(a[1])@b[0].dir(b[1]));q=min(rr[i],rr[j])/max(rr[i],rr[j])
        if u>.35 and q>(.5 if S_==2 else .3): cand.append((u+q-d/(rr[i]+rr[j]+.1)*.5+(a[0].la==b[0].la)*.2,i,j))
    luat=set();nc=0
    for _,i,j in sorted(cand,reverse=True):
        if i in luat or j in luat: continue
        luat|={i,j};nc+=1;(a,ea),(b,eb)=E_[i],E_[j];p=(P[i]*rr[i]+P[j]*rr[j])/(rr[i]+rr[j]);rm=(rr[i]+rr[j])/2
        for t,e in((a,ea),(b,eb)): t.muta(e,p,12*rm);t.raza(e,rm,10*rm);t.cap[e]='cont'
        # tangenta comuna: netezesc cele doua linii ca pe una singura
        k=min(len(a.c)-1,len(b.c)-1,14);A=a.c[:k+1][::-1] if ea==0 else a.c[-k-1:];B=b.c[:k+1] if eb==0 else b.c[-k-1:][::-1];h=max(a.ds,b.ds);J=np.r_[A,B[1:]];J2=nt(J,2.5);w=np.minimum(np.arange(len(J)),np.arange(len(J))[::-1])/k;J2=J+(J2-J)*np.minimum(1,w*3)[:,None];A,B=J2[:k+1],J2[k:]
        if ea==0: a.c[:k+1]=A[::-1]
        else: a.c[-k-1:]=A
        if eb==0: b.c[:k+1]=B
        else: b.c[-k-1:]=B[::-1]
    # 2) capat in peretele altui tub: intra pana la axul lui, cu baza evazata
    CC=np.concatenate([t.c for t in Q]);RR=np.concatenate([t.r for t in Q]);ow=np.concatenate([np.full(len(t.c),i) for i,t in enumerate(Q)]);T3=cKDTree(CC);ne=0;lib=[]
    for x,(t,e) in enumerate(E_):
        if x in luat: continue
        p=t.c[0 if e==0 else -1];r=t.r[0 if e==0 else -1]
        if len(ctr):
            dc=np.linalg.norm(np.array(ctr)-p,axis=1);k=dc.argmin()
            if dc[k]<rb[k]*1.6+r: t.cap[e]='ganglion';continue
        I=T3.query_ball_point(p,max(6*r,3.));me=Q.index(t);I=[i for i in I if ow[i]!=me and np.linalg.norm(CC[i]-p)<RR[i]+1.6*r+.35]
        if not I: lib.append((t,e));continue
        i=max(I,key=lambda i:RR[i]-.6*np.linalg.norm(CC[i]-p));Ri=RR[i];t.muta(e,CC[i],max(8*r,3*Ri));ne+=1;t.cap[e]='ram'
        if Ri>r*1.15: a=arc(t.c);d=a if e==0 else a[-1]-a;fl=min(.85*Ri,1.7*r)-r;t.r=t.r+fl*np.exp(-np.maximum(d-Ri*.8,0)/(1.1*r+.1))*(d<a[-1]*.6)
    # 3) capete libere: se subtiaza
    for t,e in lib:
        p=t.c[0 if e==0 else -1]
        if S_==2 and sd(p[None])[0][0]<.5: continue
        a=arc(t.c);r=t.r[0 if e==0 else -1];t.raza(e,r*(.4 if r<3 else .97),min(14*r,a[-1]*.4) if r<3 else 1)
    print(['artere','vene','nervi'][S_],len(Q),'continuari',nc,'ramuri',ne,'libere',len(lib))
# ---------- suprafata ----------
def tubul(t):
    c,r=t.c,t.r;c,r=esant(c,r,max(t.ds*.8,.1));T_=unit(np.gradient(c,axis=0));keep=[0];ac=0
    for i in range(1,len(c)-1): # inele mai dese in curbe
        ac=np.arccos(np.clip(T_[i]@T_[keep[-1]],-1,1));l=np.linalg.norm(c[i]-c[keep[-1]])
        if ac>.22 or abs(r[i]/r[keep[-1]]-1)>.07 or l>14*r[i]+1: keep.append(i)
    keep.append(len(c)-1);c,r,T_=c[keep],r[keep],T_[keep]
    k=7 if np.median(r)<.4 else 8 if np.median(r)<.75 else 10 if r.max()<1.3 else 12 if r.max()<1.8 else 18 if r.max()<4 else 32
    u=np.cross(T_[0],[0,0,1.] if abs(T_[0][2])<.9 else [1.,0,0]);u=unit(u);U=[u]
    for i in range(1,len(c)): u=u-T_[i]*(u@T_[i]);u=unit(u);U.append(u)
    U=np.array(U);Vv=np.cross(T_,U);sl=np.gradient(r)/np.maximum(np.gradient(arc(c)),1e-6);sl=np.clip(sl,-1,1)
    C=[];Rr=[];Ts=[];Us=[];Vs=[];Sl=[]
    for a in(80,55,28): a=np.radians(a);C.append(c[0]-T_[0]*r[0]*np.sin(a));Rr.append(r[0]*np.cos(a));Ts.append(T_[0]);Us.append(U[0]);Vs.append(Vv[0]);Sl.append(np.tan(a))
    C+=list(c);Rr+=list(r);Ts+=list(T_);Us+=list(U);Vs+=list(Vv);Sl+=list(sl)
    for a in(28,55,80): a=np.radians(a);C.append(c[-1]+T_[-1]*r[-1]*np.sin(a));Rr.append(r[-1]*np.cos(a));Ts.append(T_[-1]);Us.append(U[-1]);Vs.append(Vv[-1]);Sl.append(-np.tan(a))
    C,Rr,Ts,Us,Vs,Sl=map(np.array,(C,Rr,Ts,Us,Vs,Sl));h=np.arange(k)*2*np.pi/k;o=np.cos(h)[None,:,None]*Us[:,None]+np.sin(h)[None,:,None]*Vs[:,None]
    v=(C[:,None]+o*Rr[:,None,None]).reshape(-1,3);n=unit(o-Ts[:,None]*Sl[:,None,None]).reshape(-1,3);m=len(C);i=np.arange(m-1)[:,None]*k;j=np.arange(k)[None];j2=(j+1)%k
    f=np.stack([i+j,i+j2,i+k+j2],-1).reshape(-1,3);f2=np.stack([i+j,i+k+j2,i+k+j],-1).reshape(-1,3);v=np.r_[v,[c[0]-T_[0]*r[0],c[-1]+T_[-1]*r[-1]]];n=np.r_[n,[-T_[0],T_[-1]]];a=m*k;j=np.arange(k);j2=(j+1)%k
    return v,np.r_[f,f2,np.c_[np.full(k,a),j2,j],np.c_[np.full(k,a+1),(m-1)*k+j,(m-1)*k+j2]],n
if __name__=='__main__':
    OUT_={}
    for t in TT: OUT_.setdefault((t.la,t.side),[]).append(tubul(t))
    for la,sd_,g,a,b in BL:
        if la.startswith('Nervus cochlearis') : continue
        n=np.zeros_like(a);c=np.cross(a[b[:,1]]-a[b[:,0]],a[b[:,2]]-a[b[:,0]]);[np.add.at(n,b[:,i],c) for i in range(3)];n=unit(n)
        if ((a-a.mean(0))*n).sum()<0: n=-n;b=b[:,::-1]
        if len(a)>300 and len(b)>400:
            import fast_simplification as fs;q,b=fs.simplify(a.astype(np.float32),b.astype(np.int32),target_count=min(len(b)-1,320 if la.startswith('Gang') else 1200));a=q.astype(float);n=np.zeros_like(a);c=np.cross(a[b[:,1]]-a[b[:,0]],a[b[:,2]]-a[b[:,0]]);[np.add.at(n,b[:,i],c) for i in range(3)];n=unit(n)
        OUT_.setdefault((la,sd_),[]).append((a,b,n))
    F={}
    for k,L in OUT_.items(): o=np.cumsum([0]+[len(v) for v,_,_ in L]);F[k]=dict(v=np.concatenate([v for v,_,_ in L]),f=np.concatenate([f+q for (_,f,_),q in zip(L,o)]),n=np.concatenate([n for _,_,n in L]))
    print('lipsa',[k for k in R if k not in F]);print(sum(len(r['f']) for r in F.values()),'triunghiuri');pickle.dump(F,open(W+'out/rep_t.pkl','wb'))
