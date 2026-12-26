# Fasciculele: caile care urca se opresc in nucleii talamici in care fac sinapsa (atlasul HCP1065 le duce mai departe pana la scoarta), radiatia acustica si bucla Meyer din radiatii.py -> out/rep_zy_cai.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/';sys.argv=['x','nimic']
from masa import *
from alb_reg import linii
from common import mni
from scipy.ndimage import gaussian_filter1d
L=np.load('/tmp/tr/L.npy');FL=linii();I={s['id']:s for s in S};R={};LS={'s':'l','d':'r'};RD=pickle.load(open(W+'out/radiatii.pkl','rb'))
def rez(p,pas=.7): d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];n=max(3,int(d[-1]/pas)+1);t=np.linspace(0,d[-1],n);return np.stack([np.interp(t,d,p[:,c]) for c in range(3)],1)
def rdp(p,e=.3):
    k=np.zeros(len(p),bool);k[[0,-1]]=1;st=[(0,len(p)-1)]
    while st:
        a,c=st.pop()
        if c<=a+1: continue
        d=p[c]-p[a];l=np.linalg.norm(d);q=p[a+1:c]-p[a];ds=np.linalg.norm(np.cross(q,d),axis=1)/l if l>1e-6 else np.linalg.norm(q,axis=1);i=ds.argmax()
        if ds[i]>e: k[a+1+i]=1;st+=[(a,a+1+i),(a+1+i,c)]
    return p[k]
def pune(i,P,**k): s=I[i];P=[mni(rdp(p)) for p in P];P=[p for p in P if len(p)>1];R[s['la'].replace(')',''),LS.get(s['s'],'m')]=dict(lines=P,cnt=len(P),**k);a=np.concatenate(P);say(i,len(P),'fibre; y',(a[:,1].min()-1625).round(),(a[:,1].max()-1625).round())
def tinta(nume,sd): # voxelii nucleilor tinta
    m=np.isin(L,[k for k,i in enumerate(ID) if i.endswith('-'+sd) and any(i.startswith(a) for a in nume)]);assert m.any(),nume;return m
def opreste(P,m,zmax,jos=True,raza=6.): # taie fibra la primul drum lung prin nucleul tinta; fibrele care trec pe langa el sunt aduse in marginea lui
    pt=np.argwhere(m)[:,::-1]*H+O;kd=KD(pt);O_=[];lip=0
    for p in P:
        p=p if p[0,2]<p[-1,2] else p[::-1];p=rez(p);d,i=kd.query(p);k=np.flatnonzero((d<.45)&(p[:,2]<zmax+14))
        if len(k)>2: e=k[0]+min(len(k)-1,int(rng.integers(3,9)));q=p[:e+1]
        else:
            z=np.flatnonzero(p[:,2]>zmax-9)
            if not len(z): lip+=1;continue
            j=k[0] if len(k) else z[d[z][:60].argmin()]
            if d[j]>raza: lip+=1;continue
            t=pt[i[j]];w=np.linspace(0,1,15)**2;q=p[:j+1].copy();n=min(15,len(q));q[-n:]+=(t-q[-1])*w[-n:,None];q=np.r_[q,[t+(t-q[-2])*.0+[0,0,.6]]]
        O_.append(q)
    return O_,lip
rng=np.random.default_rng(3)
for sd,h in(('s','L'),('d','R')):
    P,l=opreste(FL['MedialLemniscus'+h],tinta(['nucleus-ventralis-posterolateralis'],sd),4);say('lemnisc',sd,len(P),'fara nucleu in cale',l);pune('lemniscus-medialis-'+sd,P)
    P,l=opreste(FL['NonDecussatingDentatorubrothalamicTract'+h],tinta(['nucleus-ventralis-lateralis','nucleus-ventralis-anterior'],sd),6);say('drt',sd,len(P),l);pune('tractus-dentatorubrothalamicus-non-decussatus-'+sd,P)
    P,l=opreste(FL['ReticularTract'+h],tinta(['nucleus-centromedianus','nucleus-parafascicularis','nucleus-centralis','nucleus-ventralis','nucleus-mediodorsalis','nucleus-medialis-dors'],sd),4);say('ret',sd,len(P),l);pune('tractus-reticularis-'+sd,P)
    pune('radiatio-acustica-'+sd,RD['radiatio-acustica-'+sd],fid='L',src='Y');pune('radiatio-optica-'+sd,FL['OpticRadiation'+h]+RD['radiatio-optica-'+sd])
for k,sd,i in(('rl','s','dexter'),('lr','d','sinister')): # rl: din cerebelul drept in talamusul stang
    P=FL['DentatorubrothalamicTract-'+k];a=np.array([(p if p[0,2]<p[-1,2] else p[::-1])[[0,-1],0] for p in P]);say(k,'incepe la x',np.median(a[:,0]).round(),'ajunge la x',np.median(a[:,1]).round())
    sd={-1:'s',1:'d'}[int(np.sign(np.median(a[:,1])))];P,l=opreste(P,tinta(['nucleus-ventralis-lateralis','nucleus-ventralis-anterior'],sd),6);say('drt',i,len(P),l);pune('tractus-dentatorubrothalamicus-decussatus-'+i,P)
pickle.dump(R,open(W+'out/rep_zy_cai.pkl','wb'))
