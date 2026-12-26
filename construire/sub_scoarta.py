# Varfurile lobilor de substanta alba care ies prin suprafata scoartei se retrag lin la 0,4 mm sub ea; restul formei ramane neatins -> out/rep_zzzzzz_x_sub_scoarta.pkl
# (dupa masa_forme.py si pack.py; scoarta se citeste din catalogul impachetat)      python3 sub_scoarta.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
os.environ['ATLAS']=W+'site/data/'
from citire import S,ia
import trimesh
from scipy.spatial import cKDTree as KD
REP='rep_zzzzzz_x_sub_scoarta';D={};A,B=(pickle.load(open(W+f'out/rep_zx_masa-{c}.pkl','rb')) for c in 'sd')
for c,sd,M in(('s','l',A),('d','r',B)):
    V,N=[],[]
    for s in S:
        if s['g'].startswith('cx') and s['id'].endswith('-'+c):
            P,I=ia(s)[:2]
            if P is None or not len(P): continue
            P=np.asarray(P,float);t=P[I];n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);vn=np.zeros_like(P)
            for k in range(3): np.add.at(vn,I[:,k],n)
            V.append(P);N.append(vn/np.maximum(np.linalg.norm(vn,axis=1),1e-9)[:,None])
    V=np.concatenate(V);N=np.concatenate(N);K=KD(V);hip=np.concatenate([np.asarray(ia(s)[0],float) for s in S if re.match(r'(hippocampus|cornu-ammonis|subiculum|gyrus-dentatus|corpus-callosum|ventriculus-lat|fimbria).*',s['id']) and ia(s)[0] is not None and len(ia(s)[0])]);KH=KD(hip)
    def inal(P): d,j=K.query(P,k=8);return np.median(((P[:,None]-V[j])*N[j]).sum(2),1),d[:,0],N[j].mean(1) # inaltimea fata de suprafata piala
    for (la,s_),r in [(k,r) for k,r in M.items() if k!='noi' and k[0].startswith('Substantia alba lobi') and k[1]==sd]:
        P=np.asarray(r['v'],float).copy();P0=P.copy();h,d,n=inal(P);ies=(h>.03)&(d<1.2)&(KH.query(P)[0]>5) # langa hipocamp si corpul calos emisfera nu are scoarta: acolo substanta alba este libera
        if not ies.any(): continue
        c_=P[ies];gr=np.arange(len(c_)) # varfurile iesite, grupate pe locuri
        for a,b in KD(c_).query_pairs(4.): gr[gr==gr[b]]=gr[a]
        for g_ in np.unique(gr):
            zona=KD(c_[gr==g_]).query(P)[0]<5;Q=P.copy()
            for it in range(25):
                h,d,n=inal(Q[zona]);u=np.where((h>-.4)&(d<2.),h+.4,0)
                if u.max()<.03: break
                q=Q[zona];nb=KD(q).query_ball_point(q,2.2);U=np.zeros_like(q)
                for a,b in enumerate(nb):
                    g=np.exp(-(np.linalg.norm(q[b]-q[a],axis=1)/1.)**2);k=(u[b]*g).argmax();U[a]=-n[b[k]]*(u[b]*g)[k]
                Q[zona]+=U*.7
            h,d,_n=inal(Q[zona]);h0=inal(P[zona])[0].max();dm=np.linalg.norm(Q-P,axis=1).max();bun=h[d<1.2].max()<.03 and dm<1.6 # se pastreaza doar retragerea care reuseste fara sa intre in malul celalalt
            print(la,sd,ap(Ti,c_[gr==g_]).mean(0).round(),'iesea',h0.round(2),'acum',h[d<1.2].max().round(2),'mutat max',dm.round(2),'pastrat' if bun else 'lasat cum era')
            if bun: P=Q
        x={k:v for k,v in r.items() if k!='ao'};x['v']=P;x['n']=trimesh.Trimesh(P,r['f'],process=False).vertex_normals;D[(la,sd)]=x
pickle.dump(D,open(W+'out/'+REP+'.pkl','wb'))
