# Tuburile (nervi, artere, vene) din Z-Anatomy, reduse la linia lor centrala si la raza: out/tub.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','none']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
import collections
from scipy.sparse.csgraph import connected_components,dijkstra
src=open(W+'scripts/b_z.py').read()
exec(src[src.index('LA={}'):src.index('yy,zz=')]);exec(src[src.index('WARP='):src.index('for l in open(W+\'scripts/names2')])
TB={'nc','pr','pb','pi','pl','ps','sy','ar','vn'}
def comps(v,f):
    a=np.r_[f[:,0],f[:,1]];b=np.r_[f[:,1],f[:,2]];k,l=connected_components(sp.coo_matrix((np.ones(len(a)),(a,b)),(len(v),)*2),directed=False)
    for c in range(k):
        I=np.where(l==c)[0];F=f[l[f[:,0]]==c]
        if len(F): m=np.zeros(len(v),int);m[I]=np.arange(len(I));yield v[I],m[F]
def loops(f):
    e=np.sort(np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]],1);u,ct=np.unique(e,axis=0,return_counts=True);b=u[ct==1]
    if not len(b): return []
    p=np.unique(b);g=sp.coo_matrix((np.ones(len(b)),(b[:,0],b[:,1])),(f.max()+1,)*2);k,l=connected_components(g,directed=False);return [p[l[p]==c] for c in np.unique(l[p])]
def geo(v,f,L):
    e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];w=np.linalg.norm(v[e[:,0]]-v[e[:,1]],axis=1);n=len(v)
    G=sp.coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(n+1,n+1)).tolil();G=sp.coo_matrix((np.r_[w,np.full(len(L),1e-6)],(np.r_[e[:,0],np.full(len(L),n)],np.r_[e[:,1],L])),(n+1,n+1)).tocsr()
    d=dijkstra(G,directed=False,indices=n)[:n];return d,e
def tub(v,f,B):
    # drumul de la un capat la celalalt: sectiuni la distanta geodezica egala
    d0,e=geo(v,f,B[0]);d1,_=geo(v,f,B[1]);s=(d0-d1+d1[B[0]].mean())/2;r0=np.linalg.norm(v[B[0]]-v[B[0]].mean(0),axis=1).mean();h=max(r0*1.2,.4);C=[v[B[0]].mean(0)];R=[r0]
    lo,hi=s[B[0]].max(),s[B[1]].min()
    for t in np.arange(lo+h/2,hi-h/3,h):
        a,b=s[e[:,0]],s[e[:,1]];k=(a<t)&(b>=t)|(b<t)&(a>=t)
        if k.sum()<4: continue
        q=v[e[k,0]]+(v[e[k,1]]-v[e[k,0]])*((t-a[k])/(b[k]-a[k]))[:,None];q=np.unique(q.round(4),axis=0);c=(q.max(0)+q.min(0))/2*.5+q.mean(0)*.5
        C.append(c);x=q-c;R.append(np.median(np.linalg.norm(x,axis=1)))
    C.append(v[B[1]].mean(0));R.append(np.linalg.norm(v[B[1]]-C[-1],axis=1).mean());return np.array(C),np.array(R)
res={};stat=collections.Counter()
for l in open(W+'scripts/names2.txt',encoding='utf8'):
    if l[0]=='#': continue
    s_,k,ro,la,g=l.rstrip('\n').split('|')
    if g not in TB: continue
    S_=Z(s_);ks=k.split(',');la=(la or LA.get(k,'')).strip('()');grp={}
    for n,(v,f,p) in S_.items():
        if n.endswith(('.j','.g','.t')) or '#2' in n or re.sub(r'\.(l|r)$','',n) not in ks: continue
        s=n[-1] if n.endswith(('.l','.r')) else 'm'
        if s=='m' and re.match('Right ',n): s='r'
        elif s=='m' and re.match('Left ',n): s='l'
        grp.setdefault(s,[]).append((v,f))
    if set(grp)=={'m','r'} or set(grp)=={'m','l'}: grp[{'r':'l','l':'r'}[(set(grp)-{'m'}).pop()]]=grp.pop('m')
    for s,L_ in grp.items():
        T_=[];Bl=[];cap=0
        for v,f in L_:
            if g in WARP[s_]: v=warp(v)
            for a,b in comps(v,f):
                B=loops(b)
                if len(a)<=12 and len(b)<=12 and len(B)==1: cap+=1;stat[g,'cap']+=1;continue
                if len(a)%12==0 and len(B)==2 and len(b)==(len(a)//12-1)*24 and set(np.concatenate(B))==set(range(12))|set(range(len(a)-12,len(a))): q=a.reshape(-1,12,3);C=q.mean(1);T_.append((C,np.linalg.norm(q-C[:,None],axis=2).mean(1)));stat[g,'inel']+=1
                elif len(B)==2: T_.append(tub(a,b,B));stat[g,'geo']+=1
                else: Bl.append((a,b));stat[g,'bloc',len(B)]+=1
        res[(la,s)]=dict(g=g,key=k,tub=T_,bloc=Bl)
        if Bl: print(g,k,s,[(len(a),len(loops(b)),np.ptp(a,0).round(1).tolist()) for a,b in Bl][:6],len(Bl))
print(stat);pickle.dump(res,open(W+'out/tub.pkl','wb'))
R=pickle.load(open(W+'out/b_z.pkl','rb'));K={(r['la'],r['side']) for r in R if r['g'] in TB};print('lipsa',K-set(res),'in plus',set(res)-K)
