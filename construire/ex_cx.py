# Etichete finale + taierea curata a triunghiurilor pe limita dintre arii -> out/b_cortex.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.ndimage import map_coordinates,gaussian_filter
X=W+'ex/'
NM={}
for l in open(W+'scripts/names1.txt',encoding='utf8'):
    if l[0]!='#': a=l.rstrip('\n').split('|');NM[(a[0],a[1])]=a[2:]
def adj(n,f):
    e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];e=np.r_[e,e[:,::-1]];A=sp.csr_matrix((np.ones(len(e),np.float32),(e[:,0],e[:,1])),(n,n));A.data[:]=1;return A
def split(v,f,attr,S,lab):
    """taie triunghiurile unde se intalnesc doua etichete; S = scoruri (n,K). Intoarce varfuri noi, triunghiuri si eticheta fiecaruia"""
    L=lab[f];same=(L[:,0]==L[:,1])&(L[:,1]==L[:,2]);out=[f[same]];ol=[L[same,0]];A=np.c_[v,attr];nv=[A];off=len(A)
    two=~same&((L[:,0]==L[:,1])|(L[:,1]==L[:,2])|(L[:,0]==L[:,2]));t=f[two];l=L[two];k=np.where(l[:,1]==l[:,2],0,np.where(l[:,0]==l[:,2],1,2));I=np.arange(len(t))
    a,b,c=t[I,k],t[I,(k+1)%3],t[I,(k+2)%3];la,lb=lab[a],lab[b]
    def cut(i,j): # punctul de pe muchia i-j unde scorurile sunt egale
        di=S[i,lab[i]]-S[i,lab[j]];dj=S[j,lab[j]]-S[j,lab[i]];x=np.clip(di/np.maximum(di+dj,1e-6),.08,.92)[:,None];return A[i]*(1-x)+A[j]*x
    key={}
    def edge(i,j):
        lo,hi=np.minimum(i,j),np.maximum(i,j);u,ix,inv=np.unique(lo.astype(np.int64)*len(v)+hi,return_index=True,return_inverse=True);return cut(lo[ix],hi[ix]),inv,u
    thr=~same&~two;t3=f[thr];I3=[t3[:,0],t3[:,1],t3[:,2]]
    P,inv,_=edge(np.r_[a,a,I3[0],I3[1],I3[2]],np.r_[b,c,I3[1],I3[2],I3[0]]);nv.append(P);inv=inv+off;off+=len(P);n=len(a);ab,ac=inv[:n],inv[n:2*n];m=len(t3);e01,e12,e20=inv[2*n:2*n+m],inv[2*n+m:2*n+2*m],inv[2*n+2*m:]
    out+=[np.c_[a,ab,ac],np.c_[ab,b,c],np.c_[ab,c,ac]];ol+=[la,lb,lb]
    if m:
        cen=A[t3].mean(1);nv.append(cen);ci=np.arange(m)+off
        for x,p,q in((I3[0],e01,e20),(I3[1],e12,e01),(I3[2],e20,e12)): out+=[np.c_[x,p,ci],np.c_[x,ci,q]];ol+=[lab[x],lab[x]]
    return np.concatenate(nv),np.concatenate(out),np.concatenate(ol)
CONT=('S_central','S_calcarine','S_parieto_occipital','S_cingul-Marginalis','S_pericallosal','S_temporal_sup') # santuri care nu se intrerup in mod obisnuit
def leaga(S,lab,v,f,a,names,h): # un girus este o singura bucata: partile lui se unesc pe drumul cel mai scurt de pe suprafata (plica de trecere peste un sant), fara sa rupa alt girus
    from scipy.sparse.csgraph import dijkstra
    e=a.tocoo();le=np.linalg.norm(v[e.row]-v[e.col],axis=1);n=len(v);t=v[f];ar=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/6;av=np.bincount(f.ravel(),np.repeat(ar,3),n);gir=np.array([x.startswith('G_') or x.startswith('Pole') for x in names]);W=sp.csr_matrix((le,(e.row,e.col)),(n,n))
    def buc(k,l):
        i=np.flatnonzero(l==k);c,x=connected_components(a[i][:,i],directed=False);q=np.bincount(x,av[i],c);o=np.argsort(-q);return [(i[x==j],q[j]) for j in o]
    dep=set();fel=lambda k:gir[k] or names[k].startswith(CONT);R=[]
    for trecere in range(6):
        for k in sorted(range(len(names)),key=lambda k:(gir[k],-(lab==k).sum())):
            if names[k] in('Unknown','Medial_wall'): continue
            B=buc(k,lab)
            for I,q in B[1:]:
                if q<(25 if gir[k] else 160 if fel(k) else max(150,.3*B[0][1])) or trecere and gir[k] and (names[k],round(q)) in dep: # rest mic: trece la vecini
                    S[I,k]=0;S[I]=S[I]+.05*(a[I]@S)/6;S[I,k]=0;z=S[I].sum(1)==0;lab[I]=S[I].argmax(1);continue
                if not fel(k): continue
                m=np.isin(np.arange(n),I);tin=(lab==k)&~m;c=le*np.where(lab[e.row]==k,.3,np.where(gir[lab[e.row]]&(lab[e.row]!=k),2.5 if gir[k] else 6.,1.));d,p,_=dijkstra(sp.csr_matrix((c,(e.row,e.col)),(n,n)),indices=I,min_only=True,return_predecessors=True,limit=60.)
                if not np.isfinite(d[tin]).any(): R.append((names[k],round(q),'departe'));q<.28*B[0][1] and dep.add((names[k],round(q)));continue
                j=np.flatnonzero(tin)[d[tin].argmin()];P=[j]
                while p[P[-1]]>=0: P.append(p[P[-1]])
                P=np.array(P);L=np.linalg.norm(np.diff(v[P],axis=0),axis=1)[lab[P[1:]]!=k].sum()
                if L>(35 if gir[k] and q>.18*B[0][1] else 24 if gir[k] else 12): R.append((names[k],round(q),f'drum {L:.0f} mm'));q<.28*B[0][1] and dep.add((names[k],round(q)));continue
                g=dijkstra(W,indices=P,min_only=True,limit=3.2);z=np.isfinite(g)&(lab!=k);z&=lab!=names.index('Medial_wall') if 'Medial_wall' in names else True;l2=lab.copy();l2[z]=k
                strica=[names[u] for u in np.unique(lab[z]) if fel(u) and len([1 for _,y in buc(u,l2) if y>25])>len([1 for _,y in buc(u,lab) if y>25])]
                if strica and not(gir[k] and not any(gir[names.index(x)] for x in strica)): R.append((names[k],round(q),'ar rupe',strica));continue
                S[z]*=.5;S[z,k]=1.2*S[z].max(1)+.05*np.clip(3.2-g[z],0,3);lab=l2;R.append((names[k],round(q),f'legat {L:.0f} mm'))
        T_=[(names[k],[round(q) for _,q in B]) for k in range(len(names)) if fel(k) and names[k] not in('Unknown','Medial_wall') and len(B:=buc(k,lab))>1]
        if not T_: break
    print(h,'legaturi',R);print(h,'raman rupte',T_);return S,lab
out=[]
if __name__=='__main__':
    o=np.load(X+'br.npy',mmap_mode='r');C=np.load(X+'crop.npy');B=np.load(X+'A400.npy');O=B[:3,3]+.4*C[::-1,0];hh=np.load(X+'h.npy',mmap_mode='r')
    for h in (sys.argv[1] if len(sys.argv)>1 and sys.argv[1] in 'LR' else 'LR'):
        oc=((np.asarray(o)>0)&(np.asarray(hh)==(1 if h=='L' else 2))).astype(np.float32);g0=gaussian_filter(oc,1.6);g1=gaussian_filter(oc,3.5);g2=gaussian_filter(oc,9);del oc # fiecare emisfera separat, altfel fata mediala iese intunecata
        P=np.load(X+f'pial_{h}.npz');v,f,n,d=P['v'].astype(float),P['f'].astype(np.int64),P['n'].astype(float),P['d'].astype(float);q=np.load(X+f'vot_{h}.npz');S=q['P'].astype(np.float32);names=[str(x).replace('&','_and_') for x in q['names']]
        import fast_simplification as fs
        from scipy.spatial import cKDTree
        v0=v.astype(np.float32);f0=f.astype(np.int32)
        for ag in(5,7,8):
            if len(f0)>350000: v0,f0=fs.simplify(v0,f0,target_count=340000,agg=ag)
        dd,j=cKDTree(v).query(v0,k=3);ww=1/(dd+.05);ww/=ww.sum(1,keepdims=True);n=(n[j]*ww[...,None]).sum(1);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9);S=(S[j]*ww[...,None]).sum(1).astype(np.float32);v=v0.astype(float);f=f0.astype(np.int64);print(h,'triunghiuri',len(f))
        a=adj(len(v),f);D=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32);A=D@a
        asteptat=S.sum(0)/S.sum()*len(S) # fuziunea prin vot micsoreaza ariile mici: le aduc la marimea medie din atlase
        def egal(S):
            for _ in range(40):
                c=np.bincount(S.argmax(1),minlength=S.shape[1]);S=S*np.clip((asteptat+20)/(c+20),.9,1.12).astype(np.float32)**.5
            return S/S.sum(1,keepdims=True)
        S=egal(S)
        for it in range(14):
            S=.4*S+.6*(A@S)
            if it%4==3: S=S**1.35;S/=S.sum(1,keepdims=True)
        S=egal(S)
        for _ in range(26): S=.35*S+.65*(A@S) # hotare line intre arii
        lab=S.argmax(1)
        for it in range(8): # insule mici -> eticheta vecina
            e=a.tocoo();k=lab[e.row]==lab[e.col];nc,cc=connected_components(sp.csr_matrix((np.ones(k.sum()),(e.row[k],e.col[k])),a.shape),directed=False);sz=np.bincount(cc);big={}
            for c_ in range(nc): pass
            first=np.zeros(nc,int);first[cc]=lab;mx=np.zeros(len(names));np.maximum.at(mx,first,sz);bad=sz[cc]<np.maximum(60,.12*mx[lab])
            S[bad,lab[bad]]=0;S[bad]=.2*S[bad]+(A@S)[bad];lab=S.argmax(1)
        print(h,'insule ramase',int(bad.sum()))
        lab0=lab.copy();S,lab=leaga(S,lab,v,f,a,names,h)
        pv=((v+n*.9-O)/.4)[:,::-1].T;sm=lambda g,k:map_coordinates(g,((v+n*k-O)/.4)[:,::-1].T,order=1);ao=(1-np.clip((sm(g0,.5)-.36)*1.9,0,1)*.62)*(1-np.clip((sm(g1,1.2)-.44)*1.9,0,1)*.5)*(1-np.clip((sm(g2,2.4)-.46)*1.8,0,1)*.4)
        V2,F2,L2=split(v,f,np.c_[n,ao],S,lab)
        nn=V2[:,3:6];nn=nn@T[:3,:3].T;nn/=np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);vv=mni(V2[:,:3]) # T este aproape o rotatie cu scala
        fn=np.cross(vv[F2[:,1]]-vv[F2[:,0]],vv[F2[:,2]]-vv[F2[:,0]])
        if (fn*nn[F2[:,0]]).sum()<0: F2=F2[:,::-1]
        for k,x in enumerate(names):
            t=F2[L2==k]
            if x in('Unknown','Medial_wall') or not len(t): print('sar',x,len(t));continue
            u,i=np.unique(t,return_inverse=True);ro,la,g=NM[('D',x)]
            out.append(dict(src='E',key=x,side=h.lower(),ro=ro,la=la,g=g,v=vv[u],f=i.reshape(-1,3),n=nn[u],ao=np.clip(V2[u,6],.05,1),fid='S',vol=None))
        np.savez(X+f'lab_{h}.npz',lab=lab,lab0=lab0,v=v,names=np.array(names));m=set(k for s,k in NM if s=='D')-{r['key'] for r in out if r['side']==h.lower()};c=np.bincount(lab,minlength=len(names));print(h,'lipsesc',m,'raport marime',np.round(np.sort(c/asteptat)[:6],2),names[(c/asteptat).argmin()])
    pickle.dump(out,open(W+'out/b_cortex'+('_'+sys.argv[1] if len(sys.argv)>1 and sys.argv[1] in 'LR' else '')+'.pkl','wb'));print(len(out),sum(len(r['f']) for r in out))
