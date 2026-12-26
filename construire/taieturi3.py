# Varianta taieturi2.py in care substanta perforata anterioara (perforata.py) este o bucata de sine statatoare: se refac doar fetele de taiere, scoarta ramane cea din pachet.
# Bucatile emisferelor, pline si cu margini curate. Fiecare arie este o bucata de volum (scoarta si substanta alba de sub ea), iar miezul alb este unul singur, neted, sub fundul santurilor.
# Totul vine din aceleasi campuri 3D netede (cat apartine un punct fiecarei bucati): taieturile sunt suprafetele unde doua campuri sunt egale, iar scoarta se taie pe suprafata exact pe aceleasi linii, deci nu raman zimti.
# python3 taieturi2.py L|R  -> out/b_cortex_<h>2.pkl (scoarta), out/tai_s|d.npz (taieturile), ex/lab2_<h>.npz ; apoi `uneste` -> out/b_cortex.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');_a=sys.argv[:];sys.argv=['x','nimic']
from ex_cx import *
from hd_scrie import taietura
sys.argv=_a
import os,time,json,numba as nb,edt as edt_,pyfqmr
from scipy.spatial import cKDTree
from scipy.ndimage import label
t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True);E=lambda m,H:edt_.edt(np.ascontiguousarray(m),parallel=2)*H
H=.6;SIG=1.5;ADANC=9.6;RAZA=5.2 # mm: grila; netezirea hotarelor; miezul = tot ce este la cel mult RAZA de punctele aflate la peste ADANC de suprafata
def umple(P,F,o,n,H):
    V=np.zeros(n[::-1],bool)
    for k in range(n[2]):
        z=o[2]+k*H
        if P[:,2].min()<=z<=P[:,2].max():
            m=taietura(P,F,2,0,1,z,n[0],n[1],o[0],o[1],H)
            if m is not None: V[k]=m
    return V
@nb.njit(cache=True)
def difuz(F,U,bz,by,bx,it): # medie repetata intre vecini legati; santul nu este traversat
    Z,Y,X=F.shape;G=F.copy()
    for _ in range(it):
        for z in range(1,Z-1):
            for y in range(1,Y-1):
                for x in range(1,X-1):
                    if not U[z,y,x]: continue
                    s=F[z,y,x];c=1.
                    if U[z+1,y,x] and not bz[z,y,x]: s+=F[z+1,y,x];c+=1
                    if U[z-1,y,x] and not bz[z-1,y,x]: s+=F[z-1,y,x];c+=1
                    if U[z,y+1,x] and not by[z,y,x]: s+=F[z,y+1,x];c+=1
                    if U[z,y-1,x] and not by[z,y-1,x]: s+=F[z,y-1,x];c+=1
                    if U[z,y,x+1] and not bx[z,y,x]: s+=F[z,y,x+1];c+=1
                    if U[z,y,x-1] and not bx[z,y,x-1]: s+=F[z,y,x-1];c+=1
                    G[z,y,x]=s/c
        F,G=G,F
    return F
@nb.njit(cache=True)
def afara(F,M): # prelungire in afara tesutului, un voxel pe pas; M: pasul la care a fost umplut (0 = tesut, 255 = gol)
    Z,Y,X=F.shape
    for p in (1,2):
        for z in range(1,Z-1):
            for y in range(1,Y-1):
                for x in range(1,X-1):
                    if M[z,y,x]!=p: continue
                    s=0.;c=0.
                    for a in(-1,0,1):
                        for b in(-1,0,1):
                            for d in(-1,0,1):
                                if M[z+a,y+b,x+d]<p: w=1./(abs(a)+abs(b)+abs(d));s+=w*F[z+a,y+b,x+d];c+=w
                    F[z,y,x]=s/c
    return F
class Camp:
    def __init__(s,F,s0): s.F=F;s.o=np.array(s0)
    def __call__(s,q): return map_coordinates(s.F,(q-s.o).T,order=1,mode='constant') # q: coordonate de grila z,y,x
if __name__=='__main__' and sys.argv[1] in 'LR':
    h=sys.argv[1];P=np.load(X+f'pial_{h}.npz');v,f,n=P['v'].astype(float),P['f'].astype(np.int64),P['n'].astype(float);z=np.load(X+f'lab_{h}.npz',allow_pickle=True);lab=z['lab'];names=[str(x) for x in z['names']];assert len(lab)==len(v)
    MW=[names.index(a) for a in('Medial_wall','Unknown') if a in names];K=len(names);l0=np.where(np.isin(lab,MW),MW[0],lab)
    # limita scoartei spre linia mediana urmeaza conturul fetei mediane (median2.py): scoarta coboara pana la corpul calos, iar ce tine de fata mediana trece la ea
    m2=np.load(W+f"out/med2_{dict(L='s',R='d')[h]}.npz");x0=float(m2['p']);rr=((v[:,2]+36)/.2,(v[:,1]+76)/.2);mv=map_coordinates(m2['m'],rr,order=1,mode='constant',cval=-2.);dv=map_coordinates(m2['d'],rr,order=1,mode='nearest');af=np.abs(v[:,0]-x0);mw=l0==MW[0];l0[(mv>.6)&(af<dv+1.2)|(mv>1.2)&(af<dv+3.5)]=MW[0];cx=np.flatnonzero(~mw);gd,gj=cKDTree(v[cx]).query(v);u=mw&(mv<.2)&(gd<7.5);l0[u]=lab[cx[gj[u]]]
    l0[np.load(X+f'perete_{h}.npy')]=MW[0] # peretele ventriculului lateral (insula.py) nu este scoarta
    # suprafata din santul hipocampului (subicul, cornul lui Ammon, girus dintat) tine de hipocamp, iar cea care iese spre trunchi si talamus nu este scoarta
    from citire import S as S0
    hl=np.load(os.environ.get('HARTA','/tmp/tr/L3.npy'),mmap_mode='r');gr=np.array(['']+[a['g'] for a in S0]);gi=np.array(['']+[a['id'] for a in S0]);at=lambda q:hl[tuple(np.clip(np.round((q-np.array([-72,-107.5,-69]))*2).astype(int)[:,::-1],0,np.array(hl.shape)-1).T)];hp=(gr=='hp');al=np.isin(gr,['bs','th','hy','ve'])|(gi=='mesencephalon')|(gi=='pons')
    zt=np.isin(np.array(names)[l0],['G_oc-temp_med-Parahip','S_oc-temp_med_and_Lingual','G_oc-temp_med-Lingual','G_cingul-Post-ventral','G_oc-temp_lat-fusifor','S_pericallosal']);q=np.maximum(np.maximum(hp[at(v)],hp[at(v-.5*n)]*1.),hp[at(v+.5*n)]*1.)*1.;q=np.maximum(q,np.maximum(al[at(v)],al[at(v+.5*n)])*1.)*zt;a_=adj(len(v),f);dg=np.maximum(np.asarray(a_.sum(1)).ravel(),1)
    for _ in range(8): q=.4*q+.6*(a_@q)/dg
    q=(q>.5)&zt;say(h,'suprafata in hipocamp',int(q.sum()),[(names[k_],int(n_)) for k_,n_ in zip(*np.unique(l0[q],return_counts=True))]);l0[q]=MW[0]
    # foaia care iese din girusul parahipocampal peste cisterna, spre pedunculul cerebral, are lichid dedesubt: nu este scoarta
    ph=names.index('G_oc-temp_med-Parahip');sc=np.load('/home/user/w/ex/g5.npy',mmap_mode='r');og=np.array([-72,-107.5,-69]);sg=lambda q_:map_coordinates(np.asarray(sc,np.float32) if 0 else sc_,((q_-og)*2).T[::-1],order=1,mode='nearest');sc_=np.asarray(sc,np.float32)
    zp=l0==ph;q=np.zeros(len(v));q[zp]=(np.mean([sg(v[zp]-t_*n[zp]) for t_ in (1.,1.6,2.2)],0)<85)*1.
    for _ in range(6): q=.4*q+.6*(a_@q)/dg
    # foaia de deasupra girusului, cu fata in jos (fundul diencefalului): are sub ea chiar fata de sus a girusului
    zb=zp&(v[:,1]<-18)&(v[:,1]>-43)&(np.abs(v[:,0])<27)&(v[:,2]>-20);sus=np.flatnonzero(zb&(n[:,2]>.25));jos=np.flatnonzero(zb&(n[:,2]<-.15));Tx=cKDTree(v[sus,:2])
    for i_,c_ in zip(jos,Tx.query_ball_point(v[jos,:2],1.2)):
        dz_=v[i_,2]-v[sus[c_],2] if len(c_) else np.zeros(1)
        if ((dz_>.2)&(dz_<7)).any(): q[i_]=1
    for _ in range(3): q=np.maximum(q*.0+(.4*q+.6*(a_@q)/dg),0)
    q=(q>.45)&zp;l0[q]=MW[0];g_=a_[l0==ph][:,l0==ph];from scipy.sparse.csgraph import connected_components as cc_
    nc_,cl_=cc_(g_,directed=False);sz=np.bincount(cl_);wp=np.flatnonzero(l0==ph);print('parahipocampal, bucati',sorted(sz)[::-1][:8],[v[wp[cl_==c_]].mean(0).round(0).tolist() for c_ in np.argsort(-sz)[1:6]]);r_=cl_!=sz.argmax();l0[wp[r_]]=MW[0]
    # marginea dinspre hipocamp: neteda, fara gauri mici ramase in girus
    e_=np.isin(l0,[ph,MW[0]])&(v[:,1]<-15)&(v[:,1]>-48)&(np.abs(v[:,0])<30)&(v[:,2]<4);q=(l0==MW[0])*1.;fx=~np.isin(l0,[ph,MW[0]])
    for _ in range(10): q=np.where(e_,.3*q+.7*(a_@(q*~fx))/np.maximum(a_@(~fx*1.),1e-6),q)
    l0[e_]=np.where(q[e_]>.5,MW[0],ph);g_=np.flatnonzero(l0==MW[0]);nc_,cl_=cc_(a_[g_][:,g_],directed=False);sz=np.bincount(cl_);r_=(sz[cl_]<200)&e_[g_];say(h,'gauri umplute',int(r_.sum()));l0[g_[r_]]=ph
    g_=np.flatnonzero(l0==ph);nc_,cl_=cc_(a_[g_][:,g_],directed=False);l0[g_[cl_!=np.bincount(cl_).argmax()]]=MW[0]
    say(h,'foaie peste lichid',int(q.sum()),'bucati mici',int(r_.sum()))
    if os.path.exists(X+f'foi_{h}.npy'): l0[np.load(X+f'foi_{h}.npy')]=MW[0] # foi ale suprafetei de sablon din interiorul altor structuri (foi_sterse.py)
    # ariile schimbate de perforata.py: fiecare varf trece la piesa din pachet pe care se afla acum
    sys.path.insert(0,'/tmp/tr');from os2 import citeste;import trimesh;NO=citeste(W+'site/data/');names.append('APS');K=len(names);NM[('D','APS')]=('Substanță perforată anterioară','Substantia perforata anterior','bg');x_={'L':'s','R':'d'}[h]
    def pct(la): s_=[s for s in NO.S if s['la'].replace(')','')==la.replace(')','') and s['s']==x_][0];a__,b__=NO.ia(s_)[:2];T_=trimesh.Trimesh(np.asarray(a__,float),np.asarray(b__),process=False);return cKDTree(ap(Ti,np.vstack([T_.vertices,trimesh.sample.sample_surface(T_,int(T_.area*15),seed=1)[0]])))
    kk=[a for a,x in enumerate(names) if ('D',x) in NM and NM[('D',x)][1].replace(')','') in ('Area subcallosa','Gyri orbitales','Sulcus olfactorius','Substantia perforata anterior')+(('Sulcus circularis insulae, pars anterior','Planum polare') if h=='L' else ())];KT={a:pct(NM[('D',names[a])][1]) for a in kk};print(h,[names[a] for a in kk])
    l1=l0.copy()
    for a in kk[:-1]:
        w=np.flatnonzero(l0==a);d_=np.stack([KT[b].query(v[w])[0] for b in kk],1);l1[w]=np.where(d_[:,kk.index(a)]<.35,a,np.array(kk)[d_.argmin(1)])
    g_=np.flatnonzero(l1==kk[-1]);nc_,cl_=cc_(a_[g_][:,g_],directed=False);r_=g_[np.bincount(cl_)[cl_]<60];l1[r_]=l0[r_];say(h,'varfuri mutate',[(names[a],names[b],int(((l0==a)&(l1==b)).sum())) for a in kk for b in kk if a!=b and ((l0==a)&(l1==b)).any()]);l0=l1
    o=v.min(0)-4*H;N=np.ceil((v.max(0)+4*H-o)/H).astype(int)+1;U=umple(v,f,o,N,H);Tv=cKDTree(v);k,j,i=np.nonzero(U);p=np.stack([i,j,k],1)*H+o;d,q=Tv.query(p,workers=2)
    D=np.zeros(U.shape,np.float32);D[U]=d;IX=np.full(U.shape,-1,np.int32);IX[U]=q;say(h,'grila',U.shape,len(p))
    # legaturi rupte: doi voxeli vecini aflati pe maluri diferite ale unui sant inchis
    B=[]
    for ax in range(3):
        a=[slice(None)]*3;b=[slice(None)]*3;a[ax]=slice(0,-1);b[ax]=slice(1,None);a,b=tuple(a),tuple(b);m=np.zeros(U.shape,bool);w=U[a]&U[b]&(D[a]+D[b]<1.7*H);c=np.nonzero(w);i1,i2=IX[a][c],IX[b][c];r=np.zeros(w.shape,bool);r[c]=((n[i1]*n[i2]).sum(1)<-.1);m[a]=r;B.append(m)
    say('maluri lipite',[int(b.sum()) for b in B])
    miez=E(~(D>=ADANC),H)<=RAZA;miez=gaussian_filter((miez&U).astype(np.float32),2.6/H)>.5;miez&=U&(D>2.8);c,m=label(miez);s=np.bincount(c.ravel());s[0]=0;miez=c==s.argmax();miez|=U&np.isin(np.where(IX>=0,l0[IX],-1),MW)
    R=np.where(U,np.where(miez,MW[0],l0[IX]),-1).astype(np.int16);say('miez cm3',round(miez.sum()*H**3/1000,1),'din',round(U.sum()*H**3/1000,1))
    # in jurul amigdalei si al nucleului accumbens fetele urmeaza hotarele din sectiuni: ce este scoarta in fata lor tine de aria ei, iar nucleii de miez
    hf=np.load(os.environ.get('HARTA2','/tmp/acord_vol.npy'),mmap_mode='r');kc=np.zeros(len(S0)+1,int)-1
    for a_,s_ in enumerate(S0):
        if s_['g'].startswith('cx') and s_['s']==x_:
            for b_,y_ in enumerate(names):
                if ('D',y_) in NM and NM[('D',y_)][1].replace(')','')==s_['la'].replace(')',''): kc[a_+1]=b_
    co=np.array(np.nonzero(U)).T;eh=np.asarray(hf[tuple(np.clip(np.round((co[:,::-1]*H+o-og)*2).astype(int)[:,::-1],0,np.array(hf.shape)-1).T)]);am_=np.char.find(gi,'amygdal')>=0;am_|=gr=='am';ac_=np.char.startswith(gi,'nucleus-accumbens');L_=np.zeros(U.shape,np.int16);L_[tuple(co.T)]=eh
    for q_,raza in ((am_,7.),(ac_,5.)):
        m=q_[L_];z_=E(~m,H)<=raza;a1=z_&miez&(kc[L_]>=0);a2=m&(D>2.2)&(R!=MW[0]);n_=[(names[b],round(float((a1&(kc[L_]==b)).sum()*H**3))) for b in np.unique(kc[L_][a1])];p_=[(names[b],round(float((a2&(R==b)).sum()*H**3))) for b in np.unique(R[a2])]
        R[a1]=kc[L_][a1];R[a2]=MW[0];say(h,'langa nuclei: miez -> arie mm3',n_,'arie -> miez',p_)
    # insule: bucati mici rupte de restul ariei trec la vecini
    from scipy.ndimage import distance_transform_edt as dt
    for _ in range(2):
        rau=np.zeros(U.shape,bool)
        for a in range(K):
            m=R==a
            if not m.any(): continue
            s=tuple(slice(x.min(),x.max()+1) for x in np.nonzero(m));c,g=label(m[s])
            if g>1: y=np.bincount(c.ravel());y[0]=0;rau[s]|=((y<max(.04*y.max(),80/H**3))&(y>0))[c]
        if rau.any(): ix=dt(rau|~U,return_distances=False,return_indices=True);R[rau]=R[tuple(ix)][rau]
    # bucati prinse numai printr-un fir sau foite subtiri desprinse de restul ariei: trec la aria vecina
    for a_,gros in(('G_cingul-Post-ventral',.9),*((('G_subcallosal',1.0),) if h=='R' else ())):
        a=names.index(a_);m=R==a;c,g=label(E(m,H)>gros);y=np.bincount(c.ravel());y[0]=0;mm=E(~(c==y.argmax()),H)<=gros+H;rau=m&~mm;c,g=label(rau);y=np.bincount(c.ravel())*H**3;y[0]=0;rau=(y>25)[c];w=np.argsort(-y)[:4];say(h,a_,'mutat mm3',round(rau.sum()*H**3),[(int(y[k]),(np.argwhere(c==k).min(0)[::-1]*H+o).round().astype(int).tolist(),(np.argwhere(c==k).max(0)[::-1]*H+o).round().astype(int).tolist()) for k in w if y[k]>25])
        if rau.any(): ix=dt(m|~U|(R==MW[0]),return_distances=False,return_indices=True);R[rau]=R[tuple(ix)][rau];say('   la',[(names[k],int(n_*H**3)) for k,n_ in zip(*np.unique(R[rau],return_counts=True))])
    if len(_a)>2 and _a[2]=='bucati':
        for a in range(K):
            m=R==a
            if not m.any() or a in MW: continue
            s=tuple(slice(x.min(),x.max()+1) for x in np.nonzero(m));c,g=label(m[s])
            if g>1: y=np.bincount(c.ravel())*H**3;y[0]=0;w=np.argsort(-y)[:g];print(h,names[a],[(int(y[k]),((np.argwhere(c==k).mean(0)+[x.start for x in s])[::-1]*H+o).round().astype(int).tolist()) for k in w][:6])
        sys.exit()
    it=int(round(SIG**2/(2/7*H**2)));M=np.full(U.shape,255,np.uint8);M[U]=0
    for a in(1,2):
        g=(M<a);e=np.zeros_like(g)
        for dz in(-1,0,1):
            for dy in(-1,0,1):
                for dx in(-1,0,1): e|=np.roll(g,(dz,dy,dx),(0,1,2))
        M[e&~g]=a
    F={};best=np.zeros(U.shape,np.float32);Q=np.full(U.shape,-1,np.int16)
    for a in range(K):
        m=R==a
        if not m.any(): continue
        t=[(max(x.min()-10,0),min(x.max()+11,y)) for x,y in zip(np.nonzero(m),U.shape)];s=tuple(slice(*x) for x in t);g=difuz(m[s].astype(np.float32),U[s],B[0][s],B[1][s],B[2][s],it);g=afara(g,M[s]);F[a]=Camp(g,[x[0] for x in t]);w=(g>best[s])&(M[s]<255)&(a!=MW[0]);best[s]=np.where(w,g,best[s]);Q[s]=np.where(w,a,Q[s])
    c=F[MW[0]];s=tuple(slice(x,x+y) for x,y in zip(c.o,c.F.shape));Q[s]=np.where((c.F>.5)&(M[s]<255),MW[0],Q[s]) # miezul se masoara fata de tot restul, nu fata de fiecare arie; altfel ar face creste pe hotarele dintre arii
    say('campuri',len(F),'pasi',it)
    # fetele dintre bucati
    nn=np.array(U.shape[::-1])+1;L=[]
    for ax in range(3):
        a=[slice(None)]*3;b=[slice(None)]*3;a[ax]=slice(0,-1);b[ax]=slice(1,None);a,b=tuple(a),tuple(b);x,y=Q[a],Q[b];m=(x!=y)&(x>=0)&(y>=0)&~(B[ax][a]&(D[a]+D[b]<1.05*H))&(np.minimum(M[a],M[b])<=1);c=np.stack(np.nonzero(m),1);A_,B_=x[m],y[m];c[:,ax]+=1;u_,v_=[(1,2),(2,0),(0,1)][ax];q=[]
        for du,dv in((0,0),(1,0),(1,1),(0,1)): w=c.copy();w[:,u_]+=du;w[:,v_]+=dv;q.append(w[:,2]+nn[0]*(w[:,1]+nn[1]*w[:,0]))
        L.append((np.stack(q,1),A_,B_))
    q=np.concatenate([a[0] for a in L]);A_=np.concatenate([a[1] for a in L]).astype(int);B_=np.concatenate([a[2] for a in L]).astype(int);u,q=np.unique(q,return_inverse=True);q=q.reshape(-1,4);G=np.stack([u//(nn[0]*nn[1]),u//nn[0]%nn[1],u%nn[0]],1).astype(float)-.5 # colturi, in coordonate de grila
    # eticheta de o parte si de alta a fiecarui varf
    pe=np.unique(np.concatenate([np.stack([q.ravel(),np.repeat(A_,4)],1),np.stack([q.ravel(),np.repeat(B_,4)],1)]),axis=0);ct=np.bincount(pe[:,0],minlength=len(G));st=np.cumsum(np.r_[0,ct[:-1]]);say('varfuri',len(G),'fete',len(q),'pe hotare multiple',int((ct>2).sum()))
    def camp(a,g): return F[a](g)
    def aseaza(G,pas): # muta varfurile pe locul unde campurile bucatilor vecine sunt egale
        T_=G.copy()
        for c in(2,3,4):
            i=np.flatnonzero(ct==c) if c<4 else np.flatnonzero(ct>=4)
            if not len(i): continue
            k=np.stack([pe[st[i]+a,1] for a in range(c)],1);g=G[i];e=.35;V=np.zeros((len(i),c,4),np.float32)
            for a in np.unique(k):
                w=np.nonzero(k==a);x=g[w[0]];V[w[0],w[1],0]=camp(a,x)
                for y in range(3): dx=np.zeros(3);dx[y]=e;V[w[0],w[1],1+y]=(camp(a,x+dx)-camp(a,x-dx))/(2*e)
            mz=(k==MW[0])[...,None];nm_=(~mz).sum(1,keepdims=True);me=np.where(mz,0,V).sum(1,keepdims=True)/np.maximum(nm_,1);ce=V.copy();ce[...,0]-=.5;V=np.where(mz,ce,V-me);J=V[:,:,1:].astype(float);r=-V[:,:,0].astype(float);JJ=np.einsum('nki,nkj->nij',J,J)+np.eye(3)*2e-4;s=np.linalg.solve(JJ,np.einsum('nki,nk->ni',J,r)[...,None])[...,0];l_=np.linalg.norm(s,axis=1,keepdims=True);T_[i]=g+pas*s*np.minimum(1,.6/np.maximum(l_,1e-9))
        return T_
    es=np.unique(np.sort(np.concatenate([q[:,[a,(a+1)%4]] for a in range(4)]),1),axis=0);nv=len(G)
    kv=np.minimum(ct,4);t_=kv[es]; # un varf de pe o linie de intalnire se netezeste numai cu vecinii de pe aceeasi linie
    r_=np.concatenate([es,es[:,::-1]]);r_=r_[kv[r_[:,1]]>=kv[r_[:,0]]];AD=sp.csr_matrix((np.ones(len(r_)),(r_[:,0],r_[:,1])),(nv,nv));AD=sp.diags(1/np.maximum(np.asarray(AD.sum(1)).ravel(),1))@AD;are=np.asarray(AD.sum(1)).ravel()>0
    x=G.copy()
    for _ in range(7):
        x=aseaza(x,.9);y=x.copy();y[are]=.5*x[are]+.5*(AD@x)[are];x=y
    x=aseaza(aseaza(x,.9),.9);say('asezate, deplasare mediana',np.median(np.linalg.norm(x-G,axis=1))*H)
    w=o+x[:,::-1]*H;a_,b_=np.minimum(A_,B_),np.maximum(A_,B_);q=np.where((A_>B_)[:,None],q[:,::-1],q);d1=np.linalg.norm(w[q[:,0]]-w[q[:,2]],axis=1)<=np.linalg.norm(w[q[:,1]]-w[q[:,3]],axis=1);tri=np.concatenate([np.where(d1[:,None],q[:,[0,1,2]],q[:,[1,2,3]]),np.where(d1[:,None],q[:,[0,2,3]],q[:,[1,3,0]])]);pr=np.tile(a_*1000+b_,2);mi=MW[0];fl=pr%1000==mi;tri[fl]=tri[fl][:,::-1];pr[fl]=mi*1000+pr[fl]//1000 # miezul este mereu prima parte, ca normala lui sa fie neintrerupta
    np.savez(X+'aps/'+f'tai_brut_{h}.npz',w=w,tri=tri,pr=pr,mi=mi)
    # ---- scoarta: aceleasi campuri, citite pe suprafata
    g=((v-n*.15-o)/H)[:,::-1];S=np.zeros((len(v),K),np.float32)
    for a in F: S[:,a]=F[a](g)
    z=S.max(1)<=0;S[z,l0[z]]=1e-6 # varfuri iesite din campuri: raman la aria lor
    S[:,MW[0]]+=1e-6;q=S.copy();q[:,MW[0]]=0;S[:,MW[0]]=np.maximum(S[:,MW[0]]+q.max(1)-.5,0);lb=S.argmax(1);a=adj(len(v),f)
    for _ in range(3): # firimituri
        e=a.tocoo();k=lb[e.row]==lb[e.col];nc,cc=connected_components(sp.csr_matrix((np.ones(k.sum()),(e.row[k],e.col[k])),a.shape),directed=False);sz=np.bincount(cc);mx=np.zeros(K);fi=np.zeros(nc,int);fi[cc]=lb;np.maximum.at(mx,fi,sz);bad=sz[cc]<np.maximum(40,.12*mx[lb]);print('firimituri',int(bad.sum()))
        if not bad.any(): break
        S[bad,lb[bad]]=0;S[bad]+=1e-3*(a[np.flatnonzero(bad)]@S);S[bad,lb[bad]]=0;lb=S.argmax(1)
    def nbuc(l): e=a.tocoo();k=l[e.row]==l[e.col];nc,cc=connected_components(sp.csr_matrix((np.ones(k.sum()),(e.row[k],e.col[k])),a.shape),directed=False);sz=np.bincount(cc);t=np.zeros(nc,int);t[cc]=l;return np.bincount(t[sz>40],minlength=K)
    n0,n1=nbuc(l0),nbuc(lb);say('varfuri cu alta arie',round(float((lb!=l0).mean()*100),2),'%; arii rupte in plus',[(names[i],int(n0[i]),int(n1[i])) for i in np.flatnonzero(n1>n0)]);np.savez(X+'aps/'+f'lab2_{h}.npz',lab=lb,names=np.array(names))
    oB=np.load(X+'br.npy',mmap_mode='r');C=np.load(X+'crop.npy');A4=np.load(X+'A400.npy');O=A4[:3,3]+.4*C[::-1,0];hh=np.load(X+'h.npy',mmap_mode='r')
    oc=((np.asarray(oB)>0)&(np.asarray(hh)==(1 if h=='L' else 2))).astype(np.float32);sm=lambda g,k:map_coordinates(g,((v+n*k-O)/.4)[:,::-1].T,order=1);ao=np.ones(len(v))
    for s,k,c0,m1,m2 in((1.6,.5,.36,1.9,.62),(3.5,1.2,.44,1.9,.5),(9,2.4,.46,1.8,.4)): ao*=1-np.clip((sm(gaussian_filter(oc,s,truncate=3),k)-c0)*m1,0,1)*m2
    V2,F2,L2=split(v,f,np.c_[n,ao],S,lb);nz=V2[:,3:6]@T[:3,:3].T;nz/=np.maximum(np.linalg.norm(nz,axis=1,keepdims=True),1e-9);vv=mni(V2[:,:3]);fn=np.cross(vv[F2[:,1]]-vv[F2[:,0]],vv[F2[:,2]]-vv[F2[:,0]])
    if (fn*nz[F2[:,0]]).sum()<0: F2=F2[:,::-1]
    out=[];md=None
    for k,x in enumerate(names):
        t=F2[L2==k]
        if not len(t): continue
        uu,i=np.unique(t,return_inverse=True)
        if k==MW[0]: md=(V2[uu,:3],i.reshape(-1,3),V2[uu,3:6]);continue
        ro,la,g=NM[('D',x)];out.append(dict(src='E',key=x,side=h.lower(),ro=ro,la=la,g=g,v=vv[uu],f=i.reshape(-1,3),n=nz[uu],ao=np.clip(V2[uu,6],.05,1),fid='S',vol=None))
    pickle.dump(out,open(X+f'aps/b_cortex_{h}2.pkl','wb'));np.savez(X+'aps/'+f'med_{h}.npz',v=md[0],f=md[1],n=md[2]);say('scoarta',len(out),sum(len(r['f']) for r in out))

if __name__=='__main__' and sys.argv[1]=='uneste': pickle.dump(sum((pickle.load(open(X+f'aps/b_cortex_{h}2.pkl','rb')) for h in 'LR'),[]),open(W+'out/b_cortex.pkl','wb'))
if __name__=='__main__' and sys.argv[1]=='fete': # simplificare pe perechi, cu marginile pastrate, plus peretele median -> out/tai_<x>.npz
    h=sys.argv[2];x={'L':'s','R':'d'}[h];from citire import S as ST
    ID={s['id']:i for i,s in enumerate(ST)};z=np.load(X+'aps/'+f'tai_brut_{h}.npz');w,tri,pr=z['w'],z['tri'],z['pr'];names=[str(a) for a in np.load(X+'aps/'+f'lab2_{h}.npz')['names']];LA={r['key']:r['la'] for r in pickle.load(open(X+f'aps/b_cortex_{h}2.pkl','rb'))};NR={(s['la'],s['s']):i for i,s in enumerate(ST)};cor=ID['substantia-alba-hemispherii-cerebri-'+x];nr=lambda k:cor if names[k]=='Medial_wall' else NR[LA[names[k]],x]
    V=[];Fc=[];Pa=[];Nn=[];k0=0;tot=len(tri);mi=int(z['mi'])
    def nrm(v,g): c=np.cross(v[g[:,1]]-v[g[:,0]],v[g[:,2]]-v[g[:,0]]);o=np.stack([np.bincount(g.ravel(),np.repeat(c[:,a],3),len(v)) for a in range(3)],1);return o/np.maximum(np.linalg.norm(o,axis=1,keepdims=True),1e-9)
    def marg(y,g): e=np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);u,c=np.unique(e,axis=0,return_counts=True);b=u[c!=2];return len(b),round(float(np.linalg.norm(y[b[:,0]]-y[b[:,1]],axis=1).sum()),1)
    stricate=0;nmz=nrm(w,tri[pr//1000==mi])
    for c in np.unique(pr):
        g=tri[pr==c];nl=nmz if c//1000==mi else nrm(w,g);u,g=np.unique(g,return_inverse=True);g=g.reshape(-1,3).astype(np.int32);y=w[u]
        if len(g)<2: continue
        y0,ny=y,nl[u]
        if len(g)>60:
            mg=marg(y,g)
            for ag in(4,3,None): # daca marginea s-a schimbat (o gaura mica la intalnirea a trei bucati), se incearca mai bland, apoi ramane plasa intreaga
                if ag is None: stricate+=1;break
                s=pyfqmr.Simplify();s.setMesh(y,g);s.simplify_mesh(target_count=int(len(g)*(.3 if c//1000==mi else .16)),aggressiveness=ag,preserve_border=True,verbose=False);y1,g1,_=s.getMesh()
                if len(g1): y,g=y1,g1;break
        if len(g): V.append(y);nv=ny[cKDTree(y0).query(y)[1]];nf=nrm(y,g);zr=(nv*nf).sum(1)<.35;nv[zr]=nf[zr];Nn.append(nv);Fc.append(g+k0);k0+=len(y);Pa.append((nr(c//1000),nr(c%1000),len(g)))
    say(h,'fete simplificate',tot,'->',sum(a[2] for a in Pa),'nesimplificate',stricate);Pa=[(a,b,c,-1,0) for a,b,c in Pa]
    # fata mediana: relieful din median2.py, impartit pe structuri; in rest, peretele median al scoartei
    m2=np.load(W+f'out/med2_{x}.npz');dd,mk,et,x0=m2['d'],m2['m'],m2['e'],float(m2['p']);sg=-1 if h=='L' else 1;G_=[''] +[s['g'] for s in ST];I_=['']+[s['id'] for s in ST]
    cls=lambda e:(lambda a,b:'T' if a=='th' else 'H' if a=='hy' else 'P' if a=='hp' else 'A' if a=='am' else 'S' if b.startswith('septum') else 'C' if b.startswith('corpus-callosum') else 'F' if b.startswith(('fornix','fibrae-fornicis')) else 'E' if b.startswith(('glandula','haben','stria-med')) else 'W' if a in('wm','wc','wa','wp','','so') else 'X'+b)(G_[e],I_[e]);ue,ei=np.unique(et,return_inverse=True);cl=np.array([cls(e) for e in ue]);uc,ci=np.unique(cl,return_inverse=True);cm=ci[ei.reshape(et.shape)]
    O=np.stack([gaussian_filter((cm==a).astype(np.float32),3.5) for a in range(len(uc))]);cm=O.argmax(0);p2=2;dg,mg,cg=dd[::p2,::p2],mk[::p2,::p2],cm[::p2,::p2];zg,yg=np.meshgrid(-36+.2*p2*np.arange(dg.shape[0]),-76+.2*p2*np.arange(dg.shape[1]),indexing='ij');Vg=np.stack([x0+sg*dg,yg,zg],-1).reshape(-1,3);ix_=np.arange(dg.size).reshape(dg.shape);c4=np.stack([ix_[:-1,:-1],ix_[:-1,1:],ix_[1:,1:],ix_[1:,:-1]],-1).reshape(-1,4);ok=(mg.ravel()[c4]>-.45).any(1);c4=c4[ok];t3=np.concatenate([c4[:,[0,1,2]],c4[:,[0,2,3]]]);t3=t3 if sg>0 else t3[:,::-1];kt=np.concatenate([cg.ravel()[c4[:,0]]]*2)
    v0p=W+f'out/med2_v0_{x}.npz'
    if os.path.exists(v0p): # marginea mutata de median2_margine.py se taie exact pe contur, nu pe patratele grilei
        niv=-.45;sm_=mg.ravel().astype(float);sch=(np.abs(np.load(v0p)['m'][::p2,::p2]-mg)>.02).ravel();din=sm_[t3]>niv;tai=~din.all(1)&sch[t3].any(1);pas_=t3[tai];kp=kt[tai];ds_=din[tai];Nou=[];idx={};Tn=[];Kn=[]
        def pe(i,j):
            c=(min(i,j),max(i,j))
            if c not in idx: s_=(niv-sm_[c[0]])/(sm_[c[1]]-sm_[c[0]]);idx[c]=len(Vg)+len(Nou);Nou.append(Vg[c[0]]*(1-s_)+Vg[c[1]]*s_)
            return idx[c]
        for tr_,k_,b_ in zip(pas_.tolist(),kp.tolist(),ds_.tolist()):
            n_=sum(b_)
            if n_==0: continue
            r_=b_.index(True) if n_==1 else (b_.index(False)+1)%3;i_,j_,l_=tr_[r_],tr_[(r_+1)%3],tr_[(r_+2)%3]
            if n_==1: Tn.append((i_,pe(i_,j_),pe(i_,l_)));Kn.append(k_)
            else: q1,q2=pe(j_,l_),pe(i_,l_);Tn+=[(i_,j_,q1),(i_,q1,q2)];Kn+=[k_,k_]
        if Nou: Vg=np.concatenate([Vg,np.array(Nou)])
        t3=np.concatenate([t3[~tai],np.array(Tn,int).reshape(-1,3)]);kt=np.concatenate([kt[~tai],np.array(Kn,int)]);print(x,'marginea fetei mediane taiata pe contur:',int(tai.sum()),'triunghiuri')
    def pune_(V0,g,ident,al,fel,rap,n0):
        global k0
        u,g=np.unique(g,return_inverse=True);g=g.reshape(-1,3).astype(np.int32);y=V0[u].astype(float);y0,ny=y,n0[u]
        if rap<1 and len(g)>80: s=pyfqmr.Simplify();s.setMesh(y,g);s.simplify_mesh(target_count=int(len(g)*rap),aggressiveness=4,preserve_border=True,verbose=False);y,g,_=s.getMesh()
        V.append(y);Nn.append(ny[cKDTree(y0).query(y)[1]]);Fc.append(g+k0);k0+=len(y);Pa.append((cor,ident,len(g),int(al),fel))
    ngr=nrm(Vg,t3)
    for a in range(len(uc)):
        g=t3[kt==a]
        if len(g)<20: continue
        w_=et[(cm==a)&(mk>0)&np.isin(ei.reshape(et.shape),np.flatnonzero(cl==uc[a]))];nume='' if not len(w_) else I_[np.bincount(w_).argmax()];ident=cor if uc[a]=='W' or not nume else ID[nume];pune_(Vg,g,ident,uc[a] in 'WCFS',1,.3,ngr);print(x,uc[a],nume,len(g))
    q=np.load(X+'aps/'+f'med_{h}.npz');v0,f0=q['v'].astype(float),q['f'];r=((v0[:,2]+36)/.2,(v0[:,1]+76)/.2);mv=map_coordinates(mk,r,order=1,mode='constant',cval=-2);dv=map_coordinates(dd,r,order=1,mode='nearest');sub=(mv>1.)&(np.abs(v0[:,0]-x0)<dv+4);v0=v0-q['n']*.9;g=f0[~sub[f0].all(1)];pune_(v0,g,cor,1,0,1.,nrm(v0,f0))
    np.savez(W+f'out/tai_{x}.npz',v=mni(np.concatenate(V)),f=np.concatenate(Fc),p=np.array(Pa),q=np.zeros(k0),n=(lambda a:a/np.maximum(np.linalg.norm(a,axis=1,keepdims=True),1e-9))(np.concatenate(Nn)@T[:3,:3].T*np.sign(np.linalg.det(T[:3,:3]))));say('cu fata mediana',sum(a[2] for a in Pa))

if __name__=='__main__' and sys.argv[1]=='textura': # tesutul scanat, la 0,5 mm, pentru culoarea taieturilor: intensitatea normalizata (0 = alb, 1 = cenusiu) si distanta pana la suprafata -> data/tesut-<x>-<i>.webp
    from PIL import Image
    from scipy.ndimage import distance_transform_edt as dt
    h=sys.argv[2];x={'L':'s','R':'d'}[h];z=np.load(X+f'pial_{h}.npz');v,n=z['v'].astype(float),z['n'].astype(float);p5=.5;o=np.floor(v.min(0)-1.5);N=np.ceil((v.max(0)+1.5-o)/p5).astype(int)+1;N=(N+3)//4*4
    C=np.load(X+'crop.npy');A4=np.load(X+'A400.npy');O=A4[:3,3]+.4*C[::-1,0];U=umple(v,z['f'].astype(np.int64),o,N,p5)
    a=np.clip(((o-O)/.4).astype(int)-2,0,None);b=((o+N*p5-O)/.4).astype(int)+3;s=tuple(slice(a[k],b[k]) for k in(2,1,0));nn=np.clip(np.asarray(np.load(X+'nn400.npy',mmap_mode='r')[s]).astype(np.float32),-6,3);tis=np.asarray(np.load(X+'tis.npy',mmap_mode='r')[s]);bun=tis&(nn>-.9);nn=np.where(bun,np.clip(nn,-.6,1.5),0);O_=O+a*.4
    q=np.meshgrid(*[(np.arange(N[k])*p5+o[k]-O_[k])/.4 for k in(2,1,0)],indexing='ij');w=map_coordinates(bun.astype(np.float32),q,order=1);T_=map_coordinates(nn,q,order=1)/np.maximum(w,.05);T_=np.clip(T_,-.6,1.5);g=w>.6
    ix_=dt(~g,return_distances=False,return_indices=True);T_=T_[tuple(ix_)];T_=np.where(E(~(U|g),p5)<2.5,T_,1.)
    sd=E(U,p5)-E(~U,p5);r=np.abs(sd)<2.2;k,j,i=np.nonzero(r);p=np.stack([i,j,k],1)*p5+o;d,q=cKDTree(v).query(p,k=3,workers=2);e=((p[:,None]-v[q])*n[q]).sum(2);w=1/(d+.1);e=(e*w).sum(1)/w.sum(1);d=d[:,0];e=np.where(d<1.,e,np.sign(e)*np.maximum(np.abs(e),d*.7));e=np.where((-e>0)==U[r],-e,np.sign(sd[r])*.12);sd=np.clip(sd,-1.6,1.6).astype(np.float32);sd[r]=np.clip(e,-1.6,1.6);sd=gaussian_filter(sd,.5)
    ch=np.stack([np.clip((T_+.6)/2.1,0,1),np.clip(sd/3.2+.5,0,1)]);col=max(1,3600//N[0]//1);col=min(col,int(4000//N[0]));rd=int(4000//N[1]);fis=[]
    for c in range(2):
        for f in range(0,N[2],col*rd):
            im=np.zeros((rd*N[1],col*N[0]),np.uint8);
            for k in range(f,min(f+col*rd,N[2])): a,b=divmod(k-f,col);im[a*N[1]:(a+1)*N[1],b*N[0]:(b+1)*N[0]]=(ch[c,k]*255).round()
            im=im[:int(np.ceil((min(f+col*rd,N[2])-f)/col))*N[1]];nume=f'tesut-{x}-{len(fis)}.webp';Image.fromarray(im).convert('RGB').save(W+'site/data/'+nume,quality=72 if c==0 else 80,method=4);fis.append([c,int(f),int(min(f+col*rd,N[2])),os.path.getsize(W+'site/data/'+nume)])
    json.dump(dict(o=[float(a) for a in o],n=[int(a) for a in N],pas=p5,col=int(col),rand=int(rd),fis=fis),open(W+f'out/tesut_{x}.json','w'));say(x,N,fis)
