# Teritorii netede: ia intregurile cu subdiviziuni din ad_{s,d}.pkl si hip_{s,d}.pkl, netezeste conturul lor si granitele dintre parti cu volumul fiecarei parti pastrat, apoi taie suprafata neteda a intregului exact pe granite.
# Fiecare varf de pe fata exterioara primeste distanta (mm) pana la granita; js/atlas.js trage din ea o linie de grosime constanta -> out/net_{s,d}.pkl
import sys,pickle,re,time;sys.path.insert(0,'/home/user/w/scripts');sys.path.insert(0,'/home/user/w/scripts');A_=sys.argv[1:];sys.argv=['x','nimic']
import numpy as np
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc,distance_transform_edt as DT,label
from scipy.spatial import cKDTree as KD
from skimage.measure import marching_cubes
import edt as edt_
from rep_n import umple
W='/home/user/w/';h=.25;t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
E=lambda M:edt_.edt(np.ascontiguousarray(M))*h
sdf=lambda M:(np.where(M,E(M)-h/2,-(E(~M)-h/2))).astype(np.float32)
def un(v): return v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
def net(M,s,it=1): # contur neted cu acelasi volum
    v0=M.sum();f=np.clip(sdf(M),-6,6)
    for _ in range(it): f=gf(f,s/h);f-=np.partition(f.ravel(),-v0)[-v0]
    return f
def taie(v,s,f,k): # pastreaza partea cu s[:,k]>0; s = campurile din varfuri, se interpoleaza odata cu pozitia
    x=s[:,k];p=x[f]>0;c=p.sum(1);out=[f[c==3]];nv=[v];ns=[s];n=len(v)
    m=(c==1)|(c==2)
    if m.any():
        g=f[m];pg=p[m];cg=c[m];sing=np.where(cg==1,pg.argmax(1),(~pg).argmax(1));g=np.take_along_axis(g,(sing[:,None]+np.arange(3))%3,1)
        e=np.r_[np.sort(g[:,[0,1]],1),np.sort(g[:,[0,2]],1)];u,iv=np.unique(e,axis=0,return_inverse=True);iv=iv.ravel();a,b=u.T;t=(x[a]/(x[a]-x[b]))[:,None];nv.append(v[a]*(1-t)+v[b]*t);w=s[a]*(1-t)+s[b]*t;w[:,k]=0;ns.append(w);q=len(g);i1,i2=n+iv[:q],n+iv[q:];o=cg==1
        out+=[np.c_[g[o,0],i1[o],i2[o]],np.c_[i1[~o],g[~o,1],g[~o,2]],np.c_[i1[~o],g[~o,2],i2[~o]]]
    f=np.concatenate(out);u,iv=np.unique(f,return_inverse=True);return np.concatenate(nv)[u],np.concatenate(ns)[u],iv.reshape(-1,3)
def vecine(nume,Mk,M,g,sd,vox,vA): # nuclei de cativa mm3 pe care segmentarea i-a pus gresit pe o parte: forma buna de pe partea cealalta, oglindita si potrivita dupa cutia intregului; bucatile mari ale aceleiasi benzi se leaga
    from skimage.graph import route_through_array
    for i,(dela,vol,feres) in dict(VECINE.get(g,{})).items():
        k=nume.index(i+'-'+sd);feres=[nume.index(f+'-'+sd) for f in feres]
        if dela==sd: m=Mk[k].copy()
        else: m=vA(i)
        l,_=label(m);c=np.bincount(l.ravel());c[0]=0;m0=l==c.argmax();m=m0&M;nv=max(int(vol/h**3),0);d_=np.where(M,E(~m0),99.)
        for f in feres: d_[Mk[f]]=99.
        if vol and m.sum()<nv: m=d_<=np.partition(d_.ravel(),nv)[nv]
        say('asezat',i,sd,'mm3',round(Mk[k].sum()*h**3,1),'->',round(m.sum()*h**3,1));Mk[k]=m
        for j in range(len(Mk)):
            if j!=k: Mk[j]=Mk[j]&~m
    if g=='hp':
        for k,i in enumerate(nume):
            if not re.match('gyrus-dentatus|cornu-ammonis-regio-iv',i): continue
            l,_=label(Mk[k],np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;o_=[a for a in np.argsort(-c) if c[a]>.08*c.max()]
            for a in o_[1:]:
                A_1,B_1=l==o_[0],l==a;i0=np.array(np.unravel_index(np.where(B_1,E(~A_1),1e9).argmin(),M.shape));i1=np.array(np.unravel_index(np.where(A_1,((np.indices(M.shape)-i0[:,None,None,None])**2).sum(0),1e12).argmin(),M.shape));cst=np.where(M,1+3/(.3+E(M)),50.);T,_c=route_through_array(cst,i0,i1,geometric=True);t=np.ones(M.shape,bool);t[tuple(np.array(T).T)]=False;m=(E(t)<=.85)&M;say('legat',i,round(len(T)*h,1),'mm')
                Mk[k]=Mk[k]|m
                for j in range(len(Mk)):
                    if j!=k: Mk[j]=Mk[j]&~m
    return Mk
VECINE=dict(th={'nucleus-ventralis-anterior-pars-magnocellularis':('d',9,['nucleus-mediodorsalis-thalami-pars-medialis']),'nucleus-limitans-et-suprageniculatus':('d',13,[]),'nucleus-lateralis-dorsalis-thalami':('d',14,['nucleus-anteroventralis-thalami'])},am={'nucleus-amygdalae-medialis':('d',11,[])})
def izo(F,o,pas=2): # suprafata F=0 pe grila rara; x,y,z in mm
    v,f,_,_=marching_cubes(F[::pas,::pas,::pas],0.);return v*pas,f
def gata(v,f,gr,o,semn): # indici -> mm, normale din gradient, fete orientate in afara
    n=un(semn*np.stack([mc(d,v.T,order=1,mode='nearest') for d in gr],1))[:,::-1];p=v[:,::-1]*h+o;a=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);ok=np.linalg.norm(a,axis=1)>1e-7;f=f[ok]
    r=(a[ok]*n[f].sum(1)).sum(1)<0;f=np.where(r[:,None],f[:,::-1],f);return p,f,n
def parti(nume,Mk,phi,sb,it,o,pi_=2,extra=None):
    M=phi>0;K=len(nume);L=np.full(M.shape,-1,np.int16)
    for k in np.argsort([-m.sum() for m in Mk]): # nucleii mici raman deasupra; cel cazut in afara conturului neted se aduna inapoi langa locul lui
        m=Mk[k];nv=int(m.sum())
        if (m&M).sum()<.8*nv: d_=np.where(M,E(~m),99.);m=d_<=max(np.partition(d_.ravel(),nv)[nv],h);say('adus inapoi',nume[k],nv*h**3)
        L[m]=k
    L=L[tuple(DT(L<0,return_distances=False,return_indices=True))];tv=np.bincount(L[M],minlength=K).astype(float);b=np.zeros(K);B=E(~M)<4*sb;l=L
    for r in range(it):
        G=np.stack([gf((l==k).astype(np.float32),sb/h,truncate=3) for k in range(K)]);g=G[:,M][:,::3];
        for s in range(60): c=np.bincount((g+b[:,None]).argmax(0),minlength=K)*3.;e=np.clip((tv-c)/np.maximum(tv,1),-1,1);b+=.06*e*(.95**s);b-=np.average(b,weights=tv)
        G+=b[:,None,None,None].astype(np.float32);l=G.argmax(0);
    for k in range(K): G[k]=gf(G[k],.35/h)
    for k,i in enumerate(nume): # corpul geniculat lateral nu trece dincolo de conturul trasat pe scanare: compensarea volumului il facea sa apara si intre nucleul ventral posterolateral si pulvinar
        if 'geniculatum' in i:
            G[k]+=.8*gf(Mk[k].astype(np.float32),.35/h);l0=G.argmax(0);Z=M&(l0==k)&(E(~Mk[k])>.7);ix=DT(~(M&(l0!=k)),return_distances=False,return_indices=True);ln=l0[tuple(ix)]
            for j in np.unique(ln[Z]): G[j]+=1.5*gf((Z&(ln==j)).astype(np.float32),.35/h)
            G[k]-=1.5*gf(Z.astype(np.float32),.35/h);say(i,'in afara conturului',round(Z.sum()*h**3,1),'mm3 ->',[nume[j] for j in np.unique(ln[Z])])
    ne=0
    if extra:
        for i,f_ in extra(G): nume=nume+[i];K+=1;ne+=1;tv=np.r_[tv,0];G=np.concatenate([G,(G.max(0)+f_*.25)[None]])
    l=np.where(M,G.argmax(0),-1)
    for k in range(K): # insulele mici trec la vecin
        if k>=K-ne: continue
        q,nq=label(l==k,np.ones((3,3,3)))
        if nq>1: c=np.bincount(q.ravel());c[0]=0;m=(q>0)&(c[q]<.12*c.max());G[k]=np.where(E(~m)<=.5,G[k]-1.5,G[k])
    c=np.bincount(G[:,M].argmax(0),minlength=K);cv=c;say('volume',{n[:22]:(round(tv[k]*h**3),round(c[k]*h**3)) for k,n in enumerate(nume)})
    v,f=izo(phi,o);GR=np.gradient(phi);S0=np.stack([mc(g_,v.T,order=1) for g_ in G],1);OUT={};PT=[];IN=[[] for _ in nume];top=np.sort(G,0)[-1]
    dg=[np.gradient(g_) for g_ in G]
    for k in range(K):
        for j in range(k+1,K):
            D=G[k]-G[j];z=(np.minimum(G[k],G[j])>top-.12)&(phi>-.8)
            if not (z&(D>0)).any() or not (z&(D<0)).any(): continue
            x=[slice(max(0,a.min()-10),a.max()+10) for a in np.nonzero(z)];y=tuple(x)
            try: vi,fi,_,_=marching_cubes(D[y][::pi_,::pi_,::pi_],0.,mask=(E(~z[y])<max(1.2,5*h))[::pi_,::pi_,::pi_])
            except (ValueError,RuntimeError): continue
            vi=vi*pi_+[a.start for a in x];R_=[q for q in range(K) if q not in(k,j)];s=np.stack([mc(phi,vi.T,order=1,mode='nearest')]+[mc(G[k],vi.T,order=1,mode='nearest')*.5+mc(G[j],vi.T,order=1,mode='nearest')*.5-mc(G[q],vi.T,order=1,mode='nearest') for q in R_],1)
            for q in range(s.shape[1]):
                if len(fi) and (s[:,q]<=0).any(): vi,s,fi=taie(vi,s,fi,q)
            if not len(fi): continue
            gr=[dg[k][c_]-dg[j][c_] for c_ in range(3)];IN[k].append(gata(vi,fi,gr,o,-1));IN[j].append(gata(vi,fi,gr,o,1))
    EX=[]
    for k in range(K):
        s=S0[:,[k]]-np.delete(S0,k,1);vk,fk=v,f
        for q in range(K-1):
            if (s[:,q]<=0).any(): vk,s,fk=taie(vk,s,fk,q)
            if not len(fk): break
        EX.append((vk,fk))
        if len(fk): # marginea deschisa = granita
            e=np.sort(np.r_[fk[:,[0,1]],fk[:,[1,2]],fk[:,[2,0]]],1);u,c=np.unique(e,axis=0,return_counts=True);u=u[c==1];t=np.linspace(0,1,8)[:,None,None];PT.append((vk[u[:,0]]*(1-t)+vk[u[:,1]]*t).reshape(-1,3))
    T_=KD(np.concatenate(PT)) if PT else None
    for k,i in enumerate(nume):
        P,N,F_,D_,n=[],[],[],[],0
        vk,fk=EX[k]
        for a in ([gata(vk,fk,GR,o,-1)] if len(fk) else [])+IN[k]:
            P.append(a[0]);F_.append(a[1]+n);N.append(a[2]);n+=len(a[0]);D_.append(np.full(len(a[0]),9.) if D_ or not len(fk) or i.startswith('lamina-med') else T_.query(vk)[0]*h)
        q=np.minimum(G[k]-np.where(G[k]>=top,np.partition(G,-2,0)[-2] if K>1 else 0,top),phi);iv,if_,_,_=marching_cubes(np.pad(q,1,constant_values=-1)[::2,::2,::2],0.) if (q[1::2,1::2,1::2]>0).any() else (np.zeros((0,3)),np.zeros((0,3),int),0,0)
        OUT[i]=dict(v=np.concatenate(P),f=np.concatenate(F_),n=np.concatenate(N),d=np.concatenate(D_),inch=((iv*2-1)[:,::-1]*h+o,if_),vol=cv[k]*h**3)
    return OUT,G,v,f
def coada(M,rmin,rth=1.45): # corpul gros se netezeste ca intreg; coada subtire devine un cordon neted de-a lungul axei ei, cu grosimea masurata
    from skimage.graph import route_through_array
    from scipy.ndimage import gaussian_filter1d as g1
    e=E(M);G_=(E(~(e>rth))<=rth+.3)&M if 0 else (DT(~(e>rth))*h<=rth+.3)&M;l,_=label(G_);c=np.bincount(l.ravel());c[0]=0;G_=l==c.argmax();C=M&~G_;l,q=label(C,np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;C=l==c.argmax();f=net(G_|(M&~C),2.,2)
    cst=np.where(M,1/(e+.15)**2,1e4);p=np.stack(np.nonzero(C),1);a=np.array(np.unravel_index(e.argmax(),M.shape));from skimage.graph import MCP_Geometric as MG;m=MG(cst);D,_=m.find_costs([tuple(a)],find_all_ends=True);b=p[D[tuple(p.T)].argmax()];P=np.array(m.traceback(tuple(b)),int);k0=np.nonzero(G_[tuple(P.T)])[0].max();P=P[max(0,k0-int(20/h)):].astype(float)
    r=g1(np.maximum(e[tuple(np.clip(np.round(P).astype(int),0,np.array(M.shape)-1).T)],rmin).clip(0,2.6),24,mode='nearest');P=g1(P,14,axis=0,mode='nearest');s_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]*h;v=e[C].size*h**3;np_=s_>20
    r*=np.sqrt(np.clip(v/(np.pi*(r[1:]**2*np.diff(s_))[np_[1:]].sum()),.8,1.5));x=np.stack(np.nonzero(DT(~M)*h<4),1);d,j=KD(P).query(x);T=np.full(M.shape,-6.,np.float32);T[tuple(x.T)]=r[j]-d*h;say('coada: lungime',round(s_[-1]),'mm, raza',r.min().round(2),r.max().round(2));k=1.2;say('volume: tot',round(M.sum()*h**3),'corp',round(G_.sum()*h**3),round((f>0).sum()*h**3),'coada',round(C.sum()*h**3),round((T>0).sum()*h**3));return np.clip(gf(k*np.logaddexp(np.clip(f,-6,6)/k,T/k)-k*np.log(2)*np.exp(-np.abs(f-T)/k),.4/h),-6,6)
def intreg(phi,o,pas=2): v,f=izo(phi,o,pas);p,f,n=gata(v,f,np.gradient(phi),o,-1);return dict(v=p,f=f,n=n,vol=(phi>0).sum()*h**3)
CFG=dict(th=(1.15,2,1.1,5),hp=(.9,1,.7,3),am=(1.5,2,1.,5),hy=(.9,1,.7,3),bg=0) # netezirea conturului (mm, treceri), a granitelor (mm, treceri)
if __name__=='__main__':
    sd=A_[0];CARE=A_[1:] or list(CFG);A=pickle.load(open(W+f'out/ad_{sd}.pkl','rb'));H=pickle.load(open(W+f'out/hip_{sd}.pkl','rb'));import json,os;S={s['id']:s for s in json.load(open('/tmp/atlas0.json'))['structuri']};PF=os.environ.get('NET',W+f'out/')+f'net_{sd}.pkl';OUT=pickle.load(open(PF,'rb')) if len(A_)>1 and os.path.exists(PF) else {}
    for g in CARE:
        if g=='bg': # nucleii bazali, cei subtalamici si cei din mezencefal: fara subdiviziuni proprii, in afara de putamen-accumbens si palid
            def lucru(L_,fc):
                PQ=np.concatenate([A[i+'-'+sd]['v'] for i in L_]);o=PQ.min(0)-5;n=np.ceil((PQ.max(0)+5-o)/h).astype(int);n+=n%2;Mk=[umple(np.asarray(A[i+'-'+sd]['v'],float),np.asarray(A[i+'-'+sd]['f']),o,n,h) for i in L_];return Mk,o,fc(np.logical_or.reduce(Mk))
            Mk,o,phi=lucru(['putamen','nucleus-accumbens','nucleus-caudatus'],lambda M:None);pa=net(Mk[0]|Mk[1],1.5,2);O_,_,_,_=parti(['putamen-'+sd,'nucleus-accumbens-'+sd],Mk[:2],pa,1.3,3,o,3)
            ca=coada(Mk[2],.75);say('caudat',round((ca>0).sum()*h**3));ca=np.minimum(ca,-pa-.05);O_['nucleus-caudatus-'+sd]=intreg(ca,o)
            Mk,o,phi=lucru(['globus-pallidus-lateralis','globus-pallidus-medialis'],lambda M:net(M,1.4,2));O_.update(parti(['globus-pallidus-lateralis-'+sd,'globus-pallidus-medialis-'+sd],Mk,phi,1.2,3,o,3)[0])
            for i,s_ in(('nucleus-subthalamicus',1.),('substantia-nigra',1.3),('nucleus-ruber',1.1)): _,o,phi=lucru([i],lambda M:net(M,s_,2));O_[i+'-'+sd]=intreg(phi,o)
            OUT.update(O_);say('bg fete',sum(len(r['f']) for r in O_.values()),{i:(round(A[i]['vol']) if 'vol' in A[i] else '',round(r['vol'])) for i,r in O_.items()});continue
        w={'th':'thalamus','hp':'hippocampus','am':'corpus-amygdaloideum','hy':'hypothalamus'}[g]+'-'+sd;X_=H if g=='hy' else A;s1,i1,s2,i2=CFG[g]
        nume=[i for i in X_ if i!=w and i in S and S[i]['g']==g and not re.match('hypothalamus|nucleus-reticularis-th|corpus-mamm|columna|tractus|area-pretect',i)]
        PQ=np.concatenate([X_[i]['v'] for i in nume+[w]]);o=PQ.min(0)-4;n=np.ceil((PQ.max(0)+4-o)/h).astype(int);n+=n%2
        if g=='th': # grila cuprinde si corpii geniculati trasati pe scanare, altfel ii taia drept pe dedesubt
            _t=pickle.load(open(W+'out/tras.pkl','rb'));_t=np.concatenate([np.asarray(_t[i]['v'],float) for i in nume if 'geniculatum' in i]);k_=np.maximum(np.ceil((o-_t.min(0)+3)/(2*h)),0).astype(int);o=o-k_*2*h;n=n+2*k_;k_=np.maximum(np.ceil((_t.max(0)+3-(o+n*h))/(2*h)),0).astype(int);n=n+2*k_
        vox=lambda i,Q=X_:umple(np.asarray(Q[i]['v'],float),np.asarray(Q[i]['f']),o,n,h)
        Mk=[vox(i) for i in nume];say(w,n,len(nume));U=np.logical_or.reduce(Mk);MW=vox(w)
        if g=='th': # corpii geniculati sunt cei trasati pe scanare (contururi.py)
            tr=pickle.load(open(W+'out/tras.pkl','rb'));LL=np.stack([E(~m) if m.any() else np.full(m.shape,99.,np.float32) for m in Mk]).argmin(0);ig=[k for k,i in enumerate(nume) if 'geniculatum' in i]
            for k in ig: Mk[k]=umple(np.asarray(tr[nume[k]]['v'],float),np.asarray(tr[nume[k]]['f']),o,n,h)
            MW&=~np.isin(LL,ig);
            for j in range(len(Mk)):
                if j not in ig: Mk[j]=Mk[j]&~Mk[ig[0]]&~Mk[ig[1]]
            MG=None
            if os.path.exists(W+'out/mezencefal_nume.npz'): # marginea laterala si de jos a talamusului, urmarita pe scanarea la 0,2 mm (mezencefal_nume.py)
                q_=np.load(W+'out/mezencefal_nume.npz');AT=[''] + [s_['id'] for s_ in json.load(open('/home/user/w/site/data/atlas.json'))['structuri']];ix=[np.round((o[a_]+np.arange(n[a_])*h-q_['o_'+sd][a_])/.2).astype(int) for a_ in range(3)];nz=q_['N_'+sd].shape[::-1];ok=[(ix[a_]>=0)&(ix[a_]<nz[a_]) for a_ in range(3)];OK=ok[2][:,None,None]&ok[1][None,:,None]&ok[0][None,None];g_=np.ix_(*[ix[a_].clip(0,nz[a_]-1) for a_ in(2,1,0)]);MG={k_:np.where(OK,q_[k_+'_'+sd][g_],0) for k_ in('N','z','IN')};zt_=q_['ZT_'+sd][ix[1].clip(0,nz[1]-1)];MG['z']=MG['z'].astype(bool);MG['IN']=MG['IN'].astype(bool);nr=lambda i:AT.index(i);RTn=MG['N']==nr('nucleus-reticularis-thalami-'+sd);ZG=OK
                for k,i in enumerate(nume):
                    e_=MG['N']==nr(i)
                    if k in ig: Mk[k]=e_|(Mk[k]&~OK)
                    else: Mk[k]=(Mk[k]&~(MG['z']&~e_)&~(np.isin(MG['N'],[nr(nume[a_]) for a_ in ig])))|(e_&MG['z'])
                say('margine noua: adaugat mm3',{i[:24]:round((MG['z']&(MG['N']==nr(i))).sum()*h**3) for i in nume if (MG['z']&(MG['N']==nr(i))).any()})
            U=np.logical_or.reduce(Mk);say('geniculati',[round(Mk[k].sum()*h**3) for k in ig])
        if g=='th':
            ret=vox('nucleus-reticularis-thalami-'+sd);lam=vox('lamina-medullaris-interna-thalami-'+sd);ret=ret if MG is None else ((ret&~MG['z'])|(RTn&OK));MW=MW if MG is None else MW&~(MG['z']&~np.isin(MG['N'],[nr(i) for i in nume]));N=(MW|U|lam)&~ret;N=E(E(~N)<=.6)>.6 if 0 else N;l,_=label(N);c=np.bincount(l.ravel());c[0]=0;N=l==c.argmax();N|=Mk[ig[0]]|Mk[ig[1]];kl=next(k for k in ig if 'laterale' in nume[k]);rc={'s':1.5,'d':2.4}[sd];N|=(E(E(~N)<=rc)>rc)&(E(~Mk[kl])<3.5)&((o[2]+np.arange(n[2])*h>-6.2)[:,None,None]);phi=net(N,s1,i1);l,_=label(phi>0);c=np.bincount(l.ravel());c[0]=0;phi=np.where((l>0)&(c[l]<40/h**3),-.3,phi).astype(np.float32)
            for k in ig: a_=np.clip(net(Mk[k],.5,1),-3,3);phi=np.maximum(phi,a_)+np.maximum(.5-np.abs(phi-a_),0)**2/2 # corpii geniculati atarna sub talamus: netezirea lui i-ar taia, asa ca isi pastreaza marginea trasata
            say('bucati',[round(q*h**3,1) for q in c if q])
        else: N=MW|U if g!='hy' else U|vox('tractus-mammillothalamicus-'+sd)&MW|vox('columna-fornicis-'+sd)&MW;phi=net(N,s1,i1)
        if g=='th': # linia mediana: fanta dintre cele doua talamusuri si ventriculul III, asa cum se vad pe scanare; aderenta interthalamica se imparte in doua
            q=np.load(W+'out/fanta.npy',allow_pickle=True).item();fy,fz=np.nonzero(q['fan'].T);zz,yy=np.nonzero(q['fan']&(np.abs(q['xm'])<.5));w_=q['xm'][zz,yy];B_=np.c_[np.ones(len(zz)),q['o'][1]+yy*.2,q['o'][2]+zz*.2];k_=np.linalg.lstsq(B_,w_,rcond=None)[0];say('linia mediana x =',k_.round(3),'abatere',np.abs(B_@k_-w_).max().round(2))
            X1,Y1,Z1=[o[i]+(np.arange(n[i])+.5)*h for i in range(3)];XM=(k_[0]+k_[1]*Y1[None,:,None]+k_[2]*Z1[:,None,None]);phi=np.minimum(phi,((X1[None,None,:]-XM)*(1 if sd=='d' else -1)-.1).astype(np.float32))
            t3=pickle.load(open(W+'out/tras_ve.pkl','rb'))['ventriculus-tertius'];V3=umple(np.asarray(t3['v'],float),np.asarray(t3['f']),o,n,h);phi=gf(np.minimum(phi,-sdf(V3)-.05),.2/h)
        def lama(G): # lama medulara interna: foaie de aceeasi grosime pe granita dintre grupuri
            gr=lambda rx:np.max([G[k] for k,i in enumerate(nume) if re.search(rx,i)],0);Q=np.stack([gr('mediodors|reuniens|centralis-medialis'),gr('anteroventr'),gr('centromed|parafasc|centralis-lat'),gr('lateralis-dors|lateralis-post|limitans|pulvinar|ventralis|geniculat')])
            GL=Q.argmax(0);dg_=np.full(phi.shape,99.,np.float32)
            for a in range(4): m=GL==a;dg_[m]=E(m)[m]
            f=gf(np.clip(.56+h/2-dg_,-1.6,1),.6/h);l,_=label((f>0)&(phi>-1));c=np.bincount(l.ravel());c[0]=0;f[(l>0)&(c[l]<.05*c.max())]=-.1;du=np.maximum(E(~(GL==0)),E(~(GL==3)));ce=gf(np.clip(np.minimum(.85-du,2.5-E(~CL)),-2,1.2).astype(np.float32),.45/h);l,_=label((ce>0)&(phi>0));c=np.bincount(l.ravel());c[0]=0;ce[(l>0)&(l!=c.argmax())]=-.1;return [('lamina-medullaris-interna-thalami-'+sd,f),('nucleus-centralis-lateralis-thalami-'+sd,ce)]
        AL='d' if sd=='s' else 's'
        if g in VECINE:
            A2=pickle.load(open(W+f'out/ad_{AL}.pkl','rb'));wa=np.asarray(A2[w[:-1]+AL]['v'],float);wb=np.asarray(X_[w]['v'],float);ca,cb=(wa.min(0)+wa.max(0))/2,(wb.min(0)+wb.max(0))/2;k_=np.ptp(wb,axis=0)/np.ptp(wa,axis=0)*[-1,1,1];vA=lambda i:umple((np.asarray(A2[i+'-'+AL]['v'],float)-ca)*k_+cb,np.asarray(A2[i+'-'+AL]['f']),o,n,h)
        else: vA=None
        if g=='th': # nucleul central lateral: fasie in lama medulara interna, dupa partea stanga a segmentarii (pe dreapta a ramas doar capatul de jos)
            i_='nucleus-centralis-lateralis-thalami';CL=vox(i_+'-s') if sd=='s' else vA(i_);j=nume.index(i_+'-'+sd);nume.pop(j);Mk.pop(j);say('central lateral',round(CL.sum()*h**3),'mm3',[(round(float((p_[k_].min())),1),round(float(p_[k_].max()),1)) for p_,k_ in zip(([o[2]+np.arange(n[2])*h,o[1]+np.arange(n[1])*h,o[0]+np.arange(n[0])*h]),np.nonzero(CL))])
        Mk=vecine(nume,Mk,phi>0,g,sd,vox,vA)
        O_,G,_,_=parti(nume,Mk,phi,s2,i2,o,3 if g=='am' else 2,lama if g=='th' else None)
        if g=='th': # nucleul central lateral este o banda subtire: fata ei se ia din corpul inchis, nu din petice
            r=O_['nucleus-centralis-lateralis-thalami-'+sd];vi,fi=r['inch'];P_=vi[fi];c_=np.cross(P_[:,1]-P_[:,0],P_[:,2]-P_[:,0]);fi=fi[:,::-1] if np.einsum('ij,ij->i',P_[:,0]-vi.mean(0),c_).sum()<0 else fi
            for _ in range(3): vv=np.zeros_like(vi);cn=np.zeros(len(vi));[(np.add.at(vv,fi[:,a_],vi[fi[:,b_]]),np.add.at(cn,fi[:,a_],1)) for a_,b_ in((0,1),(1,2),(2,0))];vi=vi*.5+.5*vv/cn[:,None]
            P_=vi[fi];c_=np.cross(P_[:,1]-P_[:,0],P_[:,2]-P_[:,0]);n_=np.zeros_like(vi);[np.add.at(n_,fi[:,a_],c_) for a_ in range(3)];r.update(v=vi,f=fi,n=un(n_),d=np.full(len(vi),9.))
        if g=='th':
            d=-phi;m=gf(ret.astype(np.float32),2./h)/np.maximum(gf((ret|(E(ret|(phi>0))>0)&(np.abs(phi)<1.4)).astype(np.float32),2./h),.02);rt=np.minimum(np.minimum(d-.02,1.25-d),(m-.5)*5).astype(np.float32);
            if MG is not None: # foaie neteda: intinderea se ia de pe suprafata talamusului (unde nucleul din harta este la sub 1 mm), grosimea pana la fibre, ambele netezite in lungul foii
                sh=np.abs(phi)<.3;m=gf((sh&(E(~ret)<1.)).astype(np.float32),2./h)/np.maximum(gf(sh.astype(np.float32),2./h),.01);B=(d>-.3)&(d<2.8);gT=np.where(ZG,np.clip(d+sdf(MG['IN'])+.12,.6,2.),1.25);gT=gf(np.where(B,gT,0).astype(np.float32),1.4/h)/np.maximum(gf(B.astype(np.float32),1.4/h),.01);rt=np.minimum(np.minimum(d-.02,gT-d),(m-.5)*3.5).astype(np.float32);ZIm=ZG&(MG['N']==nr('zona-incerta-'+sd));rt=np.minimum(rt,E(~ZIm)-.1).astype(np.float32) if ZIm.any() else rt # foaia se opreste la zona incerta
            rt=gf(rt,.35/h)+.05;l,_=label(rt>0);c=np.bincount(l.ravel());c[0]=0;rt[(l>0)&(l!=c.argmax())]=-.1;r=intreg(rt,o,1);O_['nucleus-reticularis-thalami-'+sd]=r;say('reticular',round(r['vol']))
            phi=gf(np.maximum(phi,rt),.5/h)
        O_[w]=intreg(phi,o);OUT.update(O_);say(g,'fete',sum(len(r['f']) for r in O_.values()),'volum',round(N.sum()*h**3),round(O_[w]['vol']))
    pickle.dump(OUT,open(PF,'wb'));say('gata',len(OUT))
