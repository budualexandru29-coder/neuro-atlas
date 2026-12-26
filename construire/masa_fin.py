# Regiunile masei albe, a doua trecere peste out/masa0.npz (masa.py): substanta alba a insulei tine numai de insula; cea bazala, numai de prozencefalul bazal; punctele cu semnal de scoarta sau de nucleu
# trec la structura cenusie vecina; bucatile legate printr-un fir subtire trec la vecini; hotarul dintre capsula externa si vecinii ei nu mai are puncte razlete.
# -> out/masa.npz (L) si out/masa_gri.npz (nou: eticheta care nu este substanta alba)
import sys,os,json,time;sys.path.insert(0,'/home/user/w/scripts');t0=time.time()
import numpy as np,edt as edt_
from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as DT,binary_dilation as dil
from ventr_alb import aseaza
W='/home/user/w/';S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];NR={i:k for k,i in enumerate(ID)};G=np.array(['']+[s['g'] for s in S]);SD=np.array(['']+[s['s'] for s in S])
if not os.path.exists(W+'out/masa0.npz'): import shutil;shutil.copy(W+'out/masa.npz',W+'out/masa0.npz')
M0=np.load(W+'out/masa0.npz')['L'];L=M0.copy();T=np.load(os.environ.get('HARTA','/tmp/tr/L3.npy'));g=np.load(W+'ex/g5.npy').astype(np.float32);O=np.array([-72,-107.5,-69]);n=L.shape;x=(O[0]+.5*np.arange(n[2]))[None,None];y=(O[1]+.5*np.arange(n[1]))[None,:,None];z=(O[2]+.5*np.arange(n[0]))[:,None,None]
E=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=4)*.5;X26=np.ones((3,3,3));KA='-massa-alba-';nou=np.zeros(n,np.uint16);g1=gf(g,.8)
def catre(m,C,val): # fiecare punct din m trece la cea mai apropiata eticheta din C
    if not m.any(): return np.zeros(0,int)
    w=np.nonzero(m);b=tuple(slice(max(0,a.min()-24),a.max()+25) for a in w);s=np.isin(val[b],C)&~m[b]
    if not s.any(): return val[m]
    ii=DT(~s,return_distances=False,return_indices=True);return val[b][tuple(ii)][m[b]]
for sd,sx in(('s',-1),('d',1)):
    k=lambda a:NR[a+KA+sd];reg=[i for i in range(1,len(ID)) if ID[i].endswith(KA+sd)];ins,baz,ext,exm=k('substantia-alba-insulae'),k('substantia-alba-basalis'),k('capsula-externa'),k('capsula-extrema');AX=abs(x)
    d=E(~np.isin(T,np.flatnonzero((G=='cxi')&(SD==sd))));d=gf(np.minimum(d,20.),2)
    med=(AX<27.5)&(y>-18)&(y<7)&(z<-3)&(z>-28);am_=np.flatnonzero(np.isin(G,['am','hp'])&(SD==sd));m=(L==ins)&med&(z<-12.5);nou[m]=catre(m,am_,T);L[m]=0;m=(L==ins)&med;L[m]=baz;print(sd,'insula -> bazala',m.sum()/8)
    m=(L==ins)&(d>6.3);L[m]=catre(m,[r for r in reg if r not in(ins,baz,ext,exm)],L);print(sd,'insula, departe',m.sum()/8,[(ID[a][:30],round(c/8)) for a,c in zip(*np.unique(L[m],return_counts=True)) if c>80])
    # radacina lobului temporal, sub santul circular inferior: fasciculul uncinat (dupa cealalta emisfera, oglindita) sau lobul temporal, nu insula
    ALT={'s':'d','d':'s'}[sd];ix_=np.round((-(O[0]+.5*np.arange(n[2]))-O[0])*2).astype(int);og=(ix_>=0)&(ix_<n[2]);UO=np.zeros(n,bool);UO[:,:,og]=(M0==NR['fasciculus-uncinatus'+KA+ALT])[:,:,ix_[og]];UO=E(~UO)<=1.;un_=k('fasciculus-uncinatus');zs=np.interp(y,[-32,-22,-14,-8,0,6,12],[-5,-7,-8,-8.5,-9,-11,-15])
    m=(L==ins)&(z<zs)&(y<12);u=m&UO&(y>-9);L[u]=un_;L[m&~u]=k('substantia-alba-lobi-temporalis');print(sd,'insula sub sant -> uncinat',u.sum()/8,'temporal',(m&~u).sum()/8)
    # in jurul pulvinarului: partea retrolentiforma, nu lobii; foitele de un voxel tin de vecinul cenusiu, de fornix sau de lichid
    pv=np.flatnonzero((G=='th')&(SD==sd));lobi=[r for r in reg if 'lobi' in ID[r]];m=np.isin(L,lobi)&(E(~np.isin(T,pv))<5)&(y>-41)&(y<-20)&(z>-9)&(z<17)&(AX<31);gr=E(~(E(m)>.8))<=1.;t=m&gr&(AX>18);L[t]=k('capsula-interna-pars-retrolentiformis');t2=m&~t&(E(~np.isin(T,pv))<2.6);nou[t2]=catre(t2,np.r_[pv,NR['fornix'],[i for i in range(1,len(ID)) if ID[i].startswith(('ventriculus-lateralis-'+sd,'plexus-choroideus-ventriculi-lateralis-'+sd,'crus-fornicis','fimbria')) and i not in reg]].astype(int),T);print(sd,'langa pulvinar',t.sum()/8,t2.sum()/8)
    # capsula extrema numai langa claustru
    m=(L==exm)&(E(~np.isin(T,[NR['claustrum-'+sd],NR['putamen-'+sd]]))>4.5);c_=m&(g1>140);nou[c_]=catre(c_,np.flatnonzero((G=='cxi')&(SD==sd)),T);L[m&~c_]=ins;print(sd,'capsula extrema departe',m.sum()/8,c_.sum()/8)
    # fragmentul lobului temporal de sub peduncul
    m=(L==k('substantia-alba-lobi-temporalis'))&(AX<25)&(y>-30)&(y<-8)&(z>-14)&(z<4);L[m]=k('capsula-interna-pars-retrolentiformis');print(sd,'temporal sub peduncul',m.sum()/8)
    # bazala: mezencefal in spate, fornix si lichid sus
    B=L==baz;m=B&((y<-15)&(z<2)|(y<-9.5)&(z<-10)&(AX<13));nou[m]=np.where(g1[m]>70,NR['mesencephalon'],65535);print(sd,'bazala -> mezencefal',m.sum()/8)
    m=B&(nou==0)&(z>8.5)&(y<0);t=m&(g1<78);nou[t]=65535;t=m&~t;nou[t]=catre(t,np.r_[NR['fornix'],NR['commissura-fornicis'],np.flatnonzero(G=='th')],T);print(sd,'bazala sub fornix',m.sum()/8)
    m=(T==NR['mesencephalon'])&(sx*x>14.5)&(y>-15)&(z<-11);nou[m]=catre(m,am_,T);print(sd,'mezencefal in uncus',m.sum()/8)
    m=(L==baz)&(nou==0)&(y<-5)&(AX>22)&(z<-4);L[m]=k('capsula-interna-pars-retrolentiformis');print(sd,'bazala sublentiforma -> capsula interna',m.sum()/8)
    # puncte cenusii
    cen=np.flatnonzero(np.isin(G,['am','hp','hy','th','bn','cxi','bg'])|np.array([i.startswith(('nuclei-sept','nucleus-accumbens','area-subcallosa','septum','nucleus-interstitialis')) for i in ID]));cen=cen[[SD[c] in('',sd,'m') and not ID[c].startswith(('ventric','globus','putamen','nucleus-caud')) for c in cen]]
    m=(np.isin(L,[baz,ins,k('fasciculus-uncinatus'),k('stratum-sagittale')])|(L==ext)&(z<-9))&(nou==0)&(g1>np.where(L==k('fasciculus-uncinatus'),168,150));q=E(~(E(m)>.6))<=.75;m&=q;l,c=label(m);s=np.bincount(l.ravel());s[0]=0;m=(s>56)[l];dc=E(~np.isin(T,cen));m&=dc<4;nou[m]=catre(m,cen,T);print(sd,'alb cu semnal cenusiu',m.sum()/8,[(ID[a],round(c/8)) for a,c in sorted(zip(*np.unique(nou[m],return_counts=True)),key=lambda t:-t[1])][:9])
    m=(L==baz)&(nou==0)&(AX<3.6)&(y>-8)&(g1>115)&(z>-14);nou[m]=catre(m,np.r_[cen,NR['septum-pellucidum'],np.flatnonzero([i.startswith('columna-fornicis') for i in ID])],T);print(sd,'bazala, linia mediana',m.sum()/8)
    L[nou>0]=0
    # puncte razlete la capsula externa, extrema, insula, bazala: majoritatea din jur
    zn=np.isin(L,[ext,exm,ins,baz])&(z<-3);best=np.zeros(n,np.float32);A=L.copy()
    for r in(ext,exm,ins,baz,k('fasciculus-uncinatus'),k('stratum-sagittale'),k('capsula-interna-pars-retrolentiformis')): f=gf((L==r).astype(np.float32),1.4 if r not in(ext,exm) else 1.1);t=(f>best)&zn;A[t]=r;best[t]=f[t]
    print(sd,'netezit',(A!=L).sum()/8);L=A
    L=aseaza(L,T,sd,NR,ID,G,E,catre,O,nou>0)
    # bucati ale lobilor ramase izolate in adanc, intre corpul calos si coroana radiata
    for r in [r for r in reg if 'lobi' in ID[r]]:
        l,c=label(E(L==r)>.6);w=np.bincount(l.ravel());w[0]=0
        for j in np.flatnonzero((w>1600)&(w<.2*w.max())):
            q=np.argwhere(l==j).mean(0)[::-1]*.5+O
            if abs(q[0])<26 and q[2]<45: m=(E(l!=j)<=.61)&(L==r);L[m]=catre(m,[i for i in reg if 'lobi' not in ID[i] and i not in(ins,ext,exm,baz)],L);print(sd,'izolat',ID[r],q.round(),m.sum()/8,[(ID[a_][:26],round(c_/8)) for a_,c_ in zip(*np.unique(L[m],return_counts=True))])
    # bucati legate printr-un gat subtire
    for r in reg:
        if 'lobi' in ID[r] or r in(ext,exm,ins,k('fasciculus-uncinatus'),k('tapetum')): continue
        w=np.nonzero(L==r);b=tuple(slice(max(0,a.min()-3),a.max()+4) for a in w);m=L[b]==r;l,c=label(E(m)>.55);s=np.bincount(l.ravel());s[0]=0;ii=DT(l==0,return_distances=False,return_indices=True);v=np.where(m,l[tuple(ii)],0);s=np.bincount(v.ravel());s[0]=0;mic=m&(s[v]<max(.06*s.max(),24 if s.max()>4000 else 0));mic&=v>0;mic&=(s[v]<120)|(r!=baz)
        # crestele subtiri de pe margine raman; se muta numai bucatile de peste 5 mm3
        l,c=label(mic,X26);s=np.bincount(l.ravel());s[0]=0;mic=(s>40)[l]
        if mic.any() and r==k('corpus-callosum'): # langa linia mediana: partea mediana a corpului calos, fornixul sau lichidul
            F=np.zeros(n,bool);F[b]=mic;t=F&(g1<78);nou[t]=65535;t=F&~t;nou[t]=catre(t,[c for c in range(1,len(ID)) if ID[c].startswith(('corpus-callosum-','fornix','commissura-fornicis','cingulum'+KA+sd,'corona-radiata-anterior'+KA+sd)) and KA+'d' not in ID[c].replace(KA+sd,'') and KA+'s' not in ID[c].replace(KA+sd,'') and ID[c]!=ID[r]],T);L[F]=0;print('    calos',mic.sum()/8,[(ID[a],round(q/8)) for a,q in zip(*np.unique(nou[F],return_counts=True)) if a<65535])
        elif mic.any() and r==baz: F=np.zeros(n,bool);F[b]=mic;nou[F]=catre(F,np.r_[cen,NR['septum-pellucidum'],np.flatnonzero([i.startswith('columna-fornicis') for i in ID])],T);L[F]=0;print('    bazala, rest',mic.sum()/8,[(ID[a],round(q/8)) for a,q in zip(*np.unique(nou[F],return_counts=True)) if q>40])
        elif mic.any(): F=np.zeros(n,bool);F[b]=mic;L[F]=catre(F,[q for q in reg if q not in(r,ext,exm)],L);print('   ',ID[r][:-13],'mutat',mic.sum()/8,[(int(s[a]/8),((np.argwhere(l==a).mean(0)+[c_.start for c_ in b])[::-1]*.5+O).round(0).astype(int).tolist()) for a in np.argsort(-s)[:4] if s[a]>40])
np.savez_compressed(W+'out/masa.npz',L=L);np.savez_compressed(W+'out/masa_gri.npz',nou=nou,vechi=np.where(nou>0,np.where(M0>0,M0,T),0));print('schimbat mm3',(L!=M0).sum()/8,round(time.time()-t0))
