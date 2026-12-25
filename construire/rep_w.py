# Suprafetele regiunilor din masa de substanta alba (dupa alb_reg.py) -> out/rep_w.pkl, structuri noi in grupul wm
import sys;sys.path.insert(0,'/home/user/w/scripts')
from rep_n import *
from ex_cx import split,adj
from scipy.spatial import cKDTree
from alb_reg import REG,DIM
import fast_simplification as fs
Oz=np.array([-72.,-107.5,-69.])
NUME={ # cheie: (romana, latina, culoare, nota)
'calos':('Corp calos','Corpus callosum','#f0bd4a','Cea mai mare comisură: leagă cele două emisfere. Aici apare partea ei din masa albă, până la unghiul ventriculului lateral.'),
'fminor':('Forceps minor','Forceps minor','#f2d88c','Fibrele genunchiului corpului calos, care se deschid spre cei doi lobi frontali.'),
'fmajor':('Forceps major','Forceps major','#e2933a','Fibrele spleniului corpului calos, care se curbează spre cei doi lobi occipitali.'),
'tapet':('Tapetum','Tapetum','#c07f45','Fibre ale corpului calos care formează peretele lateral al ventriculului, la atrium și la cornul temporal.'),
'ci_ant':('Capsula internă: brațul anterior','Capsula interna, crus anterius','#7db4ea','Se află între nucleul caudat și nucleul lentiform. Conține radiația talamică anterioară și fibre frontopontine.'),
'ci_genu':('Capsula internă: genunchiul','Capsula interna, genu','#2f62c0','Unghiul capsulei, la vârful globului palid. Pe aici trece tractul corticonuclear.'),
'ci_post':('Capsula internă: brațul posterior','Capsula interna, crus posterius','#4a8fe0','Se află între talamus și nucleul lentiform. Conține tractul corticospinal și radiația talamică superioară, de aceea un infarct mic poate da hemiplegie.'),
'ci_retro':('Capsula internă: partea retrolenticulară','Capsula interna, pars retrolentiformis','#86cfe6','Partea din spatele nucleului lentiform. Pe aici pleacă radiația optică; partea sublenticulară conține radiația acustică.'),
'cext':('Capsula externă','Capsula externa','#ea8fb2','Lamă subțire între putamen și claustru.'),
'cextr':('Capsula extremă','Capsula extrema','#bb5c96','Lamă subțire între claustru și scoarța insulei.'),
'cr_ant':('Coroana radiată anterioară','Corona radiata anterior','#a6d3cd','Evantaiul fibrelor de proiecție de deasupra capsulei interne, spre lobul frontal.'),
'cr_sup':('Coroana radiată superioară','Corona radiata superior','#5fb0a6','Partea mijlocie a evantaiului de fibre: conține fibrele motorii și senzitive ale girusurilor pre- și postcentral.'),
'cr_post':('Coroana radiată posterioară','Corona radiata posterior','#3f8583','Fibrele de proiecție spre lobul parietal și cel occipital.'),
'cing':('Cingulum','Cingulum','#a4cf5e','Fascicul de asociație din girusul cingular, parte a sistemului limbic.'),
'fls':('Fasciculul longitudinal superior și arcuat','Fasciculus longitudinalis superior et arcuatus','#6da848','Leagă lobul frontal de cel parietal și de cel temporal. Lezarea fasciculului arcuat este asociată cu afazia de conducere.'),
'uncin':('Fasciculul uncinat','Fasciculus uncinatus','#d3dd6c','Leagă polul temporal de cortexul orbitofrontal, trecând prin baza insulei.'),
'sagital':('Stratul sagital','Stratum sagittale','#4c8a5a','Lamă pe peretele lateral al ventriculului: radiația optică împreună cu fasciculele longitudinal inferior și fronto-occipital inferior.'),
'semioval':('Centrul semioval','Centrum semiovale','#c9bfe6','Masa albă de deasupra ventriculilor, unde se întretaie fibre de proiecție, de asociație și comisurale.'),
'sfr':('Substanța albă a lobului frontal','Substantia alba lobi frontalis','#ecdfc8','Substanța albă de sub girusurile frontale, bogată în fibre scurte de asociație (fibrele în U).'),
'spa':('Substanța albă a lobului parietal','Substantia alba lobi parietalis','#d9d3cf','Substanța albă de sub girusurile parietale, bogată în fibre scurte de asociație (fibrele în U).'),
'ste':('Substanța albă a lobului temporal','Substantia alba lobi temporalis','#dfd6b2','Substanța albă de sub girusurile temporale, bogată în fibre scurte de asociație (fibrele în U).'),
'soc':('Substanța albă a lobului occipital','Substantia alba lobi occipitalis','#e3c8b8','Substanța albă de sub girusurile occipitale, bogată în fibre scurte de asociație (fibrele în U).'),
'sins':('Substanța albă a insulei','Substantia alba insulae','#e6d2a8','Substanța albă de sub scoarța insulei și a operculelor.'),
'sbaz':('Substanța albă bazală','Substantia alba basalis','#cbb89c','Substanța albă de lângă linia mediană: septul, stâlpii fornixului și laminele medulare ale nucleului lentiform.')}
SUP=['sfr','spa','ste','soc','sins','sbaz']
def solid(a):
    k,sd=a;U=G_L==REG.index(k)+1;U&=(Xi<=144) if sd=='l' else (Xi>144);n=U.sum();i=np.argwhere(U);lo=np.maximum(i.min(0)-6,0);hi=i.max(0)+7;U=U[tuple(slice(p,q) for p,q in zip(lo,hi))]
    U=np.pad(U,4);r=plasa(U,Oz+(lo[::-1]-4)*.5,.5,.55 if k in('cext','cextr','tapet') else .75,.5,ntri=int(np.clip(n/8*1.1,2500,9000)));v=ap(T,r['v']);nn=unit(np.asarray(r['n'])@np.linalg.inv(T[:3,:3]));return k,sd,dict(v=v,f=r['f'],n=nn,vol=n/8)
def coaja(sd):
    r=[r for r in pickle.load(open(W+'out/b_bs.pkl','rb')) if r['key']=='wm' and r['side']==sd][0];v0=r['v'].astype(np.float32);v,f=fs.simplify(v0,r['f'].astype(np.int32),target_count=96000,agg=4);i=cKDTree(v0).query(v)[1];n=np.asarray(r['n'],float)[i];ao=np.asarray(r['ao'],float)[i];f=np.asarray(f,np.int64)
    p=(ap(Ti,v-n*.5)-Oz)/.5;S=np.stack([map_coordinates(gaussian_filter((G_L==REG.index(k)+1).astype(np.float32),2.),p.T[::-1],order=1) for k in SUP]+[sum(map_coordinates(gaussian_filter((G_L==REG.index(k)+1).astype(np.float32),2.),p.T[::-1],order=1) for k in REG[:18])],1);a=adj(len(v),f);M=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1))@a
    S=S+1e-4
    for _ in range(12): S=.4*S+.6*(M@S)
    # punctele din afara hartii iau lobul celui mai apropiat punct clar
    S=S.astype(np.float32);bun=S[:,:-1].max(1)>.05;q=cKDTree(v[bun]).query(v[~bun])[1];z=S.max(1)<.01;S[z]=S[bun][cKDTree(v[bun]).query(v[z])[1]] if z.any() else S[z]
    V2,F2,L2=split(np.asarray(v,float),f,np.c_[n,ao],S,S.argmax(1));o=[]
    for j,k in enumerate(SUP):
        u,ix=np.unique(F2[L2==j],return_inverse=True);o.append((k,sd,dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]),ao=np.clip(V2[u,6],.05,1),vol=((G_L==REG.index(k)+1)&((Xi<=144) if sd=='l' else (Xi>144))).sum()/8)))
    return o
if __name__=='__main__':
    G_L=np.load(W+'out/alb_reg.npz')['L'];Xi=np.broadcast_to(np.arange(DIM[2]),DIM)
    with mp.Pool(4) as P: A=P.map(solid,[(k,s) for k in REG if k not in SUP for s in 'lr'],chunksize=1);B=[x for o in P.map(coaja,'lr') for x in o]
    D={(k,s):m for k,s,m in A+B};noi=[]
    for k in REG:
        ro,la,c,nota=NUME[k]
        for s in 'lr':
            m=D[k,s];noi.append({**dict(src='E',key='alb_'+k,side=s,ro=ro+' (masa albă)',la=la+' (massa alba)',g='wm',fid='S',c=c,nota=nota,fis='alba-regiuni',ao=None),**m});print(k,s,len(m['f']),round(m['vol']))
    pickle.dump({'noi':noi},open(W+'out/rep_w.pkl','wb'))
