import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import json,gzip,unicodedata,colorsys,hashlib
OUT='/home/user/w/site/';os.makedirs(OUT+'data',exist_ok=True)
R=[]
vaz=set() # sursele noi (creierul ex vivo) au prioritate fata de cele vechi pentru aceeasi structura
for p in('cortex','bs','ex','cbl2','allen','hip','sub','cbl','tracts','cord','z','tal'):
    if not os.path.exists(W+f'out/b_{p}.pkl'): continue
    q=[r for r in pickle.load(open(W+f'out/b_{p}.pkl','rb')) if (r['la'],r['side']) not in vaz]
    if p in('cortex','bs','ex','cbl2','hip'): vaz|={(r['la'],r['side']) for r in q}
    R+=q
# corecturile de geometrie (rep_*.py) inlocuiesc suprafata, nu si identitatea structurii
import glob
for p in sorted(glob.glob(W+'out/rep_*.pkl')):
    q=pickle.load(open(p,'rb'));ex=q.pop('noi',[]);K={(r['la'].replace(')',''),r['side']):r for r in R}
    for (la,sd),m in q.items():
        r=K.get((la.replace(')',''),sd))
        if r is None: print('necunoscut',p,la,sd);continue
        if m is None: R.remove(r);continue
        if 'lines' in m: r.update(lines=m['lines'],cnt=m['cnt'])
        else:
            for k in('v','f','n','ao'): r[k]=m.get(k)
        r.update({k:m[k] for k in('fid','vol','lim','dist','src','fis','nota') if k in m})
        if m.get('vol'): r['va']=1 # volumul formei din atlas, nu cel din sursa
    R+=ex # structurile noi raman la sfarsit, ca etichetele din sectiuni sa-si pastreze numerele
for r in R: # nume corectate dupa Terminologia Anatomica
    for (la,sd),(ro,l2) in {('Radix anterior nervi cutanei femoris',None):('Rădăcina anterioară a nervului cutanat posterior al coapsei','Radix anterior nervi cutanei posterioris femoris'),('Nuclei sensorii nervi trigemini',None):('Nucleii senzitivi ai trigemenului: mezencefalic, principal și spinal (V)','Nuclei sensorii nervi trigemini'),('Tractus dentatorubrothalamicus decussatus sinister',None):('Tract dentorubrotalamic încrucișat, dreapta spre stânga','Tractus dentatorubrothalamicus decussatus sinister'),('Tractus dentatorubrothalamicus decussatus dexter',None):('Tract dentorubrotalamic încrucișat, stânga spre dreapta','Tractus dentatorubrothalamicus decussatus dexter')}.items():
        if r['la']==la: r.update(ro=ro,la=l2)
for r in R: # reliefurile trunchiului: culori care se deosebesc intre ele cand sunt cerute separat
    if r['g']=='bs' and r['la'] in ('Oliva','Pyramis medullae oblongatae','Basis pedunculi'): r['c']={'O':'#d9a441','P':'#c4574e','B':'#9a7fb8'}[r['la'][0]]
ORD=['cxf','cxp','cxt','cxo','cxi','cxl'];R.sort(key=lambda r:0) # ordinea din fisiere se pastreaza
FILE={**{g:'cortex' for g in('cxf','cxp','cxt','cxo','cxi','cxl')},**{g:'nuclei' for g in('bg','am','hp','th','di','hy','bn')},**{g:'cai' for g in('wa','wp','wc','wk')},'bs':'trunchi','cn':'trunchi','cbl':'cerebel','cbn':'cerebel','ve':'ventriculi','wm':'alba','me':'meninge','nc':'nervi-cranieni','ms':'maduva','mg':'maduva','mw':'maduva','pr':'nervi-spinali','pc':'nervi-spinali','pb':'nervi-spinali','pi':'nervi-spinali','pl':'nervi-spinali','ps':'nervi-spinali','sy':'nervi-spinali','ar':'vase','vn':'vase','ey':'simt','er':'simt','sk':'schelet','sv':'schelet','so':'schelet','tg':'corp'}
LOBC={'I_IV':'#c9605a','V':'#e0a05a','VI':'#e6cf74','CrusI':'#86b56c','CrusII':'#6fbcb4','VIIb':'#6c8fc9','VIIIa':'#9a78c0','VIIIb':'#d482b4','IX':'#b9cf9c','X':'#e8dccb'} # lobulii cerebelului: vecinii se deosebesc clar
BASE={'cxf':(12,.52,.70),'cxp':(208,.38,.68),'cxt':(96,.28,.63),'cxo':(276,.30,.70),'cxi':(44,.62,.62),'cxl':(330,.38,.68),'bg':(262,.42,.64),'am':(350,.52,.62),'hp':(150,.34,.58),'th':(190,.5,.58),'di':(28,.62,.6),'hy':(18,.66,.6),'bn':(300,.38,.56),'wa':(48,.55,.66),'wp':(200,.6,.62),'wc':(338,.5,.68),'wk':(110,.42,.6),'wm':(40,.42,.80),'bs':(26,.36,.70),'cn':(4,.72,.6),'cbl':(18,.42,.62),'cbn':(320,.5,.55),'ve':(196,.62,.62),'me':(36,.22,.78),'nc':(50,.86,.62),'ms':(34,.38,.74),'mg':(338,.34,.58),'mw':(200,.55,.6),'pr':(46,.8,.64),'pc':(44,.8,.62),'pb':(50,.85,.6),'pi':(54,.7,.62),'pl':(44,.85,.6),'ps':(40,.85,.58),'sy':(24,.8,.62),'ar':(2,.72,.54),'vn':(218,.55,.55),'ey':(200,.25,.78),'er':(30,.35,.7),'sk':(42,.26,.80),'sv':(42,.26,.78),'so':(42,.24,.78),'tg':(22,.38,.72)}
SPREAD={'th':170,'mw':150,'cn':60,'bg':70,'am':60,'hp':110,'di':60,'hy':130,'bn':90,'wp':130,'wa':60,'wc':50,'wk':90,'cbl':46,'nc':24,'ms':0,'ar':14,'vn':24,'pc':20,'pb':22,'ps':20,'pl':14,'cbn':50,'ey':80,'er':40,'bs':24}
RAMP={k:i for i,k in enumerate(['C','T','L','S'])}
def slug(s):
    s=unicodedata.normalize('NFD',s);s=''.join(c for c in s if unicodedata.category(c)!='Mn').lower()
    return re.sub(r'[^a-z0-9]+','-',s).strip('-')
HYC={'U21':'#dba645','U45':'#c4862f','U47':'#c65c41','U19':'#d98f7d','U53':'#e3bd95','U31':'#cbb79d','U23':'#b39b7d','U29':'#3f8a83','U27':'#62a18b','U37':'#9bbf9c','U25':'#ab8593','U49':'#8a5c7b','U51':'#6d87ad','U9':'#94a9cc','HYc':'#de9472','TH':'#6fa9cf',
 # talamusul: o familie de culori pentru fiecare grup de nuclei
 'AV':'#d8a94a','MDm':'#c9788f','MDl':'#d99aa8','MV(Re)':'#b0647c','VA':'#5f86b8','VAmc':'#4f72a0','VLa':'#7a9fcb','VLp':'#93b4d8','VPL':'#4f9c8f','L37':'#7dbcab','LD':'#a58cc4','LP':'#8f79b5','PuA':'#7b6aa8','PuM':'#9c86c9','PuL':'#b3a0d6','PuI':'#6d5c98','L-Sg':'#8a8f9f','LGN':'#d98a55','MGN':'#c46f4a','CM':'#b9b36a','Pf':'#a39c52','CeM':'#cfc98a','CL':'#8f8a4c',
 # hipocampul: cornul lui Ammon in albastru-verde, girusul dintat auriu, complexul subicular roz
 'HP':'#6fbf95','237,238':'#5f93c4','239,240':'#58a6a6','241,242':'#8fc0a0','243,244':'#d9a441','235,236':'#c9788f','233,234':'#dba0ae','203':'#b0647c','212':'#e8dcc0','211':'#8f79b5','226':'#8a9bb0',
 # amigdala: grupul bazolateral roz, cel centromedial auriu, cel cortical violet
 'AM':'#cc6687','7001':'#d0607f','7003':'#dc8aa0','7008':'#b64c72','7015':'#e8adb9','7005':'#d9a441','7006':'#c08a35','7007':'#9a7cc4','7009':'#7f67ab','7010':'#b7a0d8'} # o familie de culori pe regiune: anterior calde, tuberal verzi, lateral mov, posterior albastre
def col(r,i,n):
    if r['g'] in('hy','th','hp','am') and r['key'] in HYC: return HYC[r['key']]
    if r['g']=='mw': # conventia didactica: senzorial (ascendent) albastru, motor (descendent) rosu, in nuante apropiate
        sen=re.search('gracilis|cuneatus|spinocerebell|lemniscus|spinoolivaris|posterolateralis',r['la'],re.I);h,s,l=((205,.72,.52) if sen else (355,.76,.5));h+=[-5,0,5][i%3];l+=[-.05,0,.05][i//3%3]
        c=colorsys.hls_to_rgb((h%360)/360,l,s);return '#%02x%02x%02x'%tuple(round(x*255) for x in c)
    h,s,l=BASE[r['g']]
    if r['g'].startswith('cx'):
        k=int(hashlib.md5(r['key'].encode()).hexdigest(),16);h+=k%17-8;l+=((k>>8)%9-4)/100
        if r['key'].startswith(('S_','Lat_Fis')): l-=.17;s*=.8
    elif r['g']=='ms':
        h={'C':28,'T':44,'L':14,'S':352}[r['key'][0]];l=.66 if int(r['key'][1:])%2 else .78;s=.5
    else:
        w=SPREAD.get(r['g'],0);t=((i*0.618034)%1)-.5;h+=t*w;l+=((i%3)-1)*.045
    c=colorsys.hls_to_rgb((h%360)/360,min(max(l,.2),.92),s);return '#%02x%02x%02x'%tuple(round(x*255) for x in c)
zz_=lambda a:((a<<1)^(a>>63)).astype(np.uint64)
def split(a,b):
    a=np.asarray(a,dtype='<u%d'%b).ravel();return a.view(np.uint8).reshape(-1,b).T.tobytes()
def morton(q):
    q=(q.astype(np.uint64)>>np.uint64(6));k=np.zeros(len(q),np.uint64)
    for b in range(10):
        for c in range(3): k|=((q[:,c]>>np.uint64(b))&np.uint64(1))<<np.uint64(3*b+c)
    return np.argsort(k,kind='stable')
def quant(v):
    # toate piesele stau pe aceeasi retea de 0,003 mm (sau un multiplu, la cele lungi): varfurile de pe marginea comuna a doua piese vecine raman identice, altfel intre ele se vad fire de lumina
    lo=v.min(0);e=np.maximum(v.max(0)-lo,1e-3);h=.003
    while np.ptp(np.round(v/h),axis=0).max()>65535: h*=2
    g=np.round(v/h).astype(np.int64);L=g.min(0);return g-L,lo,e,[int(a) for a in L],h
bufs={};S=[];ids={}
keyidx={}
for r in R:
    if r['la'].count('(')>r['la'].count(')'): r['la']+=')'
for r in R: keyidx.setdefault(r['g'],{}).setdefault(r['key'],len(keyidx[r['g']]))
SIDE={'l':'s','r':'d','m':'','v':'v'}
def inchide(r): # capetele deschise ale nervilor, chiasmei, hipofizei si nucleilor mici primesc un capac, ca piesa scoasa sa fie plina
    v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);_,iv=np.unique(np.round(v,3),axis=0,return_inverse=True);iv=iv.ravel();g=iv[f];ok=(g[:,0]!=g[:,1])&(g[:,1]!=g[:,2])&(g[:,0]!=g[:,2]);f0=f[ok];E=np.r_[f0[:,[0,1]],f0[:,[1,2]],f0[:,[2,0]]];W_=np.sort(iv[E],1);k=W_[:,0]*(iv.max()+1)+W_[:,1];_,j,c=np.unique(k,return_inverse=True,return_counts=True);E=E[c[j]==1]
    if len(E)<3: return
    urm={};[urm.setdefault(int(iv[a]),[]).append((int(a),int(b))) for a,b in E];V,F,N,A=[v],[f],[r['n']],[r.get('ao')];n=len(v)
    while urm:
        s=next(iter(urm));L=[];x=s
        while x in urm:
            a,b=urm[x].pop()
            if not urm[x]: del urm[x]
            L.append((a,b));x=int(iv[b])
            if x==s: break
        if x!=s or len(L)<3: continue
        L=np.array(L);P=np.r_[v[L[:,0]],v[L[:,0]].mean(0)[None]];m=len(L);T_=np.c_[np.roll(np.arange(m),-1),np.arange(m),np.full(m,m)];c=np.cross(P[T_[:,1]]-P[T_[:,0]],P[T_[:,2]]-P[T_[:,0]]).sum(0);V.append(P);F.append(T_+n);N.append(np.repeat((c/max(np.linalg.norm(c),1e-9))[None],m+1,0));n+=m+1
        if A[0] is not None: q=np.asarray(r['ao'],float)[L[:,0]];A.append(np.r_[q,q.mean()])
    if len(V)>1:
        r['v']=np.concatenate(V);r['f']=np.concatenate(F)
        if r['n'] is not None: r['n']=np.concatenate(N)
        if A[0] is not None: r['ao']=np.concatenate(A)
        print('capace',r['la'],r['side'],len(V)-1)
def aschii(R): # bucatelele desprinse (sub 12 mm2 si sub 4% din piesa) trec la vecinul cu care au cel mai mult hotar, ca sa nu ramana pete de alta culoare
    from scipy.sparse.csgraph import connected_components as cc
    import scipy.sparse as sp
    FAM=[('cxf','cxp','cxt','cxo','cxi','cxl')];mut=0
    for fam in FAM:
        L=[r for r in R if r['g'] in fam and 'lines' not in r and r.get('n') is not None]
        for sd in sorted({r['side'] for r in L}):
            Q=[r for r in L if r['side']==sd];V=np.concatenate([np.asarray(r['v'],float) for r in Q]);nr=[len(r['v']) for r in Q];of=np.r_[0,np.cumsum(nr)];u,iv=np.unique(np.round(V,2),axis=0,return_inverse=True);iv=iv.ravel()
            F=[np.asarray(r['f'],np.int64) for r in Q];G=np.concatenate([iv[f+o] for f,o in zip(F,of)]);P=np.repeat(np.arange(len(Q)),[len(f) for f in F]);t=u[G];ar=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2
            e=np.sort(np.r_[G[:,[0,1]],G[:,[1,2]],G[:,[2,0]]],1);fi=np.tile(np.arange(len(G)),3);k=e[:,0]*len(u)+e[:,1];o=np.argsort(k,kind='stable');k,fi=k[o],fi[o];s_=np.flatnonzero(k[1:]==k[:-1]);a,b=fi[s_],fi[s_+1];le=np.linalg.norm(u[k[s_]//len(u)]-u[k[s_]%len(u)],axis=1);w=P[a]==P[b]
            C=cc(sp.coo_matrix((np.ones(w.sum()),(a[w],b[w])),(len(G),)*2),directed=False)[1];A=np.bincount(C,ar);cp=np.zeros(len(A),int);cp[C]=P;tot=np.bincount(P,ar);mic=(A<12)&(A<.04*tot[cp])
            if not mic.any(): continue
            x=np.r_[a[~w],b[~w]];y=np.r_[b[~w],a[~w]];l2=np.r_[le[~w],le[~w]];z=mic[C[x]]&~mic[C[y]];H=sp.coo_matrix((l2[z],(C[x[z]],P[y[z]])),(len(A),len(Q))).toarray();dest=np.where(H.sum(1)>0,H.argmax(1),-1);off=np.r_[0,np.cumsum([len(f) for f in F])]
            for i,r in enumerate(Q):
                c=C[off[i]:off[i+1]];m=mic[c]
                if m.any():
                    d=dest[c]
                    for j in np.unique(d[m]):
                        q=m&(d==j);g=F[i][q]
                        if j>=0:
                            v_,ix=np.unique(g,return_inverse=True);r2=Q[j];n0=len(r2['v']);r2['f']=np.r_[np.asarray(r2['f'],np.int64),ix.reshape(-1,3)+n0]
                            for kk in('v','n','ao','lim','dist'):
                                if r2.get(kk) is not None: x_=r.get(kk);x_=np.asarray(x_)[v_] if x_ is not None else (np.ones(len(v_)) if kk=='ao' else np.zeros(len(v_)) if kk=='lim' else np.full(len(v_),2.5));r2[kk]=np.concatenate([np.asarray(r2[kk]),x_])
                        elif np.bincount(c[q]).max()>0 and A[np.unique(c[q])].max()>.5 and fam[0]!='cxf': m[q]=False;continue
                        mut+=len(np.unique(c[q]))
                    keep=~m;f0=np.asarray(r['f'],np.int64);r['f']=np.r_[f0[:len(F[i])][keep],f0[len(F[i]):]]
    print('aschii mutate la vecini',mut)
aschii(R)
for r in R:
    if 'lines' not in r and (r['g'] in('di','nc','mg','er') or r['la'].startswith('Canalis centralis')): inchide(r)
DET=abs(np.linalg.det(np.asarray(T)[:3,:3])) # corpul este la scara persoanei, volumele se dau in spatiul MNI, ca in sursele cu care se compara
def volum(r): # volumul din fisa urmeaza forma aratata: corecturile de geometrie au schimbat unele forme fara sa schimbe si cifra
    if r['g'] in('mw','ms','mg','ey','sv') or r['src'] in 'NKP': return # maduva, ochiul si scheletul sunt construite direct la scara lor, volumul ei este deja cel al formei
    v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64)
    _,g=np.unique(np.round(v,3),axis=0,return_inverse=True);g=np.ravel(g)[f];e=np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);e=e[e[:,0]!=e[:,1]];c=np.unique(e,axis=0,return_counts=True)[1]
    if (c%2).mean()>.005: return # suprafata deschisa: ramane volumul masurat pe harta
    p=v[f]-v.mean(0);V=abs(np.einsum('ij,ij->i',p[:,0],np.cross(p[:,1],p[:,2])).sum())/6/DET
    if abs(V/r['vol']-1)>(.03 if r.get('va') else .08): VOLN.append((r['la'],r['side'],r['g'],r['src'],round(r['vol']),round(V)));r.update(vol=V,va=1)
VOLN=[]
for r in R:
    if r.get('vol') and 'lines' not in r: volum(r)
import os
if os.path.exists(W+'out/vol_etichete.json'): # structurile mici sau subtiri: volumul de pe sectiuni (vol_etichete.py), fiindca forma netezita iese mai mica
    VE=json.load(open(W+'out/vol_etichete.json'))
    for r in R:
        i=slug(r['la'])+('-'+SIDE[r['side']] if SIDE[r['side']] else '')
        if i in VE: r.update(vol=VE[i],va=1)
print('volume dupa forma',len(VOLN),VOLN)
tot=0
for r in R:
    fn=r.get('fis') or FILE[r['g']];B=bufs.setdefault(fn,bytearray());sd=SIDE[r['side']]
    i=slug(r['la'])+('-'+sd if sd else '')
    if i in ids: raise SystemExit('ID dublu '+i+' '+r['key']+' '+ids[i])
    ids[i]=r['key'];off=len(B)
    if 'lines' not in r and r['n'] is None: # suprafetele inchise venite cu fetele spre interior se intorc, altfel se vad plate
        v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);q=v[f]-v.mean(0)
        if (q[:,0]*np.cross(q[:,1],q[:,2])).sum()<0: r['f']=f[:,::-1]
    e=dict(id=i,ro=r['ro'],la=r['la'],s=sd,g=r['g'],src=r['src'],fid=r['fid'],c=r.get('c') or (r['g']=='cbl' and LOBC.get(r['key'])) or col(r,keyidx[r['g']][r['key']],0),f=fn,o=off)
    if r.get('nota'): e['n']=r['nota']
    if r.get('vol'): e['vol']=round(r['vol'],1) if r['vol']<3 else round(r['vol'])
    if r.get('vol') and r.get('va'): e['va']=1
    if i=='hypothalamus' or i.startswith('hypothalamus-regio-'): e['asc']=1
    if 'lines' in r:
        P=np.concatenate(r['lines']);n=np.array([len(p) for p in r['lines']]);q,lo,ex,L_,h_=quant(P)
        d=np.diff(q,axis=0,prepend=0);d=((d+32768)%65536)-32768
        B+=split(n,2)+b''.join(split(zz_(d[:,c])&np.uint64(65535),2) for c in range(3));e['ln']=len(n);e['nv']=len(P);cen=P.mean(0);e['cnt']=r['cnt'];tot+=0
    else:
        v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);u,inv=np.unique(f,return_inverse=True);v=v[u];f=inv.reshape(-1,3);n=None if r['n'] is None else r['n'][u]
        q,lo,ex,L_,h_=quant(v);o=morton(q);rk=np.empty(len(o),int);rk[o]=np.arange(len(o));q=q[o];f=rk[f]
        k=f.argmin(1);f=np.take_along_axis(f,(k[:,None]+np.arange(3))%3,1);f=f[np.lexsort((f[:,1],f[:,0]))]
        d=np.diff(q,axis=0,prepend=0);d=((d+32768)%65536)-32768
        B+=b''.join(split(zz_(d[:,c])&np.uint64(65535),2) for c in range(3))
        if n is not None:
            nn=np.clip(np.round(n[o]*127),-127,127).astype(np.int64);B+=b''.join((np.diff(nn[:,c],prepend=0)&255).astype(np.uint8).tobytes() for c in range(3));e['nn']=1
        if r.get('ao') is not None: qa=np.round(np.clip(r['ao'][u][o],0,1)*255).astype(np.int64);
        if r.get('dist') is not None: qa=np.round(np.clip(r['dist'][u][o]/2.5,0,1)*255).astype(np.int64);e['li']=2 # distanta pana la granita, 0-2,5 mm
        elif r.get('ao') is not None and (r['g'][:2] in('cx','cb') or r.get('lim') is not None):
            ed_=np.sort(np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]],1);uu,ct=np.unique(ed_[:,0]*len(v)+ed_[:,1],return_counts=True);b1=uu[ct==1];li=np.zeros(len(v),np.int64);li[b1//len(v)]=1;li[b1%len(v)]=1;li=r['lim'][u][o].astype(np.int64) if r.get('lim') is not None else li;qa=(qa&~1)|li;e['li']=1
        if r.get('ao') is not None: B+=(np.diff(qa,prepend=0)&255).astype(np.uint8).tobytes();e['ao']=1
        w=2 if len(v)<65536 else 4
        if w==4: e['w']=4
        B+=split(np.diff(f[:,0],prepend=0),w)+split(f[:,1]-f[:,0],w)+split(f[:,2]-f[:,0],w)
        e['nv']=len(v);e['nt']=len(f);cen=v.mean(0);tot+=len(f)
    e['q']=L_
    if h_!=.003: e['h']=round(h_,3)
    e['b']=[round(float(x),2) for x in np.r_[lo,ex]];e['p']=[round(float(x)) for x in ap(Ti,cen[None])[0]];S.append(e)
# pagini din curs
pg=open(W+'n.txt',encoding='utf8').read().split('\f');norm=lambda s:re.sub(r'\s+',' ',''.join(c for c in unicodedata.normalize('NFD',s) if unicodedata.category(c)!='Mn').lower())
PG=[norm(p) for p in pg]
def pages(e):
    ro=norm(re.sub(r'\(.*?\)','',e['ro'].split(':')[0].split(',')[0])).strip();la=norm(e['la'].split(',')[0]);la=re.sub(r' (thalami|cerebelli|medullae spinalis|insulae)$','',la)
    la=re.sub(r'nervus ','n. ',la) if 0 else la
    qs=[q for q in{la,ro,re.sub(r'^nervus (.*)',r'n. \1',la),re.sub(r'^(nerv|nucleu|tract|fascicul|girus|sant|corp|arie) ',lambda m:{'nerv':'nervul','nucleu':'nucleul','tract':'tractul','fascicul':'fasciculul','girus':'girusul','sant':'santul','corp':'corpul','arie':'aria'}[m[1]]+' ',ro),re.sub(r'^artera ','a. ',ro)} if len(q)>4]
    h=[(sum(len(re.findall(r'(?<![a-z])'+re.escape(q),p)) for q in qs),-i) for i,p in enumerate(PG) if i>=9];h=sorted([x for x in h if x[0]>0],reverse=True)[:4];return sorted(-i+1 for _,i in h)
memo={}
for e in S:
    if e['id'].startswith('lobulus-viib-cerebelli'): e['ro']='Lobulul VIIB (tuber / lobul gracil)' # in vermis tuber, in emisfera lobulul gracil
    k=e['ro']
    if k not in memo: memo[k]=pages(e)
    if memo[k]: e['cp']=memo[k]
if os.path.exists(W+'scripts/note.txt'):
    nt={}
    for l in open(W+'scripts/note.txt',encoding='utf8'):
        if '|' in l and l[0]!='#': a,b=l.rstrip('\n').split('|',1);nt[a]=b
    used=set()
    for e in S:
        b=re.sub(r'-[sdv]$','',e['id']) if e['s'] else e['id']
        if b in nt: e['n']=nt[b];used.add(b)
    print('note nefolosite',set(nt)-used,'cu nota',sum('n' in e for e in S))
# ---------- intregul din care face parte fiecare structura ----------
# (id, nume, parinte, organ): organ=1 marcheaza nivelul oferit direct la "Ascunde intregul"
ARBORE=[l.split('|') for l in """encefal|Encefal||
emisfere|Emisferele cerebrale|encefal|1
cortex|Scoarța cerebrală|emisfere|1
cxf|Lobul frontal|cortex|
frontal-inferior|Girus frontal inferior|cxf|
precentral|Șanț precentral|cxf|
cxp|Lobul parietal|cortex|
cxt|Lobul temporal|cortex|
temporal-superior|Girus temporal superior|cxt|
cxo|Lobul occipital|cortex|
cxi|Insula|cortex|
cxl|Lobul limbic|cortex|
cingular|Girus cingular|cxl|
bg|Nucleii bazali și prozencefalul bazal|emisfere|1
pallidum|Globul palid|bg|
am|Corpul amigdalian|emisfere|1
am-bazolateral|Grupul bazolateral|am|
am-centromedial|Grupul centromedial|am|
am-cortical|Grupul cortical|am|
hp|Formațiunea hipocampică|emisfere|1
alba|Substanța albă a emisferelor|emisfere|1
wm|Masa de substanță albă|alba|
wp|Fibre de proiecție|alba|
corticostriate|Fibrele corticostriate|wp|
radiatii-talamice|Radiațiile talamice|wp|
corticopontine|Fibrele corticopontine|wp|
wa|Fibre de asociație și limbice|alba|
cingulum|Cingulum|wa|
fls|Fasciculul longitudinal superior|wa|
fornixul|Fornixul|wa|
wc|Fibre comisurale|alba|
calos|Corpul calos|wc|
comisura-anterioara|Comisura anterioară|wc|
diencefal|Diencefal|encefal|1
th|Talamus și metatalamus|diencefal|1
th-anterior|Grupul anterior|th|
th-medial|Grupul medial|th|
th-ventral-motor|Grupul ventral, partea motorie|th|
th-ventral-senzitiv|Grupul ventral, partea senzitivă|th|
th-lateral|Grupul laterodorsal și pulvinarul|th|
th-intralaminar|Nucleii intralaminari|th|
th-metatalamus|Metatalamus|th|
hy|Hipotalamus|diencefal|1
hy-anterior|Regiunea anterioară|hy|
hy-tuberal|Regiunea tuberală|hy|
hy-lateral|Regiunea laterală|hy|
hy-posterior|Regiunea posterioară|hy|
hipofiza|Hipofiza|diencefal|1
epitalamus|Epitalamus|diencefal|1
subtalamus|Subtalamus|diencefal|1
trunchi|Trunchiul cerebral|encefal|1
mezencefal|Mezencefal|trunchi|1
punte|Punte|trunchi|1
bulb|Bulb rahidian|trunchi|1
cerebel|Cerebel|encefal|1
cerebel-s|Emisfera cerebeloasă stângă|cerebel|
cerebel-d|Emisfera cerebeloasă dreaptă|cerebel|
cerebel-v|Vermis|cerebel|
cerebel-alba|Arborele vieții|cerebel|
cbn|Nucleii cerebelului|cerebel|
wk|Pedunculii și căile cerebelului|cerebel|
dentatorubro|Tractul dentatorubrotalamic|wk|
ve|Ventriculii și plexul coroid|encefal|1
maduva|Măduva spinării||1
ms|Segmente medulare|maduva|
mg|Substanța cenușie|maduva|
mw|Substanța albă (tracturi)|maduva|
snp|Sistemul nervos periferic||
nc|Nervii cranieni|snp|1
ns|Nervii spinali|snp|1
pr|Rădăcini și ganglioni|ns|
pc|Plexul cervical|ns|
pb|Plexul brahial|ns|
pi|Nervii intercostali|ns|
pl|Plexul lombar|ns|
ps|Plexul sacral|ns|
sy|Trunchiul și nervii simpatici|snp|1
me|Meningele||1
vase|Vasele de sânge||1
ar|Artere|vase|1
vn|Vene și sinusuri durale|vase|1
simt|Organele de simț||
ey|Ochiul|simt|1
er|Urechea|simt|1
schelet|Scheletul||1
sk|Craniul|schelet|1
sv|Coloana vertebrală|schelet|1
so|Restul scheletului|schelet|
tg|Suprafața corpului||1""".split('\n')]
MEZ=r'^(mesencephalon|basis-pedunculi|area-pretectalis|substantia-nigra|nucleus-ruber|area-tegmentalis|nucleus-tegmentalis-pedunc|colliculus-(sup|inf)|lamina-tecti|fossa-interped|nucleus-raphes-dorsalis|substantia-grisea|nucleus-nervi-oculo|nucleus-accessorius-nervi-oculo|nucleus-nervi-troch|formatio-reticularis-mesencephali)'
PUN=r'^(pons|sulcus-basilaris|eminentia-medialis|colliculus-facialis|area-vestibularis|striae-medullares|locus-coeruleus|nucleus-olivaris-superior|nucleus-raphes-medianus|nucleus-nervi-abd|nucleus-nervi-facialis|nucleus-salivatorius-superior|nuclei-vestibulares|nucleus-cochlearis|nucleus-motorius-nervi-trig|nuclei-sensorii-nervi-trig|nuclei-pontis|formatio-reticularis-pontis|nuclei-parabrachiales|nucleus-tegmentalis-laterodorsalis)'
def intreg(e):
    i,g=e['id'],e['g']
    if e.get('f')=='alba-regiuni': return 'wm'
    if g in('bs','bn','cn'): return 'mg' if i.startswith('nucleus-nervi-accessorii') else 'mezencefal' if re.match(MEZ,i) else 'punte' if re.match(PUN,i) else 'bulb'
    if g=='cbl': return 'cerebel-'+e['s']
    if g[:2]=='cx': # girusurile impartite de atlasul Destrieux in mai multe arii
        for k,q in(('frontal-inferior','^gyrus-frontalis-inferior-pars|^sulcus-lateralis-ramus-a'),('precentral','^sulcus-precentralis'),('cingular','^gyrus-cinguli|^isthmus-gyri-cinguli'),('temporal-superior','^gyrus-temporalis-superior|^gyri-temporales-transversi|^planum-|^sulcus-temporalis-transversus')):
            if re.search(q,i): return k
        return g
    if i.startswith('corpus-medullare-cerebelli'): return 'cerebel-alba'
    for k,q in(('pallidum','^globus-pallidus'),('corticostriate','^fibrae-corticostriatae'),('radiatii-talamice','^radiatio-thalami'),('corticopontine','^tractus-(fronto|parieto|occipito)pontinus'),('cingulum','^cingulum-'),('fls','^fasciculus-longitudinalis-superior'),('fornixul','^(fornix$|fibrae-fornicis)'),('calos','^(corpus-callosum|forceps|radiatio-corporis-callosi|tapetum)'),('comisura-anterioara','^(commissura-anterior$|fibrae-commissurae-anterioris)'),('dentatorubro','^tractus-dentatorubro')):
        if g!='mw' and re.search(q,i): return k
    if g=='am': return 'am' if i.startswith('corpus-') else 'am-centromedial' if re.search('centralis|medialis-[sd]$',i) and 'basalis' not in i else 'am-cortical' if re.search('corticalis|cortico|anterior',i) else 'am-bazolateral'
    if g=='th':
        for k,q in(('th-anterior','anteroventralis'),('th-medial','mediodorsalis|reuniens'),('th-ventral-motor','ventralis-(anterior|lateralis)'),('th-ventral-senzitiv','ventralis-postero'),('th-lateral','lateralis-dorsalis|lateralis-posterior|pulvinar|limitans'),('th-intralaminar','centr|parafasc'),('th-metatalamus','geniculatum')):
            if re.search(q,i): return k
        return 'th'
    if g=='hy':
        if re.search('preopticus|suprachiasm|supraopticus|paraventr|hypothalamica-anterior|periventr|regio-preoptica|regio-supraoptica',i): return 'hy-anterior'
        if re.search('arcuatus|ventromedialis|dorsomedialis|regio-tuberalis',i): return 'hy-tuberal'
        if re.search('lateralis|tuberomam',i): return 'hy-lateral'
        return 'hy' if re.match('hypothalamus-[sd]$',i) else 'hy-posterior'
    if g=='di': return 'hy' if i=='hypothalamus' else 'hipofiza' if 'hypophysis' in i else 'subtalamus' if re.match('zona-inc|nucleus-subth|campi-periz',i) else 'epitalamus' if re.match('haben|stria-med|glandula',i) else 'diencefal'
    return g
nod={a[0] for a in ARBORE}
for e in S: e['in']=intreg(e);assert e['in'] in nod,e
from collections import Counter
print('intreguri',len(ARBORE),{a[0]:n for a in ARBORE if (n:=sum(e['in']==a[0] for e in S))})
sz={}
for k,b in bufs.items():
    z=gzip.compress(bytes(b),9,mtime=0);open(OUT+f'data/{k}.bin','wb').write(z);sz[k]=len(z)
json.dump({k:v for k,v in sz.items()},open(W+'out/sz.json','w'))
yy,zz=pickle.load(open(W+'out/cen.pkl','rb'))
segs=[(e['id'],e['ro'],e['b'][1],e['b'][1]+e['b'][4]) for e in S if e['g']=='ms']
meta=dict(versiune=2,arbore=[dict(id=a[0],nume=a[1],p=a[2],o=int(a[3] or 0)) for a in ARBORE],T=[round(float(x),6) for x in T[:3].ravel()],marime=sz,ax=[[round(float(a),1),round(float(b),2)] for a,b in zip(yy[::5],zz[::5])])
with open(OUT+'data/atlas.json','w',encoding='utf8') as fo:
    fo.write('{"meta":'+json.dumps(meta,ensure_ascii=False,separators=(',',':'))+',\n"structuri":[\n'+',\n'.join(json.dumps(e,ensure_ascii=False,separators=(',',':')) for e in S)+'\n]}\n')
print(len(S),'structuri',tot,'triunghiuri');print({k:round(v/1e6,2) for k,v in sz.items()},round(sum(sz.values())/1e6,1),'MB json',os.path.getsize(OUT+'data/atlas.json')//1000,'KB');print('cu pagini',sum('cp' in e for e in S))
