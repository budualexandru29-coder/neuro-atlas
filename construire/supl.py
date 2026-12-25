# Ce lipsea din model si finisaje, din Z-Anatomy (CC BY-SA): vertebrele C3-L5, discurile, muschii ochiului; craniul, ochiul si urechea la rezolutia intreaga a sursei; plus nucleii profunzi din ad3.py -> out/rep_zs.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','none']
exec(open('/home/user/w/scripts/b_z.py').read().split("yy,zz=pickle")[0])
import json
exec("def clean"+open('/home/user/w/scripts/b_z.py').read().split("def clean")[1].split("\nfor l in")[0])
def norm_(v,f,unghi=50): # normale netede, dar muchiile adevarate raman: varfurile de pe muchii se dubleaza
    c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);a=np.linalg.norm(c,axis=1,keepdims=True);nf=c/np.maximum(a,1e-12)
    P=v[f];ang=np.stack([np.arccos(np.clip((lambda x,y:(x*y).sum(1)/np.maximum(np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1),1e-12))(P[:,(k+1)%3]-P[:,k],P[:,(k+2)%3]-P[:,k]),-1,1)) for k in range(3)],1)
    N=np.zeros_like(v);[np.add.at(N,f[:,k],nf*ang[:,k:k+1]) for k in range(3)];N/=np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-9)
    # colturile a caror fata se abate mult de la media varfului primesc normala proprie grupului lor
    dv=(N[f]*nf[:,None]).sum(2)<np.cos(np.radians(unghi));key=f.copy();n=len(v);V=[v];Nn=[N];nou={}
    for t,k in np.argwhere(dv):
        q=(int(f[t,k]),tuple(np.round(nf[t]*1.5).astype(int)))
        if q not in nou: nou[q]=[n+len(nou),np.zeros(3)]
        nou[q][1]+=nf[t]*ang[t,k];key[t,k]=nou[q][0]
    if nou: V.append(v[[q[0] for q in nou]]);Nn.append(np.array([x[1]/max(np.linalg.norm(x[1]),1e-9) for x in nou.values()]))
    return np.concatenate(V),key,np.concatenate(Nn)
def bucla(v,f): # o subdivizare Loop: rotunjeste fatetele fara sa schimbe forma
    e=np.sort(np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]],1);opus=np.r_[f[:,2],f[:,0],f[:,1]];u,iv,c=np.unique(e,axis=0,return_inverse=True,return_counts=True);iv=iv.ravel();so=np.zeros((len(u),3));np.add.at(so,iv,v[opus]);m=np.where((c==2)[:,None],(v[u[:,0]]+v[u[:,1]])*.375+so*.125,(v[u[:,0]]+v[u[:,1]])*.5)
    n=np.zeros(len(v));s=np.zeros_like(v);[np.add.at(n,u[:,k],1) for k in(0,1)];np.add.at(s,u[:,0],v[u[:,1]]);np.add.at(s,u[:,1],v[u[:,0]]);b=np.where(n==3,3/16,3/(8*np.maximum(n,1)));mg=np.zeros(len(v),bool);mg[u[c!=2].ravel()]=1;w=np.where(mg[:,None],v,v*(1-n*b)[:,None]+s*b[:,None])
    k=iv.reshape(3,-1).T+len(v);return np.r_[w,m],np.r_[np.c_[f[:,0],k[:,0],k[:,2]],np.c_[f[:,1],k[:,1],k[:,0]],np.c_[f[:,2],k[:,2],k[:,1]],k]
VT,DI=[],[]
K=Z('K');cp={'C':'cervicală','T':'toracică','L':'lombară'};cl={'C':'cervicalis','T':'thoracica','L':'lumbalis'};rom={1:'I',2:'II',3:'III',4:'IV',5:'V',6:'VI',7:'VII',8:'VIII',9:'IX',10:'X',11:'XI',12:'XII'}
def piesa(L,tinta,sub=0):
    o=0;vs=[];fs=[]
    for v,f in L: vs.append(v);fs.append(f+o);o+=len(v)
    v,f=clean(np.concatenate(vs),np.concatenate(fs))
    q=v[f]-v.mean(0)
    if np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()<0: f=f[:,::-1]
    for _ in range(sub): v,f=bucla(v,f)
    if tinta and len(f)>tinta: v,f=simp(v,f,tinta);f=np.asarray(f,np.int64)
    v,f,n=norm_(v,f);return dict(v=v,f=f,n=n)
NOI=[];F={}
NV={'C7':'Vertebra proeminentă: apofiza ei spinoasă se simte ușor sub piele și ajută la numărat vertebrele.','C4':'Bifurcația carotidei comune este, de obicei, în dreptul ei.','T4':'Dermatomul T4 trece prin dreptul mameloanelor.','T10':'Dermatomul T10 trece prin dreptul ombilicului.','T12':'La nivelul ei umflătura lombosacrată a măduvei, care începe pe la T10, este cea mai groasă.','L1':'La nivelul L1-L2 se termină măduva, prin conul medular.','L4':'Linia care unește crestele iliace trece prin L4: reper pentru puncția lombară (L3-L4 sau L4-L5).'}
for r in('C','T','L'):
    for i in range({'C':3,'T':1,'L':1}[r],{'C':7,'T':12,'L':5}[r]+1):
        v,f,_=K[f'Vertebra {r}{i}'];NOI.append(dict(src='K',key=f'{r}{i}',side='m',ro=f'Vertebra {r}{i}',la=f'Vertebra {cl[r]} {r}{i}',g='sv',fid='M',vol=None,**piesa([(v,f)],7000,1),**({'nota':NV[f'{r}{i}']} if f'{r}{i}' in NV else {})))
J={r['name']:(r['v']*10.,np.asarray(r['f'])) for r in pickle.load(open(W+'out/Joints100.pkl','rb')) if r['v'] is not None};lv=['C2','C3','C4','C5','C6','C7']+[f'T{i}' for i in range(1,13)]+[f'L{i}' for i in range(1,6)]+['S1']
ND={('C5','C6'):'Hernia lui apasă rădăcina C6.',('C6','C7'):'Hernia lui apasă rădăcina C7: cea mai frecventă la nivel cervical.',('L4','L5'):'Hernia lui posterolaterală apasă de obicei rădăcina L5.',('L5','S1'):'Hernia lui posterolaterală apasă de obicei rădăcina S1 (reflexul ahilean slăbit).'}
for a,b in zip(lv,lv[1:]):
    n=f'Intervertebral disc {a}-{b}'
    if n not in J: print('LIPSA',n);continue
    NOI.append(dict(src='K',key='disc'+a,side='m',ro=f'Disc intervertebral {a}-{b}',la=f'Discus intervertebralis {a}-{b}',g='sv',fid='M',vol=None,c='#9fb9c4',**piesa([J[n]],1800),**({'nota':ND[a,b]} if (a,b) in ND else {})))
MU={r['name']:(r['v']*10.,np.asarray(r['f'])) for r in pickle.load(open(W+'out/MuscularSystem100.pkl','rb')) if r['v'] is not None}
for n,ro,la,no in(('Superior rectus muscle','Mușchi drept superior','Musculus rectus superior','Nervul III, ramura superioară. Ridică globul ocular; singurul drept cu inervație încrucișată.'),('Inferior rectus muscle','Mușchi drept inferior','Musculus rectus inferior','Nervul III, ramura inferioară. Coboară globul ocular.'),('Medial rectus muscle','Mușchi drept medial','Musculus rectus medialis','Nervul III, ramura inferioară. Adducție; lucrează împreună cu dreptul lateral de partea opusă, prin fasciculul longitudinal medial.'),('Lateral rectus muscle','Mușchi drept lateral','Musculus rectus lateralis','Nervul VI. Abducție; paralizia lui dă strabism convergent.'),('Superior oblique muscle','Mușchi oblic superior','Musculus obliquus superior','Nervul IV. Intorsiune și coborâre în adducție; paralizia lui dă diplopie la coborâtul scărilor.'),('Inferior oblique muscle','Mușchi oblic inferior','Musculus obliquus inferior','Nervul III, ramura inferioară. Extorsiune și ridicare în adducție.'),('Levator palpebrae superioris','Mușchi ridicător al pleoapei superioare','Musculus levator palpebrae superioris','Nervul III, ramura superioară. Paralizia lui dă ptoză.'),('Common tendinous ring','Inel tendinos comun','Anulus tendineus communis','Originea celor patru mușchi drepți; prin el trec nervii II, III, VI și ramura nazociliară.')):
    for s in 'lr': NOI.append(dict(src='K',key=n,side=s,ro=ro,la=la,g='ey',fid='M',vol=None,c='#d8cdb4' if 'ring' in n else '#b5554b',nota=no,**piesa([MU[f'{n}.{s}']],3200)))
if __name__=='__main__':
    B=pickle.load(open(W+'out/b_z.pkl','rb'));nm=[l.rstrip('\n').split('|') for l in open(W+'scripts/names2.txt',encoding='utf8') if l[0]!='#']
    for s_,k,ro,la,g in nm:
        if g not in('sk','sv','ey','er'): continue
        ks=k.split(',');grp={}
        for n,(v,f,p) in Z(s_).items():
            if n.endswith(('.j','.g','.t')) or '#2' in n or re.sub(r'\.(l|r)$','',n) not in ks: continue
            if s_=='K' and re.search(r'uscle|\.(o|e)\d?[lr]$|tendon',n): continue
            grp.setdefault(n[-1] if n.endswith(('.l','.r')) else 'm',[]).append((v,f))
        r=[r for r in B if r['key']==k and r['g']==g]
        for q in r:
            L=grp.get(q['side']) or (grp.get('m') if len(grp)==1 else None)
            if not L: print('fara sursa',k,q['side'],list(grp));continue
            F[q['la'],q['side']]=piesa(L,{'sk':15000,'sv':12000,'ey':6000,'er':5000}[g],1 if g in('ey','sv') or g=='sk' and sum(len(f) for _,f in L)<9000 else 0)
    id2={}
    import unicodedata
    print('Z',len(F),sum(len(m['f']) for m in F.values()),'noi',len(NOI),sum(len(r['f']) for r in NOI));pickle.dump((F,NOI),open(W+'out/supl_z.pkl','wb'))
