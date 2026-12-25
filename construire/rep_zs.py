# Aduna ad_{s,d}.pkl (nucleii profunzi) si supl_z.pkl (coloana, muschii ochiului, craniul, ochiul, urechea) -> out/rep_zs.pkl, aplicat ultimul de pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from common import *
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc
from rep_n import umple,vol_
import json
S={s['id']:s for s in json.load(open('/tmp/atlas0.json'))['structuri']};F,NOI=pickle.load(open(W+'out/supl_z.pkl','rb'));B=[];LS={'s':'l','d':'r'}
INTREG={'nucleus-caudatus','putamen','nucleus-accumbens','globus-pallidus-lateralis','globus-pallidus-medialis','thalamus','hippocampus','corpus-amygdaloideum','nucleus-subthalamicus','substantia-nigra','nucleus-ruber','hypothalamus','claustrum'};PARTE={'th','hp','am'}
def umbra(v,f,h=.4,raza=1.1): # cat de adanc e fiecare varf intr-o scobitura
    o=v.min(0)-3;n=np.ceil((v.max(0)+3-o)/h).astype(int);U=gf(umple(v,f,o,n,h).astype(np.float32),raza/h);a=mc(U,((v-o)/h).T[::-1],order=1);return np.clip(1-1.5*(a-.52),.45,1)
for sd in 'sd':
    A=pickle.load(open(W+f'out/ad_{sd}.pkl','rb'))
    for i,r in A.items():
        v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);b=i[:-2];n=r['n'];m=dict(v=ap(T,v),f=f[:,::-1] if n is None else f,n=None);V=vol_(v,f)[0]
        if n is not None: q=n@np.linalg.inv(T[:3,:3]);m['n']=q/np.linalg.norm(q,axis=1,keepdims=True)
        # orientarea fetelor in spatiul corpului (T intoarce o axa)
        P=m['v'][m['f']];c=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]);vs=np.einsum('ij,ij->i',P[:,0]-m['v'].mean(0),c).sum()
        if vs<0: m['f']=m['f'][:,::-1]
        if m['n'] is None: N=np.zeros_like(m['v']);P=m['v'][m['f']];c=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]);[np.add.at(N,m['f'][:,k],c) for k in range(3)];m['n']=N/np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-9)
        elif (np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0])*m['n'][m['f'][:,0]]).sum()*np.sign(vs)<0: m['n']=-m['n']
        if b in INTREG or b.startswith('pontes'): m['ao']=umbra(v,f)
        if b.startswith('pontes'): NOI.append(dict(src='E',key='PGC',side=LS[sd],ro='Punți cenușii caudolenticulare',la='Pontes grisei caudolenticulares',g='bg',fid='S',vol=V,c='#c98f86',nota='Fâșii de substanță cenușie care trec prin brațul anterior al capsulei interne și leagă nucleul caudat de putamen: cele două formează împreună striatul, iar numele vine tocmai de la aceste dungi.',**m));continue
        if b.startswith('nucleus-reticularis-thal'): NOI.append(dict(src='E',key='RT',side=LS[sd],ro='Nucleu reticular talamic',la='Nucleus reticularis thalami',g='th',fid='R',vol=V,c='#6d7f8f',fis='nuclei-parti',nota='Înveliș subțire pe fața laterală a talamusului. Neuronii lui GABA-ergici nu trimit la scoarță, ci înapoi la nucleii talamici: filtrează informația și generează fusurile de somn.',**m));continue
        s=S[i]
        if b in INTREG: m.update(vol=V,src='E',fid='S')
        if s['g'] in PARTE and b not in INTREG or s['g']=='hy' and b!='hypothalamus': m['fis']='nuclei-parti'
        F[s['la'].replace(')',''),LS[sd]]=m
F['noi']=NOI;pickle.dump(F,open(W+'out/rep_zs.pkl','wb'));t={};[t.__setitem__(k:=(r.get('fis') or 'alt'),t.get(k,0)+len(r['f'])) for r in [*[x for a,x in F.items() if a!='noi'],*NOI]];print(len(F)-1,len(NOI),t)
