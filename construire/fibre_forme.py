# Capsula interna si coroana radiata se opresc la fata laterala a nucleului reticular (a cincisprezecea verificare): din forma lor finala se scoate tot ce intra in talamus, reticular, zona incerta sau corpii geniculati.
# La fel aria pretectala fata de coliculul superior si aria tegmentala ventrala fata de nucleul rosu. Tot aici se rotunjesc varfurile zdrentuite, mai subtiri de 1,2 mm. Ruleaza dupa genicul.py, talamus_forme.py si masa_forme.py -> out/rep_zzzzzz_zf_fibre.pkl
import sys,os,json,pickle,glob;sys.path.insert(0,'/home/user/w/scripts');import numpy as np;from multiprocessing import Pool
os.environ['ATLAS']='/home/user/w/ex/atlas7/';sys.argv=['x','proba'];W='/home/user/w/';s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
def ultima(la,l,pana='rep_zzzzzz_zz'): # ultima varianta a formei: baza, apoi corecturile in ordinea lor
    r=None
    for p in('cortex','bs','ex','cbl2','allen','hip','sub','cbl','tracts','cord','z','tal'):
        f=W+f'out/b_{p}.pkl'
        if r is None and os.path.exists(f): r=next((dict(x) for x in _inc(f) if x['la'].replace(')','')==la and x['side']==l),None)
    for f in sorted(glob.glob(W+'out/rep_*.pkl')):
        if os.path.basename(f)<pana: q=_inc(f);r=q.get((la,l),next((x for x in q.get('noi',[]) if x['la'].replace(')','')==la and x['side']==l),r))
    return r
_I={}
def _inc(f):
    if f not in _I: _I[f]=pickle.load(open(f,'rb'))
    return _I[f]
REP='rep_zzzzzz_zf_fibre';H=.3
LA=['Capsula interna','Capsula interna, crus anterius (massa alba','Capsula interna, genu (massa alba','Capsula interna, crus posterius (massa alba','Capsula interna, pars retrolentiformis (massa alba','Corona radiata superior (massa alba','Corona radiata posterior (massa alba']
TA=['Globus pallidus lateralis','Globus pallidus medialis','Thalamus','Nucleus reticularis thalami','Zona incerta','Corpus geniculatum laterale','Corpus geniculatum mediale','Nucleus subthalamicus','Nucleus pulvinaris inferior','Nucleus pulvinaris lateralis']
BAZ='Substantia alba basalis (massa alba'
ALT={BAZ:['Campi perizonales','Nucleus reticularis thalami','Zona incerta','Hypothalamus','Basis pedunculi','Tractus opticus','Columna fornicis','Stria terminalis','Nucleus interstitialis striae terminalis','Capsula interna, crus posterius (massa alba','Capsula interna, genu (massa alba','Capsula interna, crus anterius (massa alba','Globus pallidus lateralis','Globus pallidus medialis','Putamen','Corpus amygdaloideum','Nucleus subthalamicus','Substantia nigra','Thalamus'],'Area pretectalis':['Colliculus superior','Thalamus','Substantia grisea centralis'],'Area tegmentalis ventralis':['Nucleus ruber','Substantia nigra']} # aria pretectala cuprindea si fata coliculului superior, iar aria tegmentala ventrala marginea nucleului rosu
def lucru(t):
    global H;la,l=t;H=.2 if la in ALT and la!=BAZ else .3;r=ultima(la,l,REP)
    if r is None: return t,None,'lipsa'
    P=np.asarray(r['v'],float);F=np.asarray(r['f']);o,n=cutie(P,H,5);U=umple(P,F,o,n,H);N=np.zeros_like(U)
    for a in ALT.get(la,TA):
        q=ultima(a,l,REP)
        if q is None: continue
        v=q['inch'][0] if q.get('inch') is not None else q['v'];f=q['inch'][1] if q.get('inch') is not None else q['f'];N|=umple(np.asarray(v,float),np.asarray(f),o,n,H)
    e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=1)*H;com=(U&N).sum()*H**3;R=U&~(e(~N)<=.12)
    a=.4 if la==BAZ else .6;D=e(~(e(R)>a))<=a+.02;R=R&D if D.sum()>.6*R.sum() else R # varfuri si aschii
    if com<1 and (U&~R).sum()*H**3<.03*U.sum()*H**3: return t,None,f'neschimbata, comun {com:.1f}'
    k,_=label(R);c=np.bincount(k.ravel());c[0]=0;R=(c>.02*c.max())[k] if la==BAZ else k==c.argmax();q=plasa(R,o,H,.35,.05,max(len(F),1500));d=dict(v=np.asarray(q['v'],np.float32),f=np.asarray(q['f']),n=np.asarray(q['n'],np.float32),vol=round(float(R.sum()*H**3)))
    U2=umple(np.asarray(d['v'],float),d['f'],o,n,H);return t,d,f'comun {com:.0f} -> {(U2&N).sum()*H**3:.0f} mm3, volum {U.sum()*H**3:.0f} -> {U2.sum()*H**3:.0f}, bucati scoase {(c.sum()-c.max())*H**3:.1f}, fete {len(F)} -> {len(d["f"])}'
if __name__=='__main__':
    R={};[ultima(a,l) for a in LA+TA+list(ALT)+sum(ALT.values(),[]) for l in 'lr'] # incarca fisierele o singura data, inaintea proceselor
    with Pool(4) as p:
        for t,d,m in p.imap(lucru,[(a,l) for a in LA+list(ALT) for l in 'lr']):
            print(t,m,flush=True)
            if d: R[t]=d
    pickle.dump(R,open(W+'out/'+REP+'.pkl','wb'))
