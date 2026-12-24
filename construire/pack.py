import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import json,gzip,unicodedata,colorsys,hashlib
OUT='/home/user/w/site/';os.makedirs(OUT+'data',exist_ok=True)
R=[]
vaz=set() # sursele noi (creierul ex vivo) au prioritate fata de cele vechi pentru aceeasi structura
for p in('cortex','bs','ex','cbl2','allen','hip','sub','cbl','tracts','cord','z'):
    if not os.path.exists(W+f'out/b_{p}.pkl'): continue
    q=[r for r in pickle.load(open(W+f'out/b_{p}.pkl','rb')) if (r['la'],r['side']) not in vaz]
    if p in('cortex','bs','ex','cbl2','hip'): vaz|={(r['la'],r['side']) for r in q}
    R+=q
ORD=['cxf','cxp','cxt','cxo','cxi','cxl'];R.sort(key=lambda r:0) # ordinea din fisiere se pastreaza
FILE={**{g:'cortex' for g in('cxf','cxp','cxt','cxo','cxi','cxl')},**{g:'nuclei' for g in('bg','am','hp','th','di','hy','bn')},**{g:'cai' for g in('wa','wp','wc','wk')},'bs':'trunchi','cn':'trunchi','cbl':'cerebel','cbn':'cerebel','ve':'ventriculi','wm':'alba','me':'meninge','nc':'nervi-cranieni','ms':'maduva','mg':'maduva','mw':'maduva','pr':'nervi-spinali','pb':'nervi-spinali','pi':'nervi-spinali','pl':'nervi-spinali','ps':'nervi-spinali','sy':'nervi-spinali','ar':'vase','vn':'vase','ey':'simt','er':'simt','sk':'schelet','sv':'schelet','so':'schelet','tg':'corp'}
BASE={'cxf':(12,.52,.70),'cxp':(208,.38,.68),'cxt':(96,.28,.63),'cxo':(276,.30,.70),'cxi':(44,.62,.62),'cxl':(330,.38,.68),'bg':(262,.42,.64),'am':(350,.52,.62),'hp':(150,.34,.58),'th':(190,.5,.58),'di':(28,.62,.6),'hy':(18,.66,.6),'bn':(300,.38,.56),'wa':(48,.55,.66),'wp':(200,.6,.62),'wc':(338,.5,.68),'wk':(110,.42,.6),'wm':(40,.42,.80),'bs':(26,.36,.70),'cn':(4,.72,.6),'cbl':(18,.42,.62),'cbn':(320,.5,.55),'ve':(196,.62,.62),'me':(36,.22,.78),'nc':(50,.86,.62),'ms':(34,.38,.74),'mg':(338,.34,.58),'mw':(200,.55,.6),'pr':(46,.8,.64),'pb':(50,.85,.6),'pi':(54,.7,.62),'pl':(44,.85,.6),'ps':(40,.85,.58),'sy':(24,.8,.62),'ar':(2,.72,.54),'vn':(218,.55,.55),'ey':(200,.25,.78),'er':(30,.35,.7),'sk':(42,.26,.80),'sv':(42,.26,.78),'so':(42,.24,.78),'tg':(22,.38,.72)}
SPREAD={'th':170,'mw':150,'cn':60,'bg':70,'am':60,'hp':110,'di':60,'hy':130,'bn':90,'wp':130,'wa':60,'wc':50,'wk':90,'cbl':46,'nc':24,'ms':0,'ar':14,'vn':24,'pb':22,'ps':20,'pl':14,'cbn':50,'ey':80,'er':40,'bs':24}
RAMP={k:i for i,k in enumerate(['C','T','L','S'])}
def slug(s):
    s=unicodedata.normalize('NFD',s);s=''.join(c for c in s if unicodedata.category(c)!='Mn').lower()
    return re.sub(r'[^a-z0-9]+','-',s).strip('-')
HYC={'U19':'#c77dff','U47':'#ff5d8f','U45':'#4cc9f0','U21':'#ffd166','U53':'#7fb069','U31':'#9aa5b1','U23':'#d9c2ff','U29':'#f3722c','U27':'#43aa8b','U37':'#90be6d','U25':'#8d6e63','U49':'#e63946','U51':'#577590','U9':'#f4a6a0'} # nucleii hipotalamusului: vecinii au culori clar diferite
def col(r,i,n):
    if r['key'] in HYC: return HYC[r['key']]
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
    lo=v.min(0);e=np.maximum(v.max(0)-lo,1e-3);return np.round((v-lo)/e*65535).astype(np.int64),lo,e
bufs={};S=[];ids={}
keyidx={}
for r in R:
    if r['la'].count('(')>r['la'].count(')'): r['la']+=')'
for r in R: keyidx.setdefault(r['g'],{}).setdefault(r['key'],len(keyidx[r['g']]))
SIDE={'l':'s','r':'d','m':'','v':'v'}
tot=0
for r in R:
    fn=FILE[r['g']];B=bufs.setdefault(fn,bytearray());sd=SIDE[r['side']]
    i=slug(r['la'])+('-'+sd if sd else '')
    if i in ids: raise SystemExit('ID dublu '+i+' '+r['key']+' '+ids[i])
    ids[i]=r['key'];off=len(B)
    e=dict(id=i,ro=r['ro'],la=r['la'],s=sd,g=r['g'],src=r['src'],fid=r['fid'],c=col(r,keyidx[r['g']][r['key']],0),f=fn,o=off)
    if r.get('vol'): e['vol']=round(r['vol'])
    if i=='hypothalamus' or i.startswith('hypothalamus-regio-'): e['asc']=1
    if 'lines' in r:
        P=np.concatenate(r['lines']);n=np.array([len(p) for p in r['lines']]);q,lo,ex=quant(P)
        d=np.diff(q,axis=0,prepend=0);d=((d+32768)%65536)-32768
        B+=split(n,2)+b''.join(split(zz_(d[:,c])&np.uint64(65535),2) for c in range(3));e['ln']=len(n);e['nv']=len(P);cen=P.mean(0);e['cnt']=r['cnt'];tot+=0
    else:
        v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);u,inv=np.unique(f,return_inverse=True);v=v[u];f=inv.reshape(-1,3);n=None if r['n'] is None else r['n'][u]
        q,lo,ex=quant(v);o=morton(q);rk=np.empty(len(o),int);rk[o]=np.arange(len(o));q=q[o];f=rk[f]
        k=f.argmin(1);f=np.take_along_axis(f,(k[:,None]+np.arange(3))%3,1);f=f[np.lexsort((f[:,1],f[:,0]))]
        d=np.diff(q,axis=0,prepend=0);d=((d+32768)%65536)-32768
        B+=b''.join(split(zz_(d[:,c])&np.uint64(65535),2) for c in range(3))
        if n is not None:
            nn=np.clip(np.round(n[o]*127),-127,127).astype(np.int64);B+=b''.join((np.diff(nn[:,c],prepend=0)&255).astype(np.uint8).tobytes() for c in range(3));e['nn']=1
        if r.get('ao') is not None: qa=np.round(np.clip(r['ao'][u][o],0,1)*255).astype(np.int64);B+=(np.diff(qa,prepend=0)&255).astype(np.uint8).tobytes();e['ao']=1
        w=2 if len(v)<65536 else 4
        if w==4: e['w']=4
        B+=split(np.diff(f[:,0],prepend=0),w)+split(f[:,1]-f[:,0],w)+split(f[:,2]-f[:,0],w)
        e['nv']=len(v);e['nt']=len(f);cen=v.mean(0);tot+=len(f)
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
sz={}
for k,b in bufs.items():
    z=gzip.compress(bytes(b),9,mtime=0);open(OUT+f'data/{k}.bin','wb').write(z);sz[k]=len(z)
json.dump({k:v for k,v in sz.items()},open(W+'out/sz.json','w'))
yy,zz=pickle.load(open(W+'out/cen.pkl','rb'))
segs=[(e['id'],e['ro'],e['b'][1],e['b'][1]+e['b'][4]) for e in S if e['g']=='ms']
meta=dict(versiune=1,T=[round(float(x),6) for x in T[:3].ravel()],marime=sz,ax=[[round(float(a),1),round(float(b),2)] for a,b in zip(yy[::5],zz[::5])])
with open(OUT+'data/atlas.json','w',encoding='utf8') as fo:
    fo.write('{"meta":'+json.dumps(meta,ensure_ascii=False,separators=(',',':'))+',\n"structuri":[\n'+',\n'.join(json.dumps(e,ensure_ascii=False,separators=(',',':')) for e in S)+'\n]}\n')
print(len(S),'structuri',tot,'triunghiuri');print({k:round(v/1e6,2) for k,v in sz.items()},round(sum(sz.values())/1e6,1),'MB json',os.path.getsize(OUT+'data/atlas.json')//1000,'KB');print('cu pagini',sum('cp' in e for e in S))
