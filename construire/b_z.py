import sys;sys.path.insert(0,'/home/user/w/scripts')
sys.argv=['x','none']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
LA={}
for l in open('/home/user/LluisV/z-anatomy/Resources/Translations0.txt',encoding='utf8'):
    p=l.rstrip('\n').split(';')
    if len(p)>1: LA.setdefault(p[0].strip(),p[1].strip())
yy,zz=pickle.load(open(W+'out/cen.pkl','rb')) if os.path.exists(W+'out/cen.pkl') else (None,None)
WARP={'N':{'me','wa','wc','di','bg','ve','bs','cn','nc'},'V':{'ar','vn'},'G':{'di'},'K':set(),'R':set()}
RATE={'nc':.5,'cn':.3,'pb':.45,'pi':.25,'pl':.45,'ps':.45,'sy':.2,'pr':.6,'ar':.6,'vn':.6,'sk':.5,'sv':.45,'so':.2,'me':.5,'ey':.35,'er':.4,'di':.5,'tg':.25}
def clean(v,f):
    u,i=np.unique(v.round(3),axis=0,return_inverse=True);f=i.reshape(-1)[f];ok=(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2]);return u,f[ok]
for l in open(W+'scripts/names2.txt',encoding='utf8'):
    if l[0]=='#': continue
    s_,k,ro,la,g=l.rstrip('\n').split('|');S=Z(s_)
    if k=='@hand': sel=lambda n:re.search(r'of hand|metacarpal|Capitate|Hamate|Lunate b|Pisiform|Scaphoid|Trapez|Triquetrum',n) and 'uscle' not in n and 'bone' in n+'bone'
    elif k=='@foot': sel=lambda n:re.search(r'finger of foot|metatarsal bone|Talus|Calcaneus|Navicular|Cuboid|cuneiform|Sesamoid bones of foot',n)
    elif k=='@ribs': sel=lambda n:re.search(r'^(Costal cartilage|\w+ rib\.)',n)
    elif k=='@skin': sel=lambda n:True
    else: ks=k.split(',');sel=lambda n:re.sub(r'\.(l|r)$','',n) in ks
    grp={}
    for n,(v,f,p) in S.items():
        if n.endswith(('.j','.g','.t')) or '#2' in n or not sel(n): continue
        if s_=='K' and re.search(r'uscle|\.(o|e)\d?[lr]$|tendon',n): continue
        s=n[-1] if n.endswith(('.l','.r')) else 'm'
        if k in('@skin',): s='m'
        if s=='m' and re.match('Right ',n): s='r'
        elif s=='m' and re.match('Left ',n): s='l'
        grp.setdefault(s,[]).append((v,f))
    # surse cu eticheta de parte lipsa: deduce din pozitie
    if set(grp)=={'m','r'} or set(grp)=={'m','l'}: grp[{'r':'l','l':'r'}[(set(grp)-{'m'}).pop()]]=grp.pop('m')
    if not grp: print('LIPSA',k);continue
    if not la: la=LA.get(k,'');la=la.strip('()')
    if not la: print('fara latina',k)
    for s,L_ in grp.items():
        o=0;vs=[];fs_=[]
        for v,f in L_: vs.append(v);fs_.append(f+o);o+=len(v)
        v,f=clean(np.concatenate(vs),np.concatenate(fs_))
        if g in WARP[s_]: v=warp(v)
        if s in 'lr' and abs(v[:,0].mean())>1.5 and (v[:,0].mean()>0)!=(s=='l'): print('PARTE?',k,s,v[:,0].mean())
        v,f=simp(v,f,max(120,len(f)*RATE.get(g,.5)))
        out.append(dict(src=s_,key=k,side=s,ro=ro,la=la,g=g,v=v,f=f,n=None,fid='P' if g=='cn' else 'M',vol=None))
pickle.dump(out,open(W+'out/b_z.pkl','wb'));print(len(out),sum(len(r['f']) for r in out))
from collections import Counter
c=Counter()
for r in out:c[r['g']]+=len(r['f'])
print(c)
