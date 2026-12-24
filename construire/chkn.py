import pickle,re
W='/home/user/w/'
F={'N':'NervousSystem100','V':'CardioVascular41','K':'SkeletalSystem100','G':'VisceralSystem100'}
S={k:{r['name'] for r in pickle.load(open(W+f'out/{f}.pkl','rb')) if r['v'] is not None and len(r['f'])>30} for k,f in F.items()}
used=set()
for l in open(W+'scripts/names2.txt',encoding='utf8'):
    if l[0]=='#':continue
    p=l.rstrip('\n').split('|'); assert len(p)==5,l
    if p[0]=='R' or p[1][0]=='@':continue
    for k in p[1].split(','):
        m=[n for n in S[p[0]] if re.sub(r'\.(l|r)$','',n)==k]; used|=set(m)
        if not m: print('MISSING',l.strip())
print([n for n in sorted(S['N']-used) if not n.endswith(('.j','.r')) and not re.search('gyr|sulc',n)])
