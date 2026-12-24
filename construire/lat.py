import pickle,re
W='/home/user/w/'
L={}
for l in open('/home/user/LluisV/z-anatomy/Resources/Translations0.txt',encoding='utf8'):
    p=l.rstrip('\n').split(';')
    if len(p)>1: L[p[0].strip()]=p[1].strip()
names=set()
for f in('NervousSystem100','CardioVascular41'):
    for r in pickle.load(open(W+f'out/{f}.pkl','rb')):
        if r['v'] is None or len(r['f'])<30: continue
        n=re.sub(r"\.(l|r|j|g|t)$",'',r['name'])
        if r['name'].endswith(('.j','.t','.g')): continue
        P=' '.join(r['path'])
        names.add((f[0],n,P.split(' > ')[-1][-60:] if 0 else (r['path'][-1] if r['path'] else '')))
for a in sorted(names): print(a[0],a[1],'|',L.get(a[1],'??'),'|',a[2]) if a[0]=='N' else None
