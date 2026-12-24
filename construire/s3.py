import sys,re,urllib.request,urllib.parse,html
def ls(b,p,d='',n=1000):
    out=[];tok=None
    while len(out)<n:
        q={'list-type':'2','prefix':p,'max-keys':'1000'}
        if d:q['delimiter']=d
        if tok:q['continuation-token']=tok
        t=urllib.request.urlopen(f'https://{"s3.us-west-2" if b=="openneuro-derivatives" else "s3"}.amazonaws.com/{b}/?'+urllib.parse.urlencode(q),timeout=40).read().decode()
        out+=[(int(s)/1e6,html.unescape(k)) for k,s in re.findall(r'<Key>(.*?)</Key>.*?<Size>(\d+)</Size>',t)]+[(0,html.unescape(x)) for x in re.findall(r'<CommonPrefixes><Prefix>(.*?)</Prefix>',t)]
        m=re.search(r'<NextContinuationToken>(.*?)<',t);tok=html.unescape(m[1]) if m else None
        if not tok:break
    return out
if __name__=='__main__':
    for s,k in ls(sys.argv[1],sys.argv[2],sys.argv[3] if len(sys.argv)>3 else '',int(sys.argv[4]) if len(sys.argv)>4 else 1000): print(round(s,2),k)
