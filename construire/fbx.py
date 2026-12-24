import struct,zlib,numpy as np,sys,math
def load(path):
    b=open(path,'rb').read(); ver=struct.unpack_from('<I',b,23)[0]; big=ver>=7500
    H=struct.Struct('<QQQB' if big else '<IIIB'); AT={'f':'<f4','d':'<f8','i':'<i4','l':'<i8','b':'u1','c':'u1'}
    def props(o,n):
        r=[]
        for _ in range(n):
            t=chr(b[o]); o+=1
            if t in AT:
                ln,enc,cl=struct.unpack_from('<III',b,o); o+=12
                if t in 'fdilb' : 
                    d=b[o:o+cl]; o+=cl
                    if enc: d=zlib.decompress(d)
                    r.append(np.frombuffer(d,AT[t],ln))
            elif t=='Y': r.append(struct.unpack_from('<h',b,o)[0]); o+=2
            elif t=='C': r.append(b[o]); o+=1
            elif t=='I': r.append(struct.unpack_from('<i',b,o)[0]); o+=4
            elif t=='F': r.append(struct.unpack_from('<f',b,o)[0]); o+=4
            elif t=='D': r.append(struct.unpack_from('<d',b,o)[0]); o+=8
            elif t=='L': r.append(struct.unpack_from('<q',b,o)[0]); o+=8
            elif t in 'SR':
                n2=struct.unpack_from('<I',b,o)[0]; o+=4; s=b[o:o+n2]; o+=n2
                r.append(s.decode('utf8','replace') if t=='S' else s)
        return r
    def node(o):
        end,np_,pl,nl=H.unpack_from(b,o)
        if end==0: return None,o+H.size
        o+=H.size; name=b[o:o+nl].decode(); o+=nl; p=props(o,np_); o+=pl; ch=[]
        while o<end:
            c,o=node(o)
            if c is None: break
            ch.append(c)
        return (name,p,ch),end
    o=27; top=[]
    while True:
        c,o=node(o)
        if c is None: break
        top.append(c)
    return top
def eul(r):
    x,y,z=[math.radians(v) for v in r]; cx,sx,cy,sy,cz,sz=math.cos(x),math.sin(x),math.cos(y),math.sin(y),math.cos(z),math.sin(z)
    X=np.array([[1,0,0],[0,cx,-sx],[0,sx,cx]]);Y=np.array([[cy,0,sy],[0,1,0],[-sy,0,cy]]);Z=np.array([[cz,-sz,0],[sz,cz,0],[0,0,1]])
    return Z@Y@X
def M(R=None,t=None):
    m=np.eye(4)
    if R is not None:m[:3,:3]=R
    if t is not None:m[:3,3]=t
    return m
def scene(path):
    top={n[0]:n for n in load(path)}
    ob=top['Objects'][2]; con=top['Connections'][2]
    geo={};mod={}
    for n,p,ch in ob:
        if n=='Geometry': geo[p[0]]={c[0]:c[1][0] for c in ch if c[1]}
        elif n=='Model':
            P={}
            for c in ch:
                if c[0]=='Properties70':
                    for q in c[2]: P[q[1][0]]=q[1][4:]
            mod[p[0]]=dict(name=p[1].split('\x00')[0],type=p[2],P=P)
    par={};g2m={}
    for c in con:
        k,a,bb=c[1][:3]
        if k!='OO':continue
        if a in mod: par[a]=bb
        elif a in geo and bb in mod: g2m.setdefault(bb,a)
    def loc(m):
        P=m['P']; g=lambda k,d:np.array([float(v) for v in P[k][:3]]) if k in P and len(P[k])>=3 else np.array(d,float)
        T=g('Lcl Translation',[0,0,0]);R=g('Lcl Rotation',[0,0,0]);S=g('Lcl Scaling',[1,1,1]);pre=g('PreRotation',[0,0,0]);post=g('PostRotation',[0,0,0])
        Rp=g('RotationPivot',[0,0,0]);Ro=g('RotationOffset',[0,0,0]);Sp=g('ScalingPivot',[0,0,0]);So=g('ScalingOffset',[0,0,0])
        return M(t=T)@M(t=Ro)@M(t=Rp)@M(eul(pre))@M(eul(R))@np.linalg.inv(M(eul(post)))@M(t=-Rp)@M(t=So)@M(t=Sp)@M(np.diag(S))@M(t=-Sp)
    def geom(m):
        P=m['P']; g=lambda k,d:np.array([float(v) for v in P[k][:3]]) if k in P else np.array(d,float)
        return M(t=g('GeometricTranslation',[0,0,0]))@M(eul(g('GeometricRotation',[0,0,0])))@M(np.diag(g('GeometricScaling',[1,1,1])))
    W={}
    def world(i):
        if i not in mod: return np.eye(4)
        if i not in W: W[i]=world(par.get(i,0))@loc(mod[i])
        return W[i]
    out=[]
    for i,m in mod.items():
        path=[];j=par.get(i,0)
        while j in mod: path.append(mod[j]['name']); j=par.get(j,0)
        r=dict(name=m['name'],type=m['type'],path=path[::-1],v=None)
        if i in g2m:
            G=geo[g2m[i]]
            if 'Vertices' in G and 'PolygonVertexIndex' in G:
                v=np.asarray(G['Vertices']).reshape(-1,3); A=world(i)@geom(m)
                r['v']=v@A[:3,:3].T+A[:3,3]
                pi=np.asarray(G['PolygonVertexIndex']); ends=np.where(pi<0)[0]; q=np.where(pi<0,~pi,pi); st=np.r_[0,ends[:-1]+1]; n=ends-st+1
                f=[]
                for k in range(3,n.max()+1 if len(n) else 3):
                    s=st[n==k]
                    for a in range(1,k-1): 
                        if len(s): f.append(np.c_[q[s],q[s+a],q[s+a+1]])
                r['f']=np.concatenate(f) if f else np.zeros((0,3),int)
                if np.linalg.det(A[:3,:3])<0: r['f']=r['f'][:,::-1]
        out.append(r)
    return out
