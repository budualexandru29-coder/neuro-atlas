# Lobulii vermisului pe planurile sagitale din mijloc (|x| < 4,2 mm): fisurile citite pe scanarea de 0,2 mm la x = -3, -1,5, 0, 1,5 si 3 mm, ca linii (y, z) in MNI, de la suprafata spre centrul medular.
# Intre planurile citite liniile se interpoleaza punct cu punct.
import numpy as np,cv2
def _r(l,n=24): # linie reesantionata la n puncte, dupa lungime
    l=np.array(l,float);s=np.r_[0,np.cumsum(np.hypot(*np.diff(l,axis=0).T))];t=np.linspace(0,s[-1],n);return np.c_[np.interp(t,s,l[:,0]),np.interp(t,s,l[:,1])]
XK=np.array([-3,-1.5,0,1.5,3.])
def _t(a,b,c): a,b,c=_r(a),_r(b),_r(c);return np.stack([a,(a+b)/2,b,(b+c)/2,c])
F1=np.stack([_r([(-66.5,-12.5),(-66.3,-17.5),(-64.4,-20.6),(-61,-23.3),(-57.2,-27.5)])]*5) # primara: V | VI
F2=_t([(-79.6,-23.6),(-76,-27),(-74,-29)],[(-78.4,-24),(-75.4,-25.6),(-72.2,-27.9)],[(-79,-24),(-75.5,-26.3),(-72.4,-28)]) # posterioara superioara: VI | crus I
F3=_t([(-80.4,-28.3),(-77.5,-29.3),(-75,-30)],[(-79.4,-28.3),(-76,-27.9),(-73.5,-28.9)],[(-79.2,-28.2),(-76,-29),(-73.8,-29.6)]) # orizontala: crus I | crus II
F4=_t([(-80,-43.6),(-75,-38),(-70.3,-33),(-66.5,-30.8),(-62,-29.6)],[(-79.4,-38.1),(-76,-35.9),(-71.5,-34.2),(-69,-33.6),(-65,-31.3),(-61,-29.5)],[(-80.6,-41.8),(-77.3,-37),(-73.6,-33.2),(-70,-32),(-66,-30.8),(-61.5,-29.3)]) # ansoparamediana: crus II | VIIB
F5=_t([(-73.8,-47),(-74,-41.5),(-71.8,-37),(-70,-32.8)],[(-74.3,-44.4),(-72.8,-40.5),(-69.5,-37.2),(-68.5,-33.4)],[(-74.5,-46),(-76,-41),(-73,-37),(-70.3,-32.2)]) # prebiventera: VIIB | VIIIA
F6=_t([(-67.5,-47),(-66,-41),(-65.3,-36),(-64.3,-32.7),(-61.8,-30)],[(-68.2,-46),(-67,-42),(-65.5,-37.5),(-64.7,-34),(-63.7,-32.4),(-60.8,-29.4)],[(-67.5,-46.6),(-65,-42),(-64,-38),(-63.5,-34),(-61.3,-30)]) # intrabiventera: VIIIA | VIIIB
F7=_t([(-66.3,-46),(-63.5,-42.5),(-61.5,-38),(-59.5,-33),(-58.3,-30)],[(-66.5,-45.7),(-64,-42),(-61.3,-37),(-59.5,-32),(-58.3,-29.5)],[(-66,-44.9),(-64,-41.7),(-62.3,-36.7),(-60.5,-33),(-59,-30)]) # secundara: VIIIB | IX
F9=np.stack([_r(q) for q in([(-66.3,-45.8),(-60.7,-44.5),(-54,-44),(-45,-43.4)],[(-66.4,-46.2),(-63,-46.5),(-59.2,-46.8),(-52.5,-46.8),(-48.9,-45),(-45,-44)],[(-66.5,-45.6),(-60,-45),(-56,-43.3),(-51,-41.6),(-45,-41.3)],[(-66.3,-44.4),(-64.8,-43.3),(-56.2,-36.5),(-53,-35.6),(-47.7,-38.8),(-45,-39)],[(-66,-42),(-65.1,-40.6),(-57,-34.3),(-53.4,-33.8),(-48,-36.5),(-45,-37)])]) # uvula | amigdale
def la(F,x): return np.stack([np.interp(x,XK,F[:,i,k]) for i in range(F.shape[1]) for k in(0,1)]).reshape(-1,2)
def poligoane(x): # lobul -> poligon in (y,z)
    f1,f2,f3,f4,f5,f6,f7,f9=[la(F,x) for F in(F1,F2,F3,F4,F5,F6,F7,F9)];C=np.array([[-58,-28.6]]);j=np.argmin(((f4-f5[-1])**2).sum(1));e=lambda *p:np.array(p,float);R=lambda a:a[::-1]
    return {'VI':np.r_[f1,C,e((-62,-28.3),(-71,-28.4)),R(f2),e((-92,-24),(-92,-6),(-66.6,-6))],'VIIA, crus I':np.r_[f2,R(f3),e((-94,-28.3),(-94,-24))],'VIIA, crus II':np.r_[f3,e((-70,-28.4),(-61,-28.7)),R(f4),e((-96,f4[0,1]),(-96,-28.3))],
        'VIIB':np.r_[f4[:j+1],R(f5),e((f5[0,0],-54),(-96,-54),(-96,f4[0,1]))],'VIIIA':np.r_[f5,f4[j:],R(f6),e((f6[0,0],-50),(f5[0,0],-54))],'VIIIB':np.r_[f6,C,R(f7),e((f7[0,0]-.5,-46.8),(f6[0,0],-50))],
        'IX':np.r_[f7,C,e((-53.4,-28.5),(-43,-28.5),(-43,f9[-1,1])),R(f9)]}
def clase(x,y0,z0,pas,h,w): # harta [z,y] a lobulilor
    M=np.zeros((h,w),np.uint8);k=16
    for i,(n,p) in enumerate(poligoane(x).items()): q=np.round((p-[y0,z0])/pas*k).astype(np.int32);cv2.fillPoly(M,[q],i+1,shift=4)
    return M
NUME=['','VI','VIIA, crus I','VIIA, crus II','VIIB','VIIIA','VIIIB','IX']
def puncte(p): # clasa fiecarui punct (x,y,z)
    r=np.zeros(len(p),np.uint8)
    for x in np.unique(np.round(p[:,0]/.2)):
        t=np.round(p[:,0]/.2)==x;M=clase(float(np.clip(x*.2,-3,3)),-96,-56,.1,500,540);a=np.round((p[t,1]+96)/.1).astype(int);b=np.round((p[t,2]+56)/.1).astype(int);ok=(a>=0)&(a<540)&(b>=0)&(b<500);q=np.zeros(t.sum(),np.uint8);q[ok]=M[b[ok],a[ok]];r[t]=q
    return r
