# Cat de inchis este interiorul fiecarei structuri pe imaginea sectiunilor (percentila 3, la peste 0,8 mm de margine) -> prag_imagine.json. Structurile al caror interior nu coboara la semnalul lichidului nu pot avea pixeli atat de inchisi.
import json,gzip,os,numpy as np;from PIL import Image;from multiprocessing import Pool;from scipy.ndimage import distance_transform_edt as edt
D='/home/user/w/site/data/';ID=['']+[s['id'] for s in json.load(open(D+'atlas.json'))['structuri']]
def una(n):
    B=np.frombuffer(gzip.decompress(open(f'{D}sectiuni/{n}','rb').read()),np.uint8);w,h,k=(int(q) for q in B[:6].view('<u2'));l=B[6:6+2*k].view('<u2')[np.bitwise_xor.accumulate(B[6+2*k:].reshape(h,w),0)];im=np.asarray(Image.open(f'{D}sectiuni/{n[:-4]}.webp').convert('L').resize((w,h),Image.BOX));e=np.zeros(l.shape,bool);e[1:]|=l[1:]!=l[:-1];e[:-1]|=l[1:]!=l[:-1];e[:,1:]|=l[:,1:]!=l[:,:-1];e[:,:-1]|=l[:,1:]!=l[:,:-1];m=(edt(~e)>=3)&(l>0);q=l[m].astype(np.int64)*256+im[m];return np.bincount(q,minlength=0)
if __name__=='__main__':
    H=np.zeros((len(ID)+1)*256,np.int64)
    with Pool(4) as p:
        for c in p.imap_unordered(una,[n for n in os.listdir(D+'sectiuni') if n.endswith('.bin')],chunksize=8): H[:len(c)]+=c
    H=H.reshape(-1,256);o={}
    for i,k in enumerate(ID):
        if i and H[i].sum()>=60: o[k]=[int((np.cumsum(H[i])>=f*H[i].sum()).argmax()) for f in(.03,.5)]
    json.dump(o,open('/home/user/w/scripts/prag_imagine.json','w'),indent=0);print(len(o));v=sorted(o.items(),key=lambda q:q[1])
    print('inchise',len([1 for k,q in v if q[0]<=45]));print(' '.join(f'{k}:{a}/{b}' for k,(a,b) in v if 24<a<=70))
