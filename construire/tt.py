import sys;sys.path.insert(0,'/home/user/w/scripts')
import mat4
r=mat4.read('/home/user/data-others/tract/human.tt.gz')
for k,v in r.items(): print(k,v.shape,v.dtype,v[:16] if v.size<200 or v.ndim==1 else '')
for k in('report','parameter_id'): 
    if k in r: print(k,bytes(r[k].astype('uint8'))[:800])
