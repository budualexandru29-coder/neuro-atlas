import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
N=Z('N')
for n in('Vagus nerve (X).r','Vagus nerve (X).l'):
    v=N[n][0]
    for a,b in((900,1100),(1100,1200),(1200,1300),(1300,1400),(1400,1500),(1500,1600)):
        q=v[(v[:,1]>=a)&(v[:,1]<b)]
        if len(q): print(n,a,len(q),q.min(0).round(),q.max(0).round())
# penetrare craniu: varfuri cortex in afara
