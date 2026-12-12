import sys, numpy as np, collections
S=sys.argv[1]
names={}
for l in open(f'{S}/junc.fa'):
    if l[0]=='>': n=l[1:].strip()
    else: names[l.strip()]=n
comp=str.maketrans('ACGT','TGCA')
def canon(k):
    r=k.translate(comp)[::-1]; return min(k,r)
cn={canon(k):n for k,n in names.items()}
for run,base in (('SRR646564',16.0),('SRR524725',22.0)):
    g=collections.defaultdict(list)
    cnt=dict((l.split()[0],int(l.split()[1])) for l in open(f'{S}/{run}.junc.counts'))
    for k,n in cn.items(): g[n.split('|')[0]].append(cnt.get(k,0))
    print(run)
    for n,v in g.items(): print('   %-28s kmers=%2d median=%5.1f ratio=%.2f  (%s)'%(n,len(v),np.median(v),np.median(v)/base,','.join(map(str,sorted(v)))))
