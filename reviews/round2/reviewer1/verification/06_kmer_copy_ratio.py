import sys, numpy as np, collections
S=sys.argv[1]; run=sys.argv[2]
meta={}
for l in open(f'{S}/targets.tsv'):
    k,lab,pos=l.split('\t'); meta[k]=(lab,int(pos))
asm=dict((l.split()[0],int(l.split()[1])) for l in open(f'{S}/asm.counts'))
cnt=dict((l.split()[0],int(l.split()[1])) for l in open(f'{S}/{run}.counts'))
g=collections.defaultdict(list)
busco=collections.defaultdict(list)
for k,(lab,pos) in meta.items():
    a=asm.get(k,0); c=cnt.get(k,0)
    if lab.startswith('BUSCO|'):
        if a==1: busco[lab].append(c)
    else: g[lab].append((pos,a,c))
bm=np.array([np.median(v) for v in busco.values() if len(v)>=20])
allb=np.concatenate([v for v in busco.values()])
base=np.median(allb)
print(run,'BUSCO kmers n=%d median count=%.1f mean=%.1f; per-gene median: median %.1f, 2.5-97.5%% %.2f-%.2f (ratio to base)'%(len(allb),base,allb.mean(),np.median(bm),np.percentile(bm,2.5)/base,np.percentile(bm,97.5)/base))
def summ(name,rows):
    rows=[r for r in rows if r[1]==1]
    if not rows: print('  ',name,'no unique kmers'); return
    c=np.array([r[2] for r in rows])
    print('   %-28s n=%5d  median ratio %.2f  mean %.2f  IQR %.2f-%.2f'%(name,len(c),np.median(c)/base,c.mean()/base,np.percentile(c,25)/base,np.percentile(c,75)/base))
t=g['T18_contig']; U=5363
summ('TSOL18 unit 1-5363',[r for r in t if r[0]<U-25])
summ('  unit 1000-3000 (CDS region)',[r for r in t if 1000<=r[0]<3000])
summ('  unit 0-500',[r for r in t if r[0]<500])
summ('  unit 4600-5338',[r for r in t if 4600<=r[0]<U-25])
summ('flank 5364-9200',[r for r in t if U<=r[0]<9175])
summ('flank 9230-18098',[r for r in t if r[0]>=9230])
for a in range(0,18000,1000):
    rr=[r[2] for r in t if a<=r[0]<a+1000 and r[1]==1]
    print('      %5d-%5d n=%4d ratio %.2f'%(a,a+1000,len(rr),np.median(rr)/base if rr else float('nan')),end=';')
print()
summ('TSOL16 contig',g['T16_contig'])
summ('Tso31 L012 span',g['Tso31_L012_span'])
# junction kmers
je=[c for p,a,c in g['J_end_start']]; print('   junction end->start kmers (asm count should be 0): asm',[a for p,a,c in g['J_end_start']][:5],'read counts median %.0f  ratio %.2f'%(np.median(je),np.median(je)/base), sorted(je))
jf=[c for p,a,c in t if U-20<=p<=U-5]; print('   end->flank spanning kmers: counts median %.0f ratio %.2f'%(np.median(jf),np.median(jf)/base), sorted(jf))
alt=[c for p,a,c in g['T18_site2240_alt']]; ref=[c for p,a,c in t if 2240-25<=p<=2239]
print('   site 2240: alt(Y69) kmers median %.0f; ref(H69) kmers median %.0f; alt frac %.2f; alt ratio %.2f ref ratio %.2f'%(np.median(alt),np.median(ref),np.median(alt)/(np.median(alt)+np.median(ref)),np.median(alt)/base,np.median(ref)/base))
