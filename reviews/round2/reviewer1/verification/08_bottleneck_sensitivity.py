#!/usr/bin/env python3
"""Reviewer check: how much does the OAF floor (single-linkage join level to the nearest non-cestode unit)
depend on individual bridging units? Minimax (bottleneck) levels from the OAF prototype units to (a) the nearest
non-cestode unit, (b) the nearest non-taeniid cestode unit, on the unit graph of module 10 (unit_edges.tsv.gz),
with successive removal of the cestode unit at the cestode end of the bottleneck edge."""
import gzip, sys, collections
import pandas as pd
E='data/antigen_family/r1/cluster/unit_edges.tsv.gz'
ref=pd.read_csv('data/antigen_family/r1/reference/reference_units.tsv',sep='\t')
proto=set(ref[(ref.ref_class=='OAF')&ref.named_prototype.notna()&(ref.named_prototype.astype(str)!='NA')].ref_unit)
if not proto: proto=set(ref[(ref.ref_class=='OAF')&ref.named_type.notna()].ref_unit)
edges=[]
for i,l in enumerate(gzip.open(E,'rt')):
    if i==0: continue
    a,b,s,_=l.rstrip('\n').split('\t'); edges.append((float(s),a,b))
edges.sort(reverse=True)
NONC=('sman|','smed|','mlig|','hsap|','sscr|'); NTC=('hmic|','mcor|')
def run(removed):
    parent={}
    def find(x):
        while parent.setdefault(x,x)!=x:
            parent[x]=parent[parent[x]]; x=parent[x]
        return x
    flags=collections.defaultdict(lambda:[False,False,False])  # proto, nonc, ntc
    def fl(u):
        return [u in proto, u.startswith(NONC), u.startswith(NTC)]
    res={}
    for s,a,b in edges:
        if a in removed or b in removed: continue
        ra,rb=find(a),find(b)
        if ra==rb: continue
        fa=flags.get(ra) or fl(a); fb=flags.get(rb) or fl(b)
        if ra not in flags: flags[ra]=fl(a)
        if rb not in flags: flags[rb]=fl(b)
        fa,fb=flags[ra],flags[rb]
        if 'nonc' not in res and ((fa[0] and fb[1]) or (fb[0] and fa[1])): res['nonc']=(s,a,b)
        if 'ntc' not in res and ((fa[0] and fb[2]) or (fb[0] and fa[2])): res['ntc']=(s,a,b)
        parent[ra]=rb; flags[rb]=[fa[i] or fb[i] for i in range(3)]
        if len(res)==2: break
    return res
print('n OAF prototype units:',len(proto))
removed=set()
for it in range(6):
    r=run(removed)
    print('removed=%d'%len(removed),'| join to non-cestode: %.1f bits via %s -- %s'%r['nonc'],'| join to non-taeniid cestode: %.1f bits via %s -- %s'%r['ntc'])
    s,a,b=r['nonc']
    # remove the cestode-side unit of the bottleneck edge
    c=[u for u in (a,b) if not u.startswith(NONC)]
    if not c: break
    removed.add(c[0])
