import pysam, csv, sys, collections
K=25
ref=pysam.FastaFile('data/reads/ref/tsol_wbps_mt.fa')
out=open(sys.argv[1],'w'); meta=open(sys.argv[2],'w')
comp=str.maketrans('ACGT','TGCA')
def canon(k):
    r=k.translate(comp)[::-1]; return min(k,r)
seen={}
def add(label,seq,step=1):
    seq=seq.upper()
    for i in range(0,len(seq)-K+1,step):
        k=seq[i:i+K]
        if set(k)-set('ACGT'): continue
        c=canon(k)
        if c in seen: 
            seen[c]=None; continue   # shared between labels/positions -> drop
        seen[c]=(label,i)
n=0
feat=collections.Counter()
for row in csv.DictReader(open('results/read_based/targets.tsv'),delimiter='\t'):
    if row['class']=='busco10_single' and row['feature_type']=='CDS_union':
        for b in row['blocks'].split(';'):
            a,e=map(int,b.split('-'))
            add('BUSCO|'+row['parent'],ref.fetch(row['contig'],a,e),step=5)
        n+=1
    feat[(row['class'],row['feature_type'])]+=1
print('busco genes',n, file=sys.stderr)
c18='pathogen_TSM_contig_01408'; s=ref.fetch(c18).upper(); U=5363
add('T18_contig',s)
add('T16_contig',ref.fetch('pathogen_TSM_contig_02541'))
# junctions
add('J_end_start',s[U-(K-5):U]+s[1:1+(K-5)])

# H69Y site (1-based 2240)
p=2240-1
for alt,lab in (('T' if s[p]=='C' else '?','T18_site2240_alt'),):
    w=s[p-(K-1):p]+alt+s[p+1:p+K]
    add(lab,w)
# Tso31 L012 and control single-copy family contig 00794 array window
for row in csv.DictReader(open('results/read_based/targets.tsv'),delimiter='\t'):
    if row['parent']=='tsol_wbps:L012' and row['feature_type']=='gene_span':
        add('Tso31_L012_span',ref.fetch(row['contig'],int(row['start0']),int(row['end'])))
for c,(v) in seen.items():
    if v is None: continue
    out.write('>%s|%d\n%s\n'%(v[0],v[1],c)); meta.write('%s\t%s\t%d\n'%(c,v[0],v[1]))
