import pysam, collections, numpy as np
ctg='pathogen_TSM_contig_01408'; L=18098
base={'SRR524725':32.2,'SRR646564':21.4,'SRR650708':15.4,'SRR522869':9.25}
for run in base:
    bam=pysam.AlignmentFile(f'data/reads/bam_family/{run}.family.bam')
    cov=np.zeros(L); lc=collections.Counter(); rcl=collections.Counter(); sa=collections.Counter()
    mq0=np.zeros(L)
    for r in bam.fetch(ctg):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        for a,b in r.get_blocks(): cov[a:b]+=1
        if r.mapping_quality==0:
            for a,b in r.get_blocks(): mq0[a:b]+=1
        ct=r.cigartuples
        if ct[0][0]==4 and ct[0][1]>=20: lc[r.reference_start+1]+=1
        if ct[-1][0]==4 and ct[-1][1]>=20: rcl[r.reference_end]+=1
    w=500
    prof=[cov[i:i+w].mean()/base[run] for i in range(0,L-w+1,w)]
    print(run,'ratio per 500bp:',' '.join('%.1f'%x for x in prof))
    print('   mq0 frac per 1kb:',' '.join('%.2f'%(mq0[i:i+1000].sum()/max(1,cov[i:i+1000].sum())) for i in range(0,L,1000)))
    def clus(c):
        out=collections.Counter()
        for p,n in c.items(): out[(p//10)*10]+=n
        return [(p,n) for p,n in sorted(out.items()) if n>=4]
    print('   left-clip clusters(pos,n>=4):',clus(lc))
    print('   right-clip clusters:',clus(rcl))
