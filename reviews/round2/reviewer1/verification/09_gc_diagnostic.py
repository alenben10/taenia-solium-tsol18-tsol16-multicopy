#!/usr/bin/env python3
"""Reviewer check: does the GA IIx excess at the TSOL18 contig follow local GC content?
Depth ratio (BUSCO baseline of depth_headlines.md) per 500-bp window of contig_01408 in SRR524725 (GA IIx)
and SRR646564 (Peru HiSeq PE); Spearman correlation of the between-library ratio with window GC."""
import pysam, numpy as np
from scipy.stats import spearmanr, binomtest
ctg='pathogen_TSM_contig_01408'; W=500
s=pysam.FastaFile('data/reads/ref/tsol_wbps_mt.fa').fetch(ctg).upper(); L=len(s)
base={'SRR524725':32.2,'SRR646564':21.4}
prof={}
for run,b in base.items():
    bam=pysam.AlignmentFile(f'data/reads/bam_family/{run}.family.bam'); cov=np.zeros(L)
    for r in bam.fetch(ctg):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        for a,e in r.get_blocks(): cov[a:e]+=1
    prof[run]=np.array([cov[i:i+W].mean()/b for i in range(0,L-W+1,W)])
gc=np.array([(s[i:i+W].count('G')+s[i:i+W].count('C'))/W for i in range(0,L-W+1,W)])
ratio=prof['SRR524725']/prof['SRR646564']
print('window_start\tGC\tGAIIx\tPeruPE\tGAIIx/PeruPE')
for i,(g,a,b,r) in enumerate(zip(gc,prof['SRR524725'],prof['SRR646564'],ratio)): print(f'{i*W}\t{g:.2f}\t{a:.2f}\t{b:.2f}\t{r:.2f}')
print('Spearman GC vs ratio, all windows:',spearmanr(gc,ratio))
u=np.arange(len(gc))*W<5000
print('Spearman within unit (0-5 kb):',spearmanr(gc[u],ratio[u]),' flank only:',spearmanr(gc[~u],ratio[~u]))
print('Y69 pooled Peru 44/159: P(1 of 4)=%.3f  P(1 of 5)=%.3f ; P(0/15 | 0.25)=%.4f'%(binomtest(44,159,0.25).pvalue,binomtest(44,159,0.2).pvalue,0.75**15))
