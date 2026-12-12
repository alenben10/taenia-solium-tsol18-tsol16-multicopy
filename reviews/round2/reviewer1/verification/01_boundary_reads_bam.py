import pysam, sys, collections
ref=pysam.FastaFile('data/reads/ref/tsol_wbps_mt.fa')
ctg='pathogen_TSM_contig_01408'; U=5363
seq=ref.fetch(ctg)
ustart=seq[0:60].upper(); uend=seq[U-60:U].upper(); flank=seq[U:U+60].upper()
def rc(s):
    import str as _s
comp=str.maketrans('ACGTN','TGCAN')
def match(a,b):
    n=min(len(a),len(b)); 
    if n==0: return 0
    return sum(1 for x,y in zip(a[:n],b[:n]) if x==y)/n
M=20
for run in ['SRR524725','SRR646564','SRR650708','SRR522869','SRR522868','SRR644531']:
    bam=pysam.AlignmentFile(f'data/reads/bam_family/{run}.family.bam')
    res=collections.Counter(); names=collections.defaultdict(set)
    for r in bam.fetch(ctg,0,U+200):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        ct=r.cigartuples; q=r.query_sequence
        # continuous across U|U+1 (0-based: positions U-1 and U)
        if r.reference_start<=U-M and r.reference_end>=U+M:
            # ensure no big clip; count
            res['C_unit_to_flank']+=1; names['C'].add(r.query_name)
        # right clip at U (reference_end==U) 
        if ct[-1][0]==4 and ct[-1][1]>=M and abs(r.reference_end-U)<=1 and (r.reference_end-r.reference_start)>=M:
            clip=q[-ct[-1][1]:].upper()
            # unit start begins at pos 2 (index1); allow offset
            best=max(match(clip,seq[o:o+60].upper()) for o in (0,1,2))
            bf=match(clip,flank)
            if best>=0.9: res['J_right_clip_to_unit_start']+=1; names['J'].add(r.query_name)
            else: res['X_right_clip_other']+=1; names['Xr'].add(r.query_name); 
        # left clip at contig start
        if ct[0][0]==4 and ct[0][1]>=M and r.reference_start<=1 and (r.reference_end-r.reference_start)>=M:
            clip=q[:ct[0][1]].upper()
            best=max(match(clip[::-1],seq[U-60-o:U-o].upper()[::-1]) for o in (0,1,2))
            if best>=0.9: res['J_left_clip_from_unit_end']+=1; names['J'].add(r.query_name)
            else: res['X_left_clip_other']+=1; names['Xl'].add(r.query_name)
    # depth either side
    def md(a,b):
        cov=bam.count_coverage(ctg,a,b,quality_threshold=0,read_callback=lambda r: not(r.is_secondary or r.is_supplementary or r.is_duplicate))
        import numpy as np
        return float(np.sum(cov)/ (b-a))
    d_unit=md(500,4800); d_fl=md(U+300,U+3000); d_fl2=md(U+3000,18000)
    J=len(names['J']); C=len(names['C']); Xr=len(names['Xr']); Xl=len(names['Xl'])
    print(run, dict(res), 'uniqJ',J,'C',C,'Xr',Xr,'Xl',Xl, 'depth unit %.1f flank(5.7-8.4k) %.1f flank(8.4-18k) %.1f'%(d_unit,d_fl,d_fl2))
