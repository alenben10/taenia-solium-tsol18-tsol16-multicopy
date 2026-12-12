import pysam, collections
ctg='pathogen_TSM_contig_01408'
ref=pysam.FastaFile('data/reads/ref/tsol_wbps_mt.fa'); seq=ref.fetch(ctg).upper()
comp=str.maketrans('ACGT','TGCA')
def rc(s): return s.translate(comp)[::-1]
def find(k):
    out=[]
    i=seq.find(k)
    while i>=0: out.append('%d+'%(i+1)); i=seq.find(k,i+1)
    r=rc(k); i=seq.find(r)
    while i>=0: out.append('%d-'%(i+1)); i=seq.find(r,i+1)
    return out
for run in ['SRR524725','SRR646564']:
    bam=pysam.AlignmentFile(f'data/reads/bam_family/{run}.family.bam')
    for side,lo,hi in [('L',4600,4625),('L',5050,5075),('L',9195,9215),('R',9225,9245),('L',10745,10765),('R',18085,18099)]:
        clips=[]; mates=collections.Counter(); sat=collections.Counter()
        for r in bam.fetch(ctg,max(0,lo-200),hi+200):
            if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.cigartuples is None: continue
            ct=r.cigartuples; q=r.query_sequence
            if side=='L' and ct[0][0]==4 and ct[0][1]>=20 and lo<=r.reference_start+1<=hi:
                clips.append(q[:ct[0][1]][-30:].upper())
            elif side=='R' and ct[-1][0]==4 and ct[-1][1]>=20 and lo<=r.reference_end<=hi:
                clips.append(q[-ct[-1][1]:][:30].upper())
            else: continue
            if r.has_tag('SA'):
                x=r.get_tag('SA').split(';')[0].split(','); sat[(x[0][-12:],int(x[1])//100*100,x[2])]+=1
            if r.is_paired and not r.mate_is_unmapped and r.next_reference_name!=ctg: mates[r.next_reference_name[-12:]]+=1
        land=collections.Counter()
        for c in clips:
            k=c[-20:] if side=='L' else c[:20]
            f=find(k); land[f[0] if f else 'none']+=1
        ex=collections.Counter(clips).most_common(1)
        print(run,side,lo,'n=%d'%len(clips),'lands:',dict(land.most_common(4)),'SA:',dict(sat.most_common(3)),'mates_other:',dict(mates.most_common(3)),'eg:',ex[0][0] if ex else '')
