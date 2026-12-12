import pysam, collections
sites=[('pathogen_TSM_contig_01408',2240,'TSOL18 H69Y')]
import csv
for row in csv.DictReader(open('results/read_based/tsol16AB_distinguishing_positions.tsv'),delimiter='\t'):
    pass
for run in ['SRR524725','SRR646564','SRR650708','SRR522869','SRR522868','SRR644531']:
    bam=pysam.AlignmentFile(f'data/reads/bam_family/{run}.family.bam')
    out=[]
    for ctg,pos,lab in sites:
        c=collections.Counter()
        for col in bam.pileup(ctg,pos-1,pos,truncate=True,min_base_quality=13,ignore_orphans=False,max_depth=100000,stepper='nofilter'):
            for pr in col.pileups:
                a=pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or pr.is_del or pr.is_refskip: continue
                c[a.query_sequence[pr.query_position]]+=1
        out.append((lab,dict(c)))
    print(run,out)
