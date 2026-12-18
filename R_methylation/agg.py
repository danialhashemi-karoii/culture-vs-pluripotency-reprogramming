import gzip,sys,collections,csv
prom={}
with gzip.open('dl/GCF_000001405.40_GRCh38.p14_feature_table.txt.gz','rt') as f:
    f.readline()
    for ln in f:
        p=ln.rstrip('\n').split('\t')
        if len(p)<15 or p[0]!='gene' or p[1]!='protein_coding' or p[3]!='Primary Assembly' or p[4]!='chromosome': continue
        ch,st,en,sd,sym=p[5],int(p[7]),int(p[8]),p[9],p[14]
        if not sym or sym in prom: continue
        prom[sym]=('chr'+ch, st if sd=='+' else en)
genes=sorted(prom); gi={g:i for i,g in enumerate(genes)}
print('promoters:',len(genes),file=sys.stderr)
W=1000
win=collections.defaultdict(list)   # (chr, start//400) -> gene idx list
for g in genes:
    ch,t=prom[g]
    for s in range((t-W)//400*400, t+W+400, 400):
        win[(ch,s)].append(gi[g])
NS=20
agg=[[0.0]*NS for _ in range(len(genes))]
nwin=[0]*len(genes)
tot=[0.0]*NS
with gzip.open('dl/GSE194295_Counts_QSEA_hPL_vs_FBS.csv.gz','rt') as f:
    r=csv.reader(f); hdr=next(r)
    cols=[i for i,h in enumerate(hdr) if h.endswith('.bam')]
    assert len(cols)==NS, len(cols)
    for row in r:
        v=[float(row[i]) for i in cols]
        for j in range(NS): tot[j]+=v[j]
        ids=win.get((row[1],int(row[2])-1))
        if not ids: continue
        for idx in ids:
            nwin[idx]+=1
            a=agg[idx]
            for j in range(NS): a[j]+=v[j]
with open('promoter_counts.tsv','w') as o:
    o.write('gene\tnwin\t'+'\t'.join(hdr[i] for i in cols)+'\n')
    for i,g in enumerate(genes):
        if nwin[i]>0: o.write(g+'\t%d\t'%nwin[i]+'\t'.join('%.1f'%x for x in agg[i])+'\n')
print('library totals (millions):',[round(t/1e6,1) for t in tot],file=sys.stderr)
