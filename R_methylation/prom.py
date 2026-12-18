import gzip,sys,collections
# protein-coding gene TSS +/-1kb on primary assembly
prom={}
with gzip.open('GCF_000001405.25_GRCh37.p13_feature_table.txt.gz','rt') as f:
    h=f.readline()
    for ln in f:
        p=ln.rstrip('\n').split('\t')
        if p[0]!='gene' or p[1]!='protein_coding' or p[3]!='Primary Assembly' or p[4]!='chromosome': continue
        ch,st,en,sd,sym=p[5],int(p[7]),int(p[8]),p[9],p[14]
        if not sym: continue
        tss= st if sd=='+' else en
        prom.setdefault(sym,('chr'+ch,tss))
print('promoters:',len(prom),file=sys.stderr)
genes=sorted(prom); gi={g:i for i,g in enumerate(genes)}
BIN=2000
bins=collections.defaultdict(list)
W=1000
for g in genes:
    ch,t=prom[g]; a,b=t-W,t+W
    for k in range(a//BIN,b//BIN+1): bins[(ch,k)].append((a,b,gi[g]))
tot=[0.0]*len(genes); cnt=[0]*len(genes)
fn=sys.argv[1]
with gzip.open(fn,'rt') as f:
    for ln in f:
        if ln[0]!='c': continue
        p=ln.split('\t')
        try: pos=int(p[1]); v=float(p[3])
        except: continue
        for a,b,idx in bins.get((p[0],pos//BIN),()):
            if a<=pos<=b: tot[idx]+=v; cnt[idx]+=1
out=sys.argv[2]
with open(out,'w') as o:
    for i,g in enumerate(genes):
        if cnt[i]>=5: o.write('%s\t%.4f\t%d\n'%(g,tot[i]/cnt[i],cnt[i]))
print(fn,'genes with >=5 CpGs:',sum(1 for c in cnt if c>=5),file=sys.stderr)
