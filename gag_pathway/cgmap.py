import gzip,csv,sys
src=sys.argv[1]; out=sys.argv[2]
f=gzip.open(src,'rt',encoding='latin-1')
for _ in range(7): f.readline()
r=csv.reader(f); hdr=next(r)
i=lambda n: hdr.index(n)
cN,cG,cGr,cEnh,cRel=i('Name'),i('UCSC_RefGene_Name'),i('UCSC_RefGene_Group'),i('Enhancer'),i('Relation_to_UCSC_CpG_Island')
w=csv.writer(open(out,'w',newline='')); w.writerow(['cg','gene','region','enhancer','island'])
n=0
for row in r:
    if len(row)<=cRel or not row[cN].startswith('cg'): continue
    gs=row[cG].split(';'); gr=row[cGr].split(';')
    if not gs or gs[0]=='': continue
    seen=set()
    for g,p in zip(gs,gr):
        if (g,p) in seen: continue
        seen.add((g,p))
        w.writerow([row[cN],g,p,'1' if row[cEnh]=='TRUE' else '0',row[cRel]])
    n+=1
print('probes',n)
