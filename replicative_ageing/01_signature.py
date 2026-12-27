"""Late-passage signature: discovery (RNA-seq), validation (arrays), quiescence, enrichment."""
from lib import *
import pickle
S_='MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8 HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA'.split()
def paired(Y,pairs):
    d=pd.DataFrame({i:Y[b].mean(axis=1)-Y[a].mean(axis=1) for i,(b,a) in enumerate(pairs)});return d.mean(axis=1)
def diff(Y,b,a):return Y[b].mean(axis=1)-Y[a].mean(axis=1)
P={}
Y=E['GSE276163'];P['GSE276163']=paired(Y,[([f'D{i}_p15' if i<4 else f'D{i}_p10'],[f'D{i}_p5']) for i in range(1,7)])
Y=E['GSE178514'];P['GSE178514']=paired(Y,[([f'D{i}_p12'],[f'D{i}_p4']) for i in (393,411,413)])
Y=E['GSE137186'];P['GSE137186']=paired(Y,[([f'PN{i}_p15'],[f'PN{i}_p1']) for i in (241,242,251,264)])
Y=E['GSE291956'];P['GSE291956']=paired(Y,[([f'D{i}_p6',f'D{i}_p7'],[f'D{i}_p1',f'D{i}_p2']) for i in (1,2,3)])
Y=E['GSE333770'];P['GSE333770']=diff(Y,[f'O-{i}_Count' for i in (1,2,3)],c(Y,'^Y-'))
Y=E['GSE332751'];P['GSE332751']=diff(Y,c(Y,'P12_'),c(Y,'P2_'))
Y=E['GSE233634'];P['GSE233634']=diff(Y,c(Y,'P12_'),c(Y,'P3_'))
V={}
Y=E['GSE37067'];V['GSE37067']=paired(Y,[([f'BM MSC{i}_late'],[f'BM MSC{i}_early']) for i in (1,2,3)])
Y=E['GSE119987'];q=lambda d:sorted([x for x in Y if x.startswith(d+'_p')],key=lambda x:int(x.split('_p')[1]));V['GSE119987']=paired(Y,[(q(d)[-2:],q(d)[:2]) for d in dict.fromkeys(x.split('_p')[0] for x in Y)]);print('119987 lines',{d:len(q(d)) for d in dict.fromkeys(x.split('_p')[0] for x in Y)})
Y=E['GSE56530'];V['GSE56530']=paired(Y,[(c(Y,f'{t}_S_D{d}_'),c(Y,f'{t}_Y_D{d}_')) for t in ('T1','T2') for d in (1,2)])
Y=E['GSE149171'];V['GSE149171']=diff(Y,c(Y,'Late'),c(Y,'Early'))
Y=E['GSE139669'];V['GSE139669']=paired(Y,[(c(Y,f'_{l}_passage (15|16)'),c(Y,f'_{l}_passage [56]$')) for l in ('Yub622','hMSC')])
Q={}
Y=E['GSE287058']
for l,n in (('BJ','BJ'),('IH','IMR90 20% O2'),('IL','IMR90 low O2'),('PA','Preadipocyte')):
    for k,m in (('C','contact'),('S','serum withdrawal')):Q[f'{n}, {m}']=diff(Y,c(Y,'^'+l+k),c(Y,'^'+l+'P'))
Y=E['GSE227766'];Q['GSE227766, contact']=diff(Y,c(Y,'^Q'),['C1','C2']);SN={'IR':diff(Y,c(Y,'^IR'),['C1','C2']),'Etoposide':diff(Y,c(Y,'^E'),['C1','C2'])}
P,V,Q,SN=map(pd.DataFrame,(P,V,Q,SN))
cc={k:cam(T[k],S_) for T in (P,V,Q,SN) for k in T};pr=pd.DataFrame(cc,index=['n','effect','se','p']).T;print('proliferation\n',pr.round(3).to_string())
disc=[k for k in P if pr.effect[k]<0 and pr.p[k]<.05];print('discovery cohorts',disc)
def sig(T,thr=.4,frac=.8,seed=0,perm=200):
    T=T[T.notna().sum(axis=1)>=len(T.columns)];n=int(np.ceil(frac*T.shape[1]));u=T.index[((T>thr).sum(axis=1)>=n)&(T.median(axis=1)>0)];d=T.index[((T<-thr).sum(axis=1)>=n)];rng=np.random.default_rng(seed);v=T.values;z=[]
    for _ in range(perm):
        w=np.column_stack([rng.permutation(v[:,j]) for j in range(v.shape[1])]);z.append([((w>thr).sum(1)>=n).sum(),((w<-thr).sum(1)>=n).sum()])
    return sorted(u),sorted(d),len(T),np.mean(z,0),np.max(z,0)
SIG={};lst={'main':disc,'four':[k for k in disc if k!='GSE333770'],'all7':list(P)};lst.update({'no_'+k:[j for j in disc if j!=k] for k in disc})
for k,x in lst.items():
    U,N,n,m,mx=sig(P[x],frac=.8 if k!='all7' else .7);SIG[k]=(U,N);print(k,x,'genes',n,'up',len(U),'down',len(N),'perm mean',m.round(1),'max',mx)
# strict threshold
U,N,n,m,mx=sig(P[disc],thr=.58);SIG['strict']=(U,N);print('strict',len(U),len(N),m,mx)
U,N=SIG['main']
def two(l):
    a=cam(l,U);b=cam(l,N);return [a[1],a[2],a[3],b[1],b[2],b[3],np.nanmedian(l.reindex(U))-l.median(),np.nanmedian(l.reindex(N))-l.median(),(l.reindex(U).dropna()>0).mean(),(l.reindex(N).dropna()<0).mean(),l.reindex(U).notna().sum(),l.reindex(N).notna().sum()]
cols=['up_eff','up_se','up_p','dn_eff','dn_se','dn_p','up_med','dn_med','up_frac','dn_frac','nU','nN']
r=pd.DataFrame({k:two(T[k]) for T in (P,V,Q,SN) for k in T},index=cols).T;r['type']=['passage RNA-seq']*len(P.columns)+['validation']*len(V.columns)+['quiescence']*len(Q.columns)+['stress senescence']*2;print(r.round(3).to_string());r.to_csv(O+'signature_tests.csv')
for a in ('up','dn'):print('validation meta',a,rem(r[r.type=='validation'][a+'_eff'],r[r.type=='validation'][a+'_se']))
# split by quiescence
qm=Q.median(axis=1);sub={'up, also in quiescence':[g for g in U if qm.get(g,np.nan)>.4],'up, not in quiescence':[g for g in U if qm.get(g,np.nan)<.25],'down, also in quiescence':[g for g in N if qm.get(g,np.nan)<-.4],'down, not in quiescence':[g for g in N if qm.get(g,np.nan)>-.25]};print({k:len(v) for k,v in sub.items()});print('known: ',{k:('U' if k in U else 'N' if k in N else '-') for k in 'CDKN1A CDKN2A CDKN2B LMNB1 IGFBP7 SERPINE1 GDF15 IL6 CCL2 MKI67 HMGB2 TP53INP1 GLB1 IGFBP3'.split()})
print('P of markers\n',P.join(V,how='outer').reindex('CDKN1A CDKN2A CDKN2B LMNB1 IGFBP7 SERPINE1 HMGB2'.split()).round(1).to_string())
# enrichment GO via GSE328274 annotation, universe = genes measured in all discovery cohorts
s=openpyxl.load_workbook(M+'GSE328274/GSE328274_gene.count.matrix.annotation.xlsx',read_only=True).worksheets[0];GO={}
it=s.iter_rows(values_only=True);hd=next(it);iD=[i for i,x in enumerate(hd) if x=='Go description'][0]
for w in it:
    g=sym(str(w[1]));
    if g and isinstance(w[iD],str):
        for t in w[iD].split(';'):GO.setdefault(t.strip(),set()).add(g)
uni=set(P[disc].dropna().index);en=[]
for nm,G in (('up',U),('down',N)):
    for t,x in GO.items():
        x=x&uni
        if 15<=len(x)<=400 and ':' in t:
            k=len(x&set(G))
            if k>2:en.append((nm,t,k,len(x),k/len(x)/(len(G)/len(uni)),stats.hypergeom.sf(k-1,len(uni),len(x),len(G)),'|'.join(sorted(x&set(G)))))
en=pd.DataFrame(en,columns=['list','term','k','size','fold','p','genes']);en['fdr']=en.groupby('list').p.transform(lambda z:mt(z,method='fdr_bh')[1]);en=en.sort_values(['list','p']);en.to_csv(O+'enrichment.csv',index=False)
for nm in ('up','down'):print(en[en.list==nm].head(16)[['term','k','size','fold','fdr']].round(4).to_string())
T=P.join(V,how='outer').join(qm.rename('quiescence_median'),how='outer').join(SN);T.insert(0,'list',['up' if g in set(U) else 'down' if g in set(N) else '' for g in T.index]);T[T.list!=''].sort_values('list').to_csv(O+'signature_genes.csv');pr.to_csv(O+'proliferation_tests.csv')
pickle.dump(dict(P=P,V=V,Q=Q,SN=SN,SIG=SIG,sub=sub,disc=disc,cc=S_),open(O+'sig.pkl','wb'))
