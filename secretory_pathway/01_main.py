"""Paper 3 (early secretory pathway): panel, own arrays, external cohorts, reverse differentiation, proteome.
Usage: python 01_main.py  (paths in CFG; downloads listed in README)"""
import pandas as pd,numpy as np,pickle,gzip,io,glob,os,sqlite3,warnings
from scipy import stats
from statsmodels.stats.multitest import multipletests as mt
warnings.filterwarnings('ignore');pd.set_option('display.width',230,'display.max_rows',400,'display.max_columns',40)
D='inputs/';R='inputs/results/';O='output/'
MOD={
'ER entry and folding':'SEC61A1 SEC61A2 SEC61B SEC61G SEC62 SEC63 SPCS1 SPCS2 SPCS3 SEC11A SEC11C SRP9 SRP14 SRP19 SRP54 SRP68 SRP72 SRPRA SRPRB SSR1 SSR2 SSR3 SSR4 TRAM1 TRAM2 HSPA5 HSP90B1 HYOU1 CALR CANX PDIA3 PDIA4 PDIA6 P4HB ERO1A SDF2L1 DNAJB9 DNAJB11 DNAJC3',
'COPII and ER exit sites':'SAR1A SAR1B SEC23A SEC23B SEC24A SEC24B SEC24C SEC24D SEC13 SEC31A SEC31B SEC16A SEC16B PREB TFG MIA2 MIA3 PEF1 PDCD6 SEC23IP TANGO2 KLHL12',
'COPI and ARF cycle':'COPA COPB1 COPB2 COPG1 COPG2 ARCN1 COPE COPZ1 COPZ2 ARF1 ARF3 ARF4 ARF5 GBF1 ARFGAP1 ARFGAP2 ARFGAP3',
'Cargo receptors':'LMAN1 LMAN2 LMAN2L MCFD2 SURF4 ERGIC1 ERGIC2 ERGIC3 KDELR1 KDELR2 KDELR3 TMED1 TMED2 TMED3 TMED4 TMED5 TMED7 TMED8 TMED9 TMED10 RER1 CNIH1 CNIH4 TMEM115',
'ER-Golgi tethers and SNAREs':'SEC22A SEC22B SEC22C STX5 STX18 GOSR1 GOSR2 BET1 BET1L YKT6 USE1 BNIP1 NAPA NAPG NSF SCFD1 USO1 RAB1A RAB1B RAB2A RAB2B TRAPPC1 TRAPPC2 TRAPPC2L TRAPPC3 TRAPPC4 TRAPPC5 TRAPPC6A TRAPPC6B TRAPPC8 TRAPPC9 TRAPPC10 TRAPPC11 TRAPPC12 TRAPPC13 NBAS RINT1 ZW10',
'Golgi structure':'GOLGA1 GOLGA2 GOLGA3 GOLGA4 GOLGA5 GOLGB1 GORASP1 GORASP2 GCC1 GCC2 TRIP11 TMF1 CUX1 BLZF1 GOLIM4 GOLPH3 GOLPH3L ACBD3 COG1 COG2 COG3 COG4 COG5 COG6 COG7 COG8 RAB6A RAB30 RAB33B YIF1A YIF1B YIPF1 YIPF2 YIPF3 YIPF4 YIPF5 YIPF6 ARFRP1 ARL1',
'Post-Golgi and exocytosis':'AP1B1 AP1G1 AP1G2 AP1M1 AP1S1 AP1S2 AP1S3 GGA1 GGA2 GGA3 CLTA CLTB CLTC EXOC1 EXOC2 EXOC3 EXOC4 EXOC5 EXOC6 EXOC6B EXOC7 EXOC8 RAB3A RAB3B RAB3D RAB8A RAB8B RAB10 RAB11A RAB11B RAB13 RAB27A RAB27B STX2 STX3 STX4 STX6 STX10 STX16 SNAP23 SNAP25 VAMP2 VAMP3 VAMP4 VAMP7 VAMP8 VTI1A VTI1B STXBP1 STXBP2 STXBP3 ARFGEF1 ARFGEF2 TGOLN2 PRKD1 PRKD2 PRKD3 PI4KB ARFIP2',
'Endocytic coat':'AP2A1 AP2A2 AP2B1 AP2M1 AP2S1 DNM2 EPN1 EPN2 EPS15 PICALM FCHO1 FCHO2 AMPH BIN1 HIP1 HIP1R SNX9 SH3GL1 SH3GL2 SYNJ1 DAB2 ITSN1 ITSN2 EPS15L1 AAK1 GAK DNAJC6'}
EARLY=['COPII and ER exit sites','COPI and ARF cycle','Cargo receptors','ER-Golgi tethers and SNAREs','Golgi structure']
g=pd.read_csv(R+'gene_classification.csv').dropna(subset=['gene']).drop_duplicates('gene').set_index('gene')
mod={x:m for m,v in MOD.items() for x in v.split()};G=[x for x in mod if x in g.index];print('panel',len(mod),'measured',len(G),'missing',[x for x in mod if x not in g.index])
CORE=[x for x in G if mod[x] in EARLY];print('early secretory set',len(CORE))
de=pd.read_csv(R+'deg_all_contrasts.csv');T={c:x.drop_duplicates('gene').set_index('gene') for c,x in de.groupby('contrast')};X=pd.read_csv(R+'expression_matrix_rma_symbols.csv.gz',index_col=0);X=X[~X.index.duplicated()]
def cam(t,s,r=.01):
    t=t.dropna();s=[x for x in s if x in t.index];m=len(s);n=len(t)
    if m<5:return m,np.nan,np.nan
    z=pd.Series(stats.norm.ppf((stats.rankdata(t)-.5)/n),index=t.index);a=z[s].mean()-z.drop(s).mean()
    return m,a,2*stats.norm.sf(abs(a)/(z.var()*((1+(m-1)*r)/m+1/(n-m)))**.5)
# Reactome sets as an external definition
q=sqlite3.connect(D+'rdb/reactome.db/inst/extdata/reactome.sqlite');tb=[r[0] for r in q.execute("select name from sqlite_master where type='table'")]
p2=pd.read_sql('select * from pathway2gene',q);pn=pd.read_sql('select * from pathway2name',q);p2.columns=['id','gene'];pn.columns=['id','name'];h=pd.read_csv(D+'hgnc.txt',sep='\t',dtype=str);e2s=dict(zip(h.entrez_id,h.symbol))
pn=pn[pn.name.str.startswith('Homo sapiens: ')];pn['name']=pn.name.str[14:];nm=dict(zip(pn.id,pn.name));p2=p2[p2.id.isin(nm)];p2['s']=p2.gene.astype(str).map(e2s);RS={}
for k,w in p2.dropna().groupby('id'):RS[nm[k]]=sorted(set(w.s)&set(g.index))
RN=['ER to Golgi Anterograde Transport','COPII-mediated vesicle transport','COPI-mediated anterograde transport','COPI-dependent Golgi-to-ER retrograde traffic','Intra-Golgi and retrograde Golgi-to-ER traffic','Collagen biosynthesis and modifying enzymes','Asparagine N-linked glycosylation','Clathrin-mediated endocytosis','Mitochondrial translation','Extracellular matrix organization'];print({k:len(RS.get(k,[])) for k in RN})
SETS={**{m:[x for x in G if mod[x]==m] for m in MOD},'Early secretory pathway (all)':CORE,**{'Reactome: '+k:RS[k] for k in RN if k in RS}}
# --- external cohorts
sy=lambda d:d[~d.index.duplicated()]
t=pd.read_csv(D+'a.gz',encoding='utf-8-sig').drop_duplicates('Geneid').set_index('Geneid').iloc[:,2:];TC=np.log2(t[t.max(axis=1)>1]+1)
c1=pd.read_csv(D+'c.gz',sep='\t').drop(columns='EnsemblID').dropna().drop_duplicates('Symbols').set_index('Symbols').apply(pd.to_numeric,errors='coerce').dropna();c1=np.log2(c1/c1.sum()*1e6+1);c1=c1[c1.max(axis=1)>1]
raw=gzip.open(D+'e2.gz','rt').read();ti=[x.strip('"') for x in [l for l in raw.split('\n') if l.startswith('!Sample_title')][0].split('\t')[1:]]
e=pd.read_csv(io.StringIO(raw.split('!series_matrix_table_begin\n')[1].split('!series_matrix_table_end')[0]),sep='\t',index_col=0);e.columns=ti
an=pd.read_csv(io.StringIO(gzip.open(D+'an.gz','rt').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0]),sep='\t',usecols=['ID','Gene symbol'],dtype=str,quoting=3).dropna().set_index('ID')['Gene symbol']
e=e[e.index.isin(an.index)];e.insert(0,'s',an.reindex(e.index));e['m']=e[ti].mean(axis=1);e=e.sort_values('m',ascending=False).drop_duplicates('s').set_index('s')[ti]
F={}
for f in sorted(glob.glob(D+'x698/*FPKM*')):
    w=pd.read_csv(f,sep='\t');F['_'.join(os.path.basename(f).split('_')[1:]).split('_FPKM')[0]]=w.groupby('gene_name' if 'gene_name' in w else 'gene')[w.columns[2]].sum()  # day 0-5 files use gene/pos columns
F=pd.DataFrame(F).dropna();F=F/F.sum()*1e6;F=np.log2(F[F.max(axis=1)>1]+1);print('GSE224698',F.shape)
A=pd.read_csv(D+'f658.gz',index_col=0);A=A.groupby(level=0).sum();A=A/A.sum()*1e6;A=np.log2(A[A.max(axis=1)>1]+1)
M={}
for f in sorted(glob.glob(D+'x128/*')):
    w=pd.read_csv(f,sep='\t',index_col=0);M['_'.join(os.path.basename(f).split('_')[1:])[:-7]]=w.iloc[:,0].groupby(level=0).sum()
M=pd.DataFrame(M);M=M/M.sum()*1e6;M=np.log2(M[M.max(axis=1)>1]+1);print('GSE206128',M.shape)
c=lambda Y,k:[x for x in Y.columns if k in x]
fb698=[x for x in F if x.endswith('_day0')];ip698=[x for x in F if x.startswith('Primed') and 'iPSC' in x];ads=[x for x in A if 'ADSC' in x];cip=[x for x in A if 'CiPS' in x];mscr=[x for x in M if 'MSC' in x];ipr=[x for x in M if 'iPSC' in x and 'MSC' not in x]
CP={'BJ, OSKM (GSE310818)':(TC,c(TC,'BJ_FB'),c(TC,'BJ_iPSC')),'PUS7-mutant FB (GSE310818)':(TC,[x for x in TC if x.startswith('P_FB')],[x for x in TC if x.startswith('P_iPSC')]),
'BJ, OSKM (GSE242158)':(c1,[x for x in c1 if x.startswith('BJ')],c(c1,'OSKM_')),'Dermal FB, Sendai (GSE224698)':(F,fb698,ip698),'Adipose MSC, chemical (GSE264658)':(A,ads,cip),
'Menstrual MSC (GSE139085)':(e,c(e,'menstrual'),c(e,'iPS_')),'BM-MSC (GSE139085)':(e,c(e,'bone marrow'),c(e,'iPS_')),'Dermal FB (GSE139085)':(e,c(e,'dermal'),c(e,'iPS_')),'iPSC to MSC, reversed sign (GSE206128)':(M,mscr,ipr)}
print({k:(len(a),len(b)) for k,(Y,a,b) in CP.items()})
def mod_t(Y,b,a):
    d=Y[b].mean(axis=1)-Y[a].mean(axis=1);v=(Y[b].var(axis=1)*(len(b)-1)+Y[a].var(axis=1)*(len(a)-1))/(len(a)+len(b)-2);s=np.sqrt(v);return d,d/((s+s.median())*np.sqrt(1/len(a)+1/len(b)))
L={};TT={c_:x['t'] for c_,x in T.items()};own=list(T)
for k,(Y,a,b) in CP.items():L[k],TT[k]=mod_t(Y,b,a)
L=pd.DataFrame(L);rows=[]
for s,v in SETS.items():
    for k,tt in TT.items():
        m,a,p=cam(tt,v);fc=(T[k].logFC if k in T else L[k]).reindex(v).dropna();rows.append((s,m,k,a,p,fc.median(),(fc<0).mean()))
W=pd.DataFrame(rows,columns='set n contrast effect p median_lfc frac_down'.split());W['fdr']=W.groupby('contrast').p.transform(lambda p:mt(p,method='fdr_bh')[1])
print(W.pivot(index='set',columns='contrast',values='effect')[own+list(CP)].round(2).T.to_string());print(W.pivot(index='set',columns='contrast',values='fdr')[own+list(CP)].T.map(lambda x:'%.1e'%x).to_string());W.to_csv(O+'module_tests.csv',index=False)
# sensitivity without MEM4 / vs hPL / LA only
I=[x for x in X if x.startswith('hIPSC')];S=c(X,'MSC');S=[x for x in X if x.startswith('MSC')];Me=[x for x in X if x.startswith('MEM')];H=[x for x in X if x.startswith('hPL')]
for k,(b,a) in {'iPSC v MEM noMEM4':(I,[x for x in Me if x!='MEM4']),'iPSC v hPL':(I,H),'iPSC v MSC LA only':([x for x in I if '5-2' not in x],[x for x in S if 'BM' not in x]),'MEM noMEM4 v MSC':([x for x in Me if x!='MEM4'],S)}.items():print(k,{s:tuple(float('%.2g'%z) for z in cam(mod_t(X,b,a)[1],SETS[s])[1:]) for s in EARLY+['Early secretory pathway (all)']})
for r in (.01,.05,.1):print('corr',r,{k:'%.1e'%cam(TT[k],CORE,r)[2] for k in ['iPSC_vs_MSC','iPSC_vs_MEM','MEM_vs_MSC','hPL_vs_MSC']+list(CP)})
# gene level
P=g.copy();P['module']=pd.Series(mod);P['lfc_hPL']=T['hPL_vs_MSC'].logFC;P['fdr_hPL']=T['hPL_vs_MSC']['adj.P.Val'];P=pd.concat([P,L.add_prefix('ext_')],axis=1).loc[g.index]
Sx=np.sign(L.reindex(g.index)).mul(np.sign(g.lfc_iPSCvMEM),axis=0);P['n_ext']=L.reindex(g.index).notna().sum(axis=1);P['n_conc']=(Sx>0).sum(axis=1)
ct=pd.crosstab(P.module,[P.fdr_iPSCvMEM<.05,np.sign(P.lfc_iPSCvMEM)]);print(ct.to_string())
sg=lambda s:P.loc[s][P.loc[s].fdr_iPSCvMEM<.05]
for n,s in (('core',CORE),('all',list(P.index))):
    w=sg(s);w=w[w.n_ext==9];dn=w[w.lfc_iPSCvMEM<0];up=w[w.lfc_iPSCvMEM>0];print(n,'sig dn',len(dn),'all9',(dn.n_conc==9).sum(),(dn.n_conc==9).mean(),'>=8',(dn.n_conc>=8).mean(),'up',len(up),'all9',(up.n_conc==9).sum())
print('culture DE in core',((P.loc[CORE].fdr_MEM<.05)).sum(),((P.loc[CORE].fdr_hPL<.05)).sum(),'iPSCvMEM',(P.loc[CORE].fdr_iPSCvMEM<.05).sum(),'all genes MEM',(P.fdr_MEM<.05).mean(),(P.fdr_hPL<.05).mean(),(P.fdr_iPSCvMEM<.05).mean())
# proteome (Munoz 2011, SAM numerator = mean log2 fibroblast/hiPSC)
pr=pd.concat([pd.read_excel(D+'ms5.xls',sheet_name=s).assign(sig=s.count('Non')==0) for s in ('Fibrob Vs hiPSCs Sig. genes','Fibrob Vs hiPSCs Non-Sig. genes')]);pr.columns=['gene','e','d','r','s0','qv','sig'];pr=pr.dropna(subset=['gene']);pr['gene']=pr.gene.astype(str).str.strip()
al={};[al.setdefault(a_,s) for s,x in zip(h.symbol,h.prev_symbol.fillna('')) for a_ in x.split('|') if a_];pr['gene']=[x if x in set(h.symbol) else al.get(x,x) for x in pr.gene];pr['lfc']=-pr.r;pr=pr.assign(a=pr.lfc.abs()).drop_duplicates('gene').set_index('gene');print('proteins',len(pr),'markers',pr.lfc.reindex(['VIM','COL1A2','LIN28B','DNMT3B','LIN28A','SOX2']).to_dict())
rp=[]
for s,v in SETS.items():
    m,a,p=cam(-pr.d,v);w=pr.reindex(v).dropna(subset=['lfc']);rp.append((s,m,a,p,w.lfc.median(),(w.lfc<0).sum(),((w.lfc<0)&w.sig).sum(),((w.lfc>0)&w.sig).sum()))
rp=pd.DataFrame(rp,columns='set n effect p median_lfc n_down sig_down sig_up'.split());rp['fdr']=mt(rp.p.fillna(1),method='fdr_bh')[1];print(rp.to_string());rp.to_csv(O+'protein_module_tests.csv',index=False)
P['protein_lfc']=pr.lfc;P['protein_sig']=pr.sig;j=P.loc[CORE].dropna(subset=['protein_lfc']);print('prot vs mRNA core rho',stats.spearmanr(j.protein_lfc,j.lfc_iPSCvMEM),len(j));j=P.dropna(subset=['protein_lfc']);print('all',stats.spearmanr(j.protein_lfc,j.lfc_iPSCvMEM),len(j),'bg down frac',(pr.lfc<0).mean(),'bg median',pr.lfc.median())
print(P.loc[CORE].sort_values('lfc_iPSCvMEM')[['module','lfc_iPSCvMEM','fdr_iPSCvMEM','lfc_MEM','lfc_hPL','n_conc','n_ext','protein_lfc','protein_sig']].round(2).to_string())
P.loc[G].sort_values(['module','lfc_iPSCvMEM']).to_csv(O+'secretory_panel_full.csv')
pickle.dump(dict(P=P,G=G,CORE=CORE,mod=mod,MOD=MOD,EARLY=EARLY,SETS=SETS,X=X,TC=TC,c1=c1,F=F,A=A,M=M,e=e,L=L,W=W,TT=TT,pr=pr,rp=rp,CP={k:(a,b) for k,(Y,a,b) in CP.items()},RS=RS),open('work/p3.pkl','wb'))
