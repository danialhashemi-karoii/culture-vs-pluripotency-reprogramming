"""Paper 2 main analysis. Inputs: inputs/, plus GEO and Reactome files in cache/ (see README)."""
import pandas as pd,numpy as np,pickle,gzip,io,warnings
from scipy import stats
from statsmodels.stats.multitest import multipletests as mt
warnings.filterwarnings('ignore');pd.set_option('display.width',220,'display.max_rows',400,'display.max_columns',40)
rng=np.random.default_rng(1)
R='inputs/';O='results/'
MOD={'Precursor supply':'UGDH UGP2 UXS1 PAPSS1 PAPSS2 SLC35B2 SLC35B3 SLC26A1 SLC26A2 SLC35D1 SLC35D2 GFPT1 GFPT2 PGM3 UAP1 GALE GNPNAT1 GNPDA1 GNPDA2',
'Linker':'XYLT1 XYLT2 B4GALT7 B3GALT6 B3GAT3 FAM20B PXYLP1',
'HS synthesis':'EXT1 EXT2 EXTL1 EXTL2 EXTL3 NDST1 NDST2 NDST3 NDST4 GLCE HS2ST1 HS6ST1 HS6ST2 HS6ST3 HS3ST1 HS3ST2 HS3ST3A1 HS3ST3B1 HS3ST4 HS3ST5 HS3ST6 SULF1 SULF2',
'CS/DS synthesis':'CSGALNACT1 CSGALNACT2 CHSY1 CHSY3 CHPF CHPF2 CHST3 CHST7 CHST11 CHST12 CHST13 CHST14 CHST15 DSE DSEL UST',
'KS synthesis':'CHST1 CHST2 CHST4 CHST5 CHST6 B4GALT1 B4GALT4 B3GNT2 B3GNT7 ST3GAL1 ST3GAL2 ST3GAL3',
'Hyaluronan':'HAS1 HAS2 HAS3 HYAL1 HYAL2 HYAL3 CEMIP CEMIP2',
'Lysosomal degradation':'IDS IDUA HGSNAT SGSH NAGLU GNS GUSB ARSB GALNS GLB1 HEXA HEXB HPSE HPSE2',
'Core proteins and receptors':'SDC1 SDC2 SDC3 SDC4 GPC1 GPC2 GPC3 GPC4 GPC5 GPC6 HSPG2 AGRN COL18A1 BCAN NCAN VCAN ACAN DCN BGN CSPG4 CSPG5 LUM KERA OMD FMOD OGN PRELP SRGN CD44 SPOCK1 SPOCK2 SPOCK3 TGFBR3 PTPRZ1 PODXL HMMR'}
g=pd.read_csv(R+'gene_classification.csv').dropna(subset=['gene']).drop_duplicates('gene').set_index('gene')
de=pd.read_csv(R+'deg_all_contrasts.csv');T={c:x.drop_duplicates('gene').set_index('gene') for c,x in de.groupby('contrast')}
mod={x:m for m,v in MOD.items() for x in v.split()};G=[x for x in mod if x in g.index];print('panel',len(mod),'on array',len(G),'missing',[x for x in mod if x not in g.index])
X=pd.read_csv(R+'expression_matrix_rma_symbols.csv.gz',index_col=0)
def cam(t,s,r=.01):
    m=len(s);n=len(t);z=pd.Series(stats.norm.ppf((stats.rankdata(t)-.5)/n),index=t.index);a=z[s].mean()-z.drop(s).mean()
    return a,2*stats.norm.sf(abs(a)/(z.var()*((1+(m-1)*r)/m+1/(n-m)))**.5)
P=g.copy();ct=pd.crosstab(pd.Series({x:mod[x] for x in G}),g.loc[G,'class']);print(ct.to_string())
for c in ['reprogramming-specific down','reprogramming-specific up']:
    a=(g.loc[G,'class']==c).sum();K=(g['class']==c).sum();print('panel ORA',c,a,round(a/len(G)/(K/len(g)),2),stats.hypergeom.sf(a-1,len(g),K,len(G)))
rows=[]
for m in MOD:
    s=[x for x in G if mod[x]==m]
    for c in T:
        a,p=cam(T[c]['t'],s);rows.append((m,len(s),c,a,p,T[c].loc[s,'logFC'].median()))
M=pd.DataFrame(rows,columns=['module','n','contrast','effect','p','median_lfc']);M['fdr']=M.groupby('contrast').p.transform(lambda p:mt(p,method='fdr_bh')[1]);M.to_csv(O+'module_tests.csv',index=False)
print(M.pivot(index='module',columns='contrast',values='effect').round(2).to_string());print(M.pivot(index='module',columns='contrast',values='fdr').round(4).to_string())
# complete separation of 4 hiPSC from all 10 somatic arrays
ip=[c for c in X if c.startswith('hIPSC')];so=[c for c in X if c not in ip]
lo=X[ip].max(axis=1)-X[so].min(axis=1);hi=X[ip].min(axis=1)-X[so].max(axis=1)
sep=pd.Series(np.where(lo<0,'down',np.where(hi>0,'up','no')),index=X.index);P['separation']=sep;P['lfc_vs_all_somatic']=X[ip].mean(axis=1)-X[so].mean(axis=1)
so2=[c for c in so if c!='MEM4'];P['lfc_noMEM4']=X[ip].mean(axis=1)-X[so2].mean(axis=1)
hp=[c for c in X if c.startswith('hPL')];ms=[c for c in X if c.startswith('MSC')];P['lfc_hPL']=T['hPL_vs_MSC'].logFC;P['fdr_hPL']=T['hPL_vs_MSC']['adj.P.Val']
spec=[x for x in G if g.loc[x,'class'].startswith('reprog')]
print('separated: panel',sep[G].ne('no').mean(),'all genes',sep.ne('no').mean(),'spec panel',sep[spec].ne('no').mean(),len(spec),'all spec',sep[g.index[g['class'].str.startswith('reprog')]].ne('no').mean())
# MEM4-free somatic classification
# external cohorts
t=pd.read_csv('cache/geo/t.gz',encoding='utf-8-sig').drop_duplicates('Geneid').set_index('Geneid').iloc[:,2:];TC=np.log2(t[t.max(axis=1)>1]+1)
q=pd.read_csv('cache/geo/c.gz',sep='\t').drop(columns='EnsemblID').dropna().drop_duplicates('Symbols').set_index('Symbols').apply(pd.to_numeric,errors='coerce').dropna();q=np.log2(q/q.sum()*1e6+1);q=q[q.max(axis=1)>1]
raw=gzip.open('cache/geo/e.gz','rt').read();ti=[x.strip('"') for x in [l for l in raw.split('\n') if l.startswith('!Sample_title')][0].split('\t')[1:]]
e=pd.read_csv(io.StringIO(raw.split('!series_matrix_table_begin\n')[1].split('!series_matrix_table_end')[0]),sep='\t',index_col=0);e.columns=ti
al=gzip.open('cache/geo/a.gz','rt').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0]
an=pd.read_csv(io.StringIO(al),sep='\t',usecols=['ID','Gene symbol'],dtype=str,quoting=3).dropna().set_index('ID')['Gene symbol']
e=e[e.index.isin(an.index)];e.insert(0,'s',an.reindex(e.index));e['m']=e[ti].mean(axis=1);e=e.sort_values('m',ascending=False).drop_duplicates('s').set_index('s')[ti]
c=lambda A,k:[x for x in A.columns if k in x]
CP={'BJ (GSE310818)':(TC,c(TC,'BJ_FB'),c(TC,'BJ_iPSC')),'PUS7-mutant FB (GSE310818)':(TC,[x for x in TC if x.startswith('P_FB')],[x for x in TC if x.startswith('P_iPSC')]),
'BJ (GSE242158)':(q,[x for x in q if x.startswith('BJ')],c(q,'OSKM_')),'MnSC (GSE139085)':(e,c(e,'menstrual'),c(e,'iPS_')),'BM-MSC (GSE139085)':(e,c(e,'bone marrow'),c(e,'iPS_')),'Dermal FB (GSE139085)':(e,c(e,'dermal'),c(e,'iPS_'))}
L=pd.DataFrame({k:A[b].mean(axis=1)-A[a].mean(axis=1) for k,(A,a,b) in CP.items()});V=pd.DataFrame({k:pd.Series(stats.ttest_ind(A[b],A[a],axis=1,equal_var=False).pvalue,index=A.index) for k,(A,a,b) in CP.items()})
print({k:(len(a),len(b)) for k,(A,a,b) in CP.items()})
own=np.sign(g.lfc_iPSC);S=np.sign(L.reindex(g.index)).mul(own,axis=0);P['n_ext']=L.reindex(g.index).notna().sum(axis=1);P['n_conc']=(S>0).sum(axis=1);P['n_conc_sig']=((S>0)&(V.reindex(g.index)<.05)).sum(axis=1)
for n,s in [('panel spec',spec),('all spec',list(g.index[g['class'].str.startswith('reprog')])),('panel all',G)]:
    w=P.loc[s];w=w[w.n_ext==6];print(n,len(s),'measured in 6',len(w),'all concordant',(w.n_conc==6).sum(),round((w.n_conc==6).mean(),3),'>=5 nominal',(w.n_conc_sig>=5).sum())
for k in L: 
    j=L[k].reindex(G).dropna().index;print(k,'panel rho',round(stats.spearmanr(g.lfc_iPSC[j],L[k][j])[0],3),len(j))
# iPSC vs hESC
eh=e[c(e,'Embryonic')];ei=e[c(e,'iPS_')];d=ei.mean(axis=1)-eh.mean(axis=1);pv=pd.Series(stats.ttest_ind(ei,eh,axis=1,equal_var=False).pvalue,index=e.index);fd=pd.Series(mt(pv.fillna(1),method='fdr_bh')[1],index=e.index)
j=[x for x in G if x in d.index];P['lfc_iPSCvESC']=d;print('iPSC vs hESC: panel n',len(j),'FDR<.05',(fd[j]<.05).sum(),'median|lfc|',d[j].abs().median(),'vs iPSC-MSC',L['BM-MSC (GSE139085)'][j].abs().median(),'rho iPSC-MSC vs ESC-MSC',stats.spearmanr(L['BM-MSC (GSE139085)'][j],(eh.mean(axis=1)-e[c(e,'bone marrow')].mean(axis=1))[j])[0]);print(d[[x for x in spec if x in d.index]].abs().sort_values(ascending=False).head(6))
# culture and proliferation
cu=pd.read_csv(R+'culture_validation_GSE194298.csv');CU={k:w.drop_duplicates('gene').set_index('gene') for k,w in cu.groupby('contrast')};pr=pd.read_csv(R+'proliferation_GSE60608_ProlifvG0.csv').drop_duplicates('gene').set_index('gene')
for k,w in {**CU,'prolif':pr}.items():P['lfc_'+k]=w.logFC;P['fdr_'+k]=w['adj.P.Val']
P['module']=pd.Series(mod)
cc=['lfc_MEM','lfc_hPL']+['lfc_'+k for k in CU];same=P[cc+['lfc_prolif']].mul(np.sign(P.lfc_iPSC),axis=0)  # positive = same direction as reprogramming
P['max_same_culture']=same[cc].max(axis=1).clip(lower=0);P['culture_ratio']=P.max_same_culture/P.lfc_iPSC.abs();P['prolif_ratio']=P.lfc_prolif.mul(np.sign(P.lfc_iPSC)).clip(lower=0)/P.lfc_iPSC.abs()
P['core']=P['class'].str.startswith('reprog')&(P.n_ext>=4)&(P.n_conc==P.n_ext)&(P.separation!='no')&(P.culture_ratio<1/3)&(P.prolif_ratio<1/3)
allsp=P['class'].str.startswith('reprog');print('culture ratio median panel spec',P.loc[spec,'culture_ratio'].median(),'all spec',P.loc[allsp,'culture_ratio'].median(),'core panel',P.loc[G,'core'].sum(),'/',len(spec),'bg rate',P.loc[allsp,'core'].mean())
K=[x for x in G if P.core[x]]
P=pd.concat([P,L.add_prefix('ext_').reindex(P.index)],axis=1);P.loc[G].sort_values(['module','lfc_iPSC']).to_csv(O+'gag_panel_full.csv')
print(P.loc[spec,['module','lfc_iPSC','lfc_MEM','lfc_hPL','separation','n_ext','n_conc','culture_ratio','prolif_ratio','core']].sort_values(['core','module','lfc_iPSC']).round(2).to_string())
pickle.dump(dict(P=P,G=G,mod=mod,MOD=MOD,spec=spec,core=K,X=X,TC=TC,L=L,M=M,q=q,e=e),open('work/main.pkl','wb'))
