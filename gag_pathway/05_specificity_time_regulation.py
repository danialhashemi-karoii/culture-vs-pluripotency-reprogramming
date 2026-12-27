"""Specificity controls, timing (bulk + single-cell pseudobulk), methylation, TF regulons."""
import pandas as pd,numpy as np,pickle,gzip,warnings,pyreadr,tarfile,os
from scipy import stats
from statsmodels.stats.multitest import multipletests as mt
warnings.filterwarnings('ignore');pd.set_option('display.width',200,'display.max_rows',300,'display.max_columns',30)
rng=np.random.default_rng(7);O='results/';R='inputs/'
Z=pickle.load(open('work/main.pkl','rb'));P,G,mod,MOD,spec,core,TC=[Z[k] for k in 'P G mod MOD spec core TC'.split()]
S,nm,_=pickle.load(open('work/S.pkl','rb'))
de=pd.read_csv(R+'deg_all_contrasts.csv');T={c:x.drop_duplicates('gene').set_index('gene') for c,x in de.groupby('contrast')}
def cam(t,s,r=.01):
    s=[x for x in s if x in t.index];m=len(s);n=len(t);z=pd.Series(stats.norm.ppf((stats.rankdata(t)-.5)/n),index=t.index);a=z[s].mean()-z.drop(s).mean()
    return m,round(a,2),float('%.2g'%(2*stats.norm.sf(abs(a)/(z.var()*((1+(m-1)*r)/m+1/(n-m)))**.5)))
F=lambda n:next(S[k] for k in S if nm.get(k)==n)
lys='CTSD CTSB CTSL CTSA CTSC CTSH CTSK CTSS CTSZ CTSF GBA1 GBA GAA LAMP1 LAMP2 NPC1 NPC2 ASAH1 GLA GALC MAN2B1 MANBA FUCA1 PSAP TPP1 PPT1 SMPD1 LIPA NEU1 GNPTAB GNPTG MCOLN1 TFEB SCARB2 AGA ACP2 DNASE2 CLN3 CLN5 GM2A LGMN PLA2G15 ARSA CD63 LAPTM4A LAPTM4B SLC17A5 CTNS'.split()
ctl={'GAG lysosomal enzymes':MOD['Lysosomal degradation'].split(),'Other lysosomal genes':lys,'CS/DS synthesis':MOD['CS/DS synthesis'].split(),'HS chain polymerase/epimerase':['EXT1','EXT2','EXTL3','EXTL2','GLCE']}
for k in S:
    if nm.get(k) in ('Asparagine N-linked glycosylation','O-linked glycosylation of mucins','Synthesis of substrates in N-glycan biosythesis','Glycosphingolipid biosynthesis','Collagen biosynthesis and modifying enzymes','ER to Golgi Anterograde Transport'):ctl[nm[k]]=[x for x in S[k] if x not in G]
sp=pd.DataFrame({k:{c:cam(T[c]['t'],v) for c in T} for k,v in ctl.items()}).T;print(sp.to_string());sp.to_csv(O+'specificity_controls.csv')
# ---- timing bulk
st=['FB','D6','D16','D24','iPSC']
def prof(don):return pd.DataFrame({s:TC[[c for c in TC if c.startswith(f'{don}_{s}_')]].mean(axis=1) for s in st})
A={d:prof(d) for d in ('BJ','P')}
frac=lambda D:D.sub(D['FB'],axis=0).div(D['iPSC']-D['FB'],axis=0)
allsp=[x for x in P.index if str(P.loc[x,'class']).startswith('reprog') and P.n_conc[x]==P.n_ext[x] and P.n_ext[x]>=4 and x in TC.index and all(abs(A[d].loc[x,'iPSC']-A[d].loc[x,'FB'])>1 for d in A)]
f=frac(A['BJ'].loc[allsp])  # primary: wild-type BJ; the second line is PUS7-mutant
def t50(r):
    v=r.values
    for i in range(1,5):
        if v[i]>=.5:return i-1+(0.5-v[i-1])/(v[i]-v[i-1]) if v[i]>v[i-1] else i
    return 4
tt=f.apply(t50,axis=1);ga=[x for x in allsp if x in mod];print('timing genes panel',len(ga),'bg',len(allsp))
for sgn,n in ((-1,'down'),(1,'up')):
    a=[x for x in ga if np.sign(P.lfc_iPSC[x])==sgn];b=[x for x in allsp if x not in mod and np.sign(P.lfc_iPSC[x])==sgn];print(n,len(a),'median t50',tt[a].median().round(2),'bg',tt[b].median().round(2),'p',stats.mannwhitneyu(tt[a],tt[b]).pvalue,'frac@D24',f.D24[a].median().round(2),f.D24[b].median().round(2))
# rank agreement between donors
t2={d:frac(A[d].loc[allsp]).apply(t50,axis=1) for d in A};print('t50 donor rho panel',stats.spearmanr(t2['BJ'][ga],t2['P'][ga]),'all',stats.spearmanr(t2['BJ'],t2['P'])[0])
o=pd.concat([f.loc[ga].round(2),tt[ga].rename('t50').round(2),t2['BJ'][ga].rename('t50_BJ').round(2),t2['P'][ga].rename('t50_P').round(2)],axis=1);o['module']=pd.Series(mod);o['core']=[x in core for x in o.index];print(o.sort_values('t50').to_string())
# ---- single cell
gn=[l.split('\t')[1] for l in gzip.open('cache/sc/genes.gz','rt').read().strip().split('\n')];tp=['D0','D2','D4','D6','D8','D10','D12','D14','iPSC']
sc={s:pd.read_csv(f'cache/sc/{s}.pb',sep='\t',header=None,names=['c','l','n']) for s in tp};cp=pd.DataFrame({s:sc[s].c/sc[s].c.sum()*1e6 for s in tp}).assign(g=gn).groupby('g').sum();det=pd.DataFrame({s:sc[s].n for s in tp}).assign(g=gn).groupby('g').max();SC=np.log2(cp+1)
u=[x for x in spec if x in SC.index];q=SC.loc[u];q=q[(cp.loc[u].max(axis=1)>5)];d=q.iPSC-q.D0;print('sc measured',len(q),'direction agree',(np.sign(d)==np.sign(P.lfc_iPSC[q.index])).sum(),'disagree',list(q.index[np.sign(d)!=np.sign(P.lfc_iPSC[q.index])]))
bg=[x for x in P.index if str(P.loc[x,'class']).startswith('reprog') and x in SC.index and cp.loc[x].max()>5];print('bg agree',(np.sign(SC.iPSC[bg]-SC.D0[bg])==np.sign(P.lfc_iPSC[bg])).mean())
q=q.round(2);q['core']=[x in core for x in q.index];print(q.to_string());SC.reindex([x for x in G if x in SC.index]).round(3).to_csv(O+'singlecell_pseudobulk_gag.csv')
# concordance of timing sc vs bulk
sf=frac(SC.loc[:, :].rename(columns={'D0':'FB'}).loc[[x for x in ga if x in q.index]]) ;sf=sf.rename(columns={'FB':'D0'})
v=pd.Series({x:np.trapezoid(sf.loc[x].clip(-.5,1.5)) for x in sf.index if abs(SC.iPSC[x]-SC.D0[x])>1});print('sc vs bulk timing rho',stats.spearmanr(v,-tt[v.index]),len(v))
# ---- methylation
me={k:pd.read_csv(O+f'methylation_{k}_filtered.csv').set_index('gene') for k in ('promoter','enhancer')}
for k,m in me.items():
    s=[x for x in G if x in m.index];r=stats.spearmanr(m.d_iPSCvMSC[s],P.lfc_iPSC[s]);dn=[x for x in spec if x in m.index and P.lfc_iPSC[x]<0];up=[x for x in spec if x in m.index and P.lfc_iPSC[x]>0]
    oth=[x for x in m.index if str(P['class'].get(x,'')).startswith('reprogramming-specific down') and x not in mod];nd=m.d_iPSCvMSC[[x for x in m.index if P['class'].get(x,'')=='not DE']]
    print(k,'panel n',len(s),'rho',r,'down med',m.d_iPSCvMSC[dn].median(),'up',m.d_iPSCvMSC[up].median(),'other spec down',m.d_iPSCvMSC[oth].median(),'notDE',nd.median(),'dn vs notDE p',stats.mannwhitneyu(m.d_iPSCvMSC[dn],nd).pvalue,'d BGN CHST3 CSGALNACT2',m.d_iPSCvMSC.reindex(['BGN','CHST3','CSGALNACT2','LUM','DCN']).round(2).to_dict(),'>0.2:',[x for x in dn if m.d_iPSCvMSC[x]>.2])
# ---- TF
with tarfile.open('cache/ref/dor.tgz') as t:open('cache/ref/d.rda','wb').write(t.extractfile('dorothea/data/dorothea_hs.rda').read())
dr=pyreadr.read_r('cache/ref/d.rda')['dorothea_hs'];dr=dr[dr.confidence.isin(list('ABC'))&dr.target.isin(P.index)];N=len(P);rw=[]
for tf,w in dr.groupby('tf'):
    s=set(w.target)
    if len(s)<10:continue
    a=len(s&set(spec));rw.append((tf,len(s),a,stats.hypergeom.sf(a-1,N,len(s),len(spec)),' '.join(s&set(spec))))
r=pd.DataFrame(rw,columns=['tf','n','k','p','genes']);r['fdr']=mt(r.p,method='fdr_bh')[1];print(r.sort_values('p').head(8).to_string());r.sort_values('p').to_csv(O+'tf_regulon_overlap.csv',index=False)
# threshold sensitivity of the core
base=P.loc[spec];ok=(base.n_conc==base.n_ext)&(base.n_ext>=4)&(base.separation!='no')
for th in (.25,1/3,.5,.75):print('core thr',round(th,2),[x for x in spec if ok[x] and base.culture_ratio[x]<th and base.prolif_ratio[x]<th])
o.to_csv(O+'timing_bulk.csv');pickle.dump(dict(f=f,tt=tt,ga=ga,allsp=allsp,SC=SC,cp=cp,det=det,me=me,sp=sp,A=A),open('work/time.pkl','wb'))
# robustness of the core to dropping the suspension-culture (GSE60608) filter and to using either-direction culture effects
cc=['lfc_MEM','lfc_hPL','lfc_hPLvFBS_p45','lfc_hPLvFBS_p1','lfc_passage_FBS'];ab=P.loc[spec,cc].abs().max(axis=1)/P.loc[spec,'lfc_iPSC'].abs()
print('core without GSE60608',len([x for x in spec if ok[x] and base.culture_ratio[x]<1/3]),'any-direction culture',[x for x in core if ab[x]<1/3])
print('D24 frac',f.D24[['CSGALNACT2','SPOCK1','BGN','SULF1','CD44','EXT1','HS3ST5','CHST3']].round(2).to_dict(),'D6',f.D6[['EXT1','HS3ST5']].round(2).to_dict());print('mutant D6 EXT1',frac(A['P']).loc[['EXT1','HS3ST5','BGN','CD44','SULF1','CSGALNACT2','SPOCK1']].round(2).to_string())
