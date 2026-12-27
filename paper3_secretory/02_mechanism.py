"""Paralogue switching, timing, reverse differentiation, CREB3L1 perturbation, culture and proliferation controls, methylation."""
import pandas as pd,numpy as np,pickle,gzip,io,warnings
from scipy import stats
from statsmodels.stats.multitest import multipletests as mt
warnings.filterwarnings('ignore');pd.set_option('display.width',220,'display.max_rows',300,'display.max_columns',40)
D='inputs/';R='inputs/results/';O='output/'
Z=pickle.load(open('work/p3.pkl','rb'));P,G,CORE,mod,MOD,EARLY,SETS,X,TC,F,A,M,e,c1,L,TT,CP,pr,RS=[Z[k] for k in 'P G CORE mod MOD EARLY SETS X TC F A M e c1 L TT CP pr RS'.split()]
def cam(t,s,r=.01):
    t=t.dropna();s=[x for x in s if x in t.index];m=len(s);n=len(t);z=pd.Series(stats.norm.ppf((stats.rankdata(t)-.5)/n),index=t.index);a=z[s].mean()-z.drop(s).mean();return m,a,2*stats.norm.sf(abs(a)/(z.var()*((1+(m-1)*r)/m+1/(n-m)))**.5)
def mod_t(Y,b,a):
    d=Y[b].mean(axis=1)-Y[a].mean(axis=1);v=(Y[b].var(axis=1)*(len(b)-1)+Y[a].var(axis=1)*(len(a)-1))/(len(a)+len(b)-2);s=np.sqrt(v);return d,d/((s+s.median())*np.sqrt(1/len(a)+1/len(b)))
print('=== paralogues: every coat subunit family with two or more measured paralogues')
PAIR=[('SAR1A','SAR1B'),('SEC23A','SEC23B'),('SEC24A','SEC24B'),('SEC24C','SEC24D'),('SEC31A','SEC31B'),('COPG1','COPG2'),('COPZ1','COPZ2')]
own={'iPSC_vs_MSC':P.lfc_iPSC,'iPSC_vs_MEM':P.lfc_iPSCvMEM,'MEM_vs_MSC':P.lfc_MEM,'hPL_vs_MSC':P.lfc_hPL}
al={**own,**{k:L[k] for k in L},'Protein (Munoz 2011)':pr.lfc}
Q=pd.DataFrame({k:{x:v.get(x,np.nan) for x in 'SEC23A SEC23B COPG1 COPG2 SAR1A SAR1B SEC24A SEC24B SEC24C SEC24D COPZ1 COPZ2 SEC31A SEC31B CREB3L1 CREB3L2'.split()} for k,v in al.items()});print(Q.T.round(2).to_string());Q.to_csv(O+'paralogue_changes.csv')
gr=lambda Y,a,b:(Y.loc[a]-Y.loc[b])
I=[x for x in X if x.startswith('hIPSC')];so=[x for x in X if x not in I]
for a,b in (('SEC23A','SEC23B'),('COPG1','COPG2')):
    r=gr(X,a,b);print(a,b,'own arrays ratio',r.round(2).to_dict(),'p',stats.ttest_ind(r[I],r[[x for x in so if x.startswith('MEM')]],equal_var=False).pvalue)
    for k,Y in (('818',TC),('158',c1),('698',F),('658',A),('085',e),('128',M)):
        for n,(s_,i_) in CP.items():
            if set(s_)<=set(Y.columns) and k in n:r=gr(Y,a,b);print('  ',n,'somatic',round(r[s_].mean(),2),'iPSC',round(r[i_].mean(),2),'p %.1e'%stats.ttest_ind(r[s_],r[i_],equal_var=False).pvalue)
print('=== naive/ESC');cc=lambda Y,*k:[x for x in Y if all(q in x for q in k)]
esc={'GSE139085':(e,cc(e,'Embryonic'),cc(e,'iPS_')),'GSE224698 primed':(F,['Primed_H9_ESC','KhES1'],CP['Dermal FB, Sendai (GSE224698)'][1]),'GSE242158 H9 vs OSKM':(c1,cc(c1,'H9'),cc(c1,'OSKM_'))}
for k,(Y,es,ip) in esc.items():
    d,t=mod_t(Y,ip,es);p=pd.Series(stats.ttest_ind(Y[ip],Y[es],axis=1,equal_var=False).pvalue,index=Y.index).fillna(1);fd=pd.Series(mt(p,method='fdr_bh')[1],index=Y.index);j=[x for x in CORE if x in Y.index];print(k,len(es),len(ip),'core FDR<.05',(fd[j]<.05).sum(),len(j),'all genes',(fd<.05).mean().round(3),'median|lfc|',d[j].abs().median().round(3),'shift',cam(t,CORE))
print('=== timing');score=lambda Y,s:Y.reindex([x for x in s if x in Y.index]).mean()
def norm(Y,s0,s1,s):
    q=score(Y,s);return (q-q[s0].mean())/(q[s1].mean()-q[s0].mean())
gd=[x for x in CORE if P.fdr_iPSCvMEM[x]<.05 and P.lfc_iPSCvMEM[x]<0];print('core sig down',len(gd));pl='POU5F1 NANOG LIN28A DNMT3B SALL4 L1TD1 DPPA4 ZFP42'.split();ecm=[x for x in RS['Collagen biosynthesis and modifying enzymes'] if x not in mod and x in P.index]
res={}
for l in('BJ','P'):
    a=cc(TC,l+'_FB') if l=='BJ' else [x for x in TC if x.startswith('P_FB')];b=[x for x in TC if x.startswith(l+'_iPSC')]
    q={n:norm(TC,a,b,s) for n,s in (('secretory',gd),('collagen',ecm),('pluripotency',pl))};res[l]=pd.DataFrame({n:{s:v[[x for x in TC if x.startswith(f'{l}_{s}_')]].mean() for s in('FB','D6','D16','D24','iPSC')} for n,v in q.items()});print(l,res[l].round(2).T.to_string())
fb,ip=CP['Dermal FB, Sendai (GSE224698)'];q=score(F,gd);qe=score(F,ecm)
for v in('OSKL_','OSKLH_'):
    for dy in('day1','day2','day5'):
        s=[x for x in F if x.endswith(v+dy)];o=np.array([q[x]-q[x.split('_')[0]+'_day0'] for x in s]);oe=np.array([qe[x]-qe[x.split('_')[0]+'_day0'] for x in s]);print(v,dy,'secretory diff',o.round(2),'paired p %.3f'%stats.ttest_1samp(o,0).pvalue,'frac',(o.mean()/(q[ip].mean()-q[fb].mean())).round(2),'collagen',oe.round(2),(oe.mean()/(qe[ip].mean()-qe[fb].mean())).round(2))
gn=[l.rstrip().split('\t')[1 if '\t' in l else 0] for l in gzip.open(D+'scgenes.gz','rt')];tp=['D0','D2','D4','D6','D8','D10','D12','D14','iPSC'];sc={s:pd.read_csv(f'work/sc/{s}.pb',sep='\t',header=None,names=['c','l','n']) for s in tp};print('sc genes',len(gn),len(sc['D0']))
cp=pd.DataFrame({s:sc[s].c/sc[s].c.sum()*1e6 for s in tp}).assign(g=gn).groupby('g').sum();SC=np.log2(cp+1);print(pd.DataFrame({n:norm(SC,['D0'],['iPSC'],s) for n,s in (('secretory',gd),('collagen',ecm),('pluripotency',pl))}).T.round(2).to_string());d=(SC.iPSC-SC.D0).reindex(gd)[cp.reindex(gd).max(axis=1)>5];print('sc genes down',(d<0).sum(),len(d),'SEC23A/B ratio',(SC.loc['SEC23A']-SC.loc['SEC23B']).round(2).to_dict(),'COPG1/2',(SC.loc['COPG1']-SC.loc['COPG2']).round(2).to_dict(),'CREB3L1',SC.loc['CREB3L1'].round(2).to_dict())
SC.reindex([x for x in G+['CREB3L1','CREB3L2'] if x in SC.index]).round(3).to_csv(O+'singlecell_pseudobulk.csv')
print('=== reverse (one iPSC line)');st={'iPSC':'1231A3_iPSC','NCC d10':'NCC_D10','NCC PN0':'NCC_expand_PN0','NCC PN2':'NCC_expand_PN2-','NCC PN4':'NCC_expand_PN4-','NCC PN7':'NCC_expand_PN7-','MSC':'XF-iMSC'}
rv={}
for n,k in st.items():
    s=[x for x in M if x.startswith(k)];rv[n]={'n':len(s),**{q:score(M,z)[s].mean() for q,z in (('secretory',gd),('collagen',ecm),('CREB3L1',['CREB3L1']),('CREB3L2',['CREB3L2']))},'SEC23A-B':gr(M,'SEC23A','SEC23B')[s].mean(),'COPG1-2':gr(M,'COPG1','COPG2')[s].mean()}
rv=pd.DataFrame(rv).T;print(rv.round(2).to_string());i=[x for x in M if x.startswith('1231A3')]
for n in ('NCC d10','NCC PN0','NCC PN7','MSC'):
    s=[x for x in M if x.startswith(st[n])];print(n,'vs iPSC core shift',cam(mod_t(M,s,i)[1],CORE),'MSC vs NCC PN7' if n=='MSC' else '',cam(mod_t(M,s,[x for x in M if x.startswith('NCC_expand_PN7')])[1],CORE) if n=='MSC' else '')
print('=== CREB3L1')
h=pd.read_csv(D+'creb965.gz',sep='\t').drop(columns=['Geneid','GeneType']).groupby('GeneName').sum();h=np.log2(h[h.max(axis=1)>5]+1);ct=cc(h,'CTRL');CR={}
for k in ('CREB3L1CA','CREB3L1FL','MITF','SP1'):CR[k]=mod_t(h,cc(h,k),ct)
r=gzip.open(D+'creb334.gz','rt').read();r=pd.read_csv(io.StringIO(r.split('!series_matrix_table_begin\n')[1].split('!series_matrix_table_end')[0]),sep='\t',index_col=0);r.index=r.index.astype(str)
a6=gzip.open(D+'gpl6244.gz','rt').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0];a6=pd.read_csv(io.StringIO(a6),sep='\t',usecols=['ID','Gene symbol'],dtype=str,quoting=3).dropna().set_index('ID')['Gene symbol'];r=r[r.index.isin(a6.index)];r.insert(0,'s',a6.reindex(r.index).str.split('///').str[0]);r=r.assign(m=r.iloc[:,1:].mean(axis=1)).sort_values('m',ascending=False).drop_duplicates('s').set_index('s').drop(columns='m');cl=list(r);CR['active CREB3L1 (GSE23334)']=mod_t(r,cl[3:],cl[:3])
si=pd.read_excel(D+'creb088.xlsx').groupby('Symbol')[['HU_NC1','HU_NC2','HU_NC3','96274_1','96274_2','96274_3']].sum();si=np.log2(si/si.sum()*1e6+1);si=si[si.max(axis=1)>1];CR['siCREB3L1 (GSE194088)']=mod_t(si,cc(si,'96274'),cc(si,'NC'))
rw=[]
for k,(d,t) in CR.items():
    print(k,'CREB3L1',round(d.get('CREB3L1',np.nan),2),{n:('%.2f'%d.get(n,np.nan)) for n in ('SEC23A','SEC23B','SEC24D','COPG1','COPG2','KDELR3','KDELR2')})
    for s in ['Early secretory pathway (all)']+EARLY+['ER entry and folding','Post-Golgi and exocytosis','Endocytic coat','Reactome: Collagen biosynthesis and modifying enzymes','Reactome: Mitochondrial translation']:
        m,a,p=cam(t,SETS[s]);rw.append((k,s,m,a,p,d.reindex(SETS[s]).median()))
rw=pd.DataFrame(rw,columns='experiment set n effect p median_lfc'.split());rw['fdr']=rw.groupby('experiment').p.transform(lambda p:mt(p,method='fdr_bh')[1]);rw.to_csv(O+'creb3l1_module_tests.csv',index=False);print(rw.pivot(index='set',columns='experiment',values='effect').round(2).to_string());print(rw.pivot(index='set',columns='experiment',values='p').map(lambda x:'%.1e'%x).to_string())
# CREB3L1-responsive genes: up in both active-CREB3L1 experiments (nominal p<.05 and lfc>0.5 in each)
pv=lambda Y,b,a:pd.Series(stats.ttest_ind(Y[b],Y[a],axis=1).pvalue,index=Y.index)
u1=set(h.index[(CR['CREB3L1CA'][0]>.5)&(pv(h,cc(h,'CREB3L1CA'),ct)<.05)]);u2=set(r.index[(CR['active CREB3L1 (GSE23334)'][0]>.5)&(pv(r,cl[3:],cl[:3])<.05)]);B=set(h.index)&set(r.index)&set(P.index);tg=(u1&u2&B)-{'CREB3L1'};dn=set(P.index[(P.fdr_iPSCvMEM<.05)&(P.lfc_iPSCvMEM<-1)])&B;k=len(tg&dn);print('responsive',len(u1),len(u2),'both',len(tg),'bg',len(B),'lost in hiPSC',len(dn),'overlap',k,'expected',len(tg)*len(dn)/len(B),'p',stats.hypergeom.sf(k-1,len(B),len(dn),len(tg)),'in core',sorted(tg&set(CORE)));tn=[x for x in tg if x not in mod];print('excluding panel genes',len(tn),len(set(tn)&dn),stats.hypergeom.sf(len(set(tn)&dn)-1,len(B),len(dn),len(tn)));print(sorted(tg))
print('targets shift per contrast',{k:tuple(float('%.2g'%z) for z in cam(TT[k],list(tg))[1:]) for k in TT})
non=[x for x in CORE if x in B and x not in tg];resp=[x for x in CORE if x in tg];print('core responsive vs not: hiPSC lfc',P.lfc_iPSCvMEM[resp].median(),P.lfc_iPSCvMEM[non].median(),stats.mannwhitneyu(P.lfc_iPSCvMEM[resp],P.lfc_iPSCvMEM[non]).pvalue,'nonresponsive shift',cam(TT['iPSC_vs_MEM'],non))
# rank relation between CREB3L1 effect and loss, within core and genome-wide
for k_ in ('CREB3L1CA','active CREB3L1 (GSE23334)'):j=[x for x in CORE if x in CR[k_][0].index];print(k_,'core rho loss vs induction',stats.spearmanr(CR[k_][0][j],P.lfc_iPSCvMEM[j]))
print('=== culture / proliferation');cu=pd.read_csv(R+'culture_validation_GSE194298.csv')
for k,w in cu.groupby('contrast'):w=w.drop_duplicates('gene').set_index('gene');print(k,'core',cam(w.t,CORE),'lfc med',w.logFC.reindex(CORE).median(),'SEC23A/B COPG1/2',w.logFC.reindex(['SEC23A','SEC23B','COPG1','COPG2']).round(2).tolist(),{m:round(cam(w.t,SETS[m])[1],2) for m in EARLY})
pp=pd.read_csv(R+'proliferation_GSE60608_ProlifvG0.csv').drop_duplicates('gene').set_index('gene');print('prolif',cam(pp.t,CORE),pp.logFC.reindex(['SEC23A','SEC23B','COPG1','COPG2']).round(2).tolist(),{m:round(cam(pp.t,SETS[m])[1],2) for m in EARLY})
print('=== decoupling from collagen cargo across samples')
for n,Y in (('own',X),('658',A),('698',F),('085',e)):print(n,'rho secretory~collagen',np.round(stats.spearmanr(score(Y,gd),score(Y,ecm))[0],2),'~CREB3L1',np.round(stats.spearmanr(score(Y,gd),Y.loc['CREB3L1'])[0],2) if 'CREB3L1' in Y.index else None,len(Y.columns))
so=[x for x in A if 'ADSC' in x];print('within ADSC',stats.spearmanr(score(A,gd)[so],A.loc['CREB3L1',so]))
print('=== methylation')
for k in('promoter','enhancer'):
    m=pd.read_csv(f'inputs/methylation_{k}_filtered.csv').set_index('gene');j=[x for x in CORE if x in m.index];print(k,len(j),'rho',stats.spearmanr(m.d_iPSCvMSC[j],P.lfc_iPSC[j]),'core med',m.d_iPSCvMSC[j].median(),'all',m.d_iPSCvMSC.median(),m.reindex(['CREB3L1','SEC23A','SEC23B','COPG1','COPG2','COPZ2','KDELR3']).round(2).to_dict('index'))
pickle.dump(dict(res=res,SC=SC,cp=cp,rv=rv,CR=CR,tg=tg,gd=gd,ecm=ecm,pl=pl,rw=rw,Q=Q),open('work/p3b.pkl','wb'))
