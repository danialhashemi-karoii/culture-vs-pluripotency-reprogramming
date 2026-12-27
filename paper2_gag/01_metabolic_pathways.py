import sqlite3,glob,gzip,pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests as mt
pd.set_option('display.width',230,'display.max_rows',500,'display.max_colwidth',70,'display.max_columns',30)
d=sqlite3.connect(glob.glob('cache/ref/**/*.sqlite',recursive=True)[0])
print([r for r in d.execute("select name from sqlite_master where type='table' and (name like '%pathway%2%' or name like '%gene%')")])
p=pd.read_sql("select * from pathway2gene",d);n=pd.read_sql("select * from pathway2name",d);print(p.head(2),n.head(2))
p.columns=['id','eg'];n.columns=['id','name'];p.eg=p.eg.astype(str)
gi=pd.read_csv('cache/ref/gi.gz',sep='\t',usecols=['GeneID','Symbol'],dtype=str)
p=p[p.id.str.startswith('R-HSA')].merge(gi,left_on='eg',right_on='GeneID')
nm=dict(zip(n.id,n.name.str.replace('Homo sapiens: ','')))
S=p.groupby('id').Symbol.apply(set).to_dict()
# hierarchy
h=pd.read_sql("select s1.identifier p, s2.identifier c from Pathway_2_hasEvent e join DatabaseObject o1 on o1.DB_ID=e.DB_ID join StableIdentifier s1 on s1.DB_ID=o1.stableIdentifier join DatabaseObject o2 on o2.DB_ID=e.hasEvent join StableIdentifier s2 on s2.DB_ID=o2.stableIdentifier",d)
ch=h.groupby('p').c.apply(list).to_dict()
desc=set();st=['R-HSA-1430728'];depth={}
cur=st;k=0
while cur:
    nx=[]
    for x in cur:
        for c in ch.get(x,[]):
            if c in S and c not in desc: desc.add(c);depth[c]=k+1;nx.append(c)
    cur=nx;k+=1
print('metab subpaths',len(desc))
R='inputs/'
g=pd.read_csv(R+'gene_classification.csv').dropna(subset=['gene']).drop_duplicates('gene').set_index('gene')
de=pd.read_csv(R+'deg_all_contrasts.csv');print(de.contrast.unique())
T={c:x.drop_duplicates('gene').set_index('gene') for c,x in de.groupby('contrast')}
M=S['R-HSA-1430728']&set(g.index);print('metabolic genes on array',len(M))
ct=pd.crosstab(g.index.isin(M),g['class']);print(ct,ct.div(ct.sum(axis=1),axis=0).round(3))
def cam(t,s,r=.01):
    m=len(s);G=len(t);z=stats.norm.ppf((stats.rankdata(t)-.5)/G);i=t.index.isin(s)
    a=z[i].mean();b=z[~i].mean();v=z.var(ddof=1)*((1+(m-1)*r)/m+1/(G-m));return a-b,2*stats.norm.sf(abs(a-b)/v**.5)
rows=[]
for i in desc:
    s=S[i]&set(g.index)
    if not 10<=len(s)<=400: continue
    r=dict(name=nm.get(i,i),d=depth[i],n=len(s))
    for c in T:
        r[c],r['p_'+c]=cam(T[c]['t'],s)
        r['lfc_'+c]=T[c].loc[list(s)].logFC.median()
    cl=g.loc[list(s),'class'];r['rU']=(cl=='reprogramming-specific up').sum();r['rD']=(cl=='reprogramming-specific down').sum();r['cS']=cl.str.startswith('culture').sum()
    rows.append(r)
o=pd.DataFrame(rows)
for c in T:o['q_'+c]=mt(o['p_'+c],method='fdr_bh')[1]
o.to_csv('results/metabolic_pathways.csv',index=False)
cs=list(T)
print(o.sort_values('p_iPSC_vs_MSC')[['name','d','n','rU','rD','cS']+cs+['q_'+c for c in cs]].round(3).head(60).to_string())
print({c:(o['q_'+c]<.05).sum() for c in T},len(o))
print(o[o.name.str.contains('Glycolysis|TCA|Citric|electron|folate|Serine|Cholesterol|cholesterol|Fatty acid|Purine|Pyrimidine|Sphingo|Selen|Nicotin|Polyamine|Glutathione|Heparan|Chondro|Hyal')][['name','n','rU','rD','cS']+cs+['q_'+c for c in cs]].round(3).to_string())
import pickle;pickle.dump((S,nm,desc),open('work/S.pkl','wb'))
