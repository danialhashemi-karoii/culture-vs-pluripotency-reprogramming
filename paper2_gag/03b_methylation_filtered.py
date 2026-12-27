"""Gene-level methylation from GSE139085 with probes holding any value outside 0-1 removed."""
import pandas as pd,numpy as np
m=pd.read_csv('cache/geo/m.gz',sep='\t',index_col=0);bad=((m<0)|(m>1)|m.isna()).any(axis=1);print('probes',len(m),'removed',bad.sum());m=m[~bad]
c=pd.read_csv('cache/geo/cgmap.csv',dtype=str);g=m.columns.str.replace(r'_meth_\d+$','',regex=True);print(g.value_counts().to_dict())
for k,s in (('promoter',c[c.region.isin(["TSS200","TSS1500","1stExon","5'UTR"])]),('enhancer',c[c.enhancer=='1'])):
    s=s[s.cg.isin(m.index)].drop_duplicates(['cg','gene']);a=m.loc[s.cg].groupby(s.gene.values).mean();q=lambda x:a.loc[:,g==x].mean(axis=1)
    o=pd.DataFrame({'d_iPSCvMSC':q('iPS_OSK')-q('BM_MSC'),'d_ESCvMSC':q('hESC')-q('BM_MSC'),'mean_MSC':q('BM_MSC'),'mean_iPSC':q('iPS_OSK')});print(k,len(o),o.mean().round(3).to_dict());o.to_csv(f'results/methylation_{k}_filtered.csv',index_label='gene')
