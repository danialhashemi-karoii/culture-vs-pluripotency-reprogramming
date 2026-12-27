"""Proliferation as a source of heterogeneity, culture control, label check in GSE125632, partial reprogramming, donor age."""
from lib import *
import pickle
Z=pickle.load(open(O+'sig.pkl','rb'));W=pickle.load(open(O+'state.pkl','rb'));U,N=Z['SIG']['main'];CC=set(Z['cc']);T=W['T'];sc=W['sc']
x=T.loc['iPSC-MSC'];print('iMSC net vs proliferation',stats.spearmanr(x.net,x.prolif),'pearson',stats.pearsonr(x.net,x.prolif))
# same without cell-cycle genes in the signature
Nn=[g for g in N if g not in CC];y=[];yi=[]
for (t,k),l in W['L'].items():
    a,b=cam(l,U),cam(l,Nn);r=((a[1]-b[1])/2,(a[2]**2+b[2]**2)**.5/2)
    if t=='iPSC-MSC':y.append((k,)+r)
    if t=='iPSC':yi.append((k,)+r)
y=pd.DataFrame(y,columns=['k','net','se']).set_index('k');print('without cell-cycle genes n down',len(Nn),'iMSC',rem(y.net,y.se),'iPSC',rem([i[1] for i in yi],[i[2] for i in yi]),'spearman with prolif',stats.spearmanr(y.net,x.prolif[y.index]))
# exact paired comparison iPSC vs iMSC in cohorts with both
print('ESC-MSC meta',rem(T.loc['ESC-MSC'].net,T.loc['ESC-MSC'].net_se));print('leave one out iMSC net',{k:tuple(round(float(rem(x.net.drop(k),x.net_se.drop(k))[j]),2) for j in ('est','lo','hi')) for k in x.index})
Y=E['Own'];d=lambda a,b:Y[c(Y,a)].mean(axis=1)-Y[c(Y,b)].mean(axis=1)
for n_,l in (('MEM vs MSC',d('^MEM','^MSC')),('hPL vs MSC',d('^hPL','^MSC')),('hiPSC vs MSC',d('hIPSC','^MSC')),('hiPSC vs MEM',d('hIPSC','^MEM')),('hiPSC vs MEM no MEM4',Y[c(Y,'hIPSC')].mean(axis=1)-Y[['MEM3','MEM5','MEM7']].mean(axis=1))):a,b=cam(l,U),cam(l,N);print(n_,'up %.2f p=%.2g'%a[1::2],'down %.2f p=%.2g'%b[1::2])
def score(Y,u,n):z=Y.sub(Y.mean(axis=1),axis=0);return z.reindex(u).mean()-z.reindex(n).mean()
# GSE125632 labels
Y=E['GSE125632'].copy();Y.columns=[f'Sample_{i}' for i in range(1,21)];lab=[f'{g} D{i}' for g in ('MSC P2','MSC P11','iMSC P5','iMSC P11') for i in range(1,6)]
s0=score(Y,U,N);s1=score(Y,U,Nn);z=Y.sub(Y.mean(axis=1),axis=0);pf=z.reindex([g for g in CC if g not in N]).mean();ych=Y.reindex(['RPS4Y1','DDX3Y','KDM5D','EIF1AY','UTY']).mean()
b=pd.DataFrame({'deposited label':lab,'Y genes':ych.values,'proliferation':pf.values,'score':s0.values,'score without cell-cycle genes':s1.values},index=Y.columns);b['order-based label']=['MSC '+('late' if i%2 else 'early')+f' D{(i+1)//2}' for i in range(1,11)]+['iMSC '+('late' if i%2 else 'early')+f' D{(i+1)//2-5}' for i in range(11,21)]
print(b.round(2).to_string());b.to_csv(O+'GSE125632_label_check.csv')
w=b['score without cell-cycle genes'].values;m=w[:10].reshape(5,2);i=w[10:].reshape(5,2);print('order-based: MSC late-early paired',stats.ttest_rel(m[:,0],m[:,1]),'iMSC late-early',stats.ttest_rel(i[:,0],i[:,1]),'early iMSC-early MSC',stats.ttest_rel(i[:,1],m[:,1]),'means',m.mean(0),i.mean(0));print('deposited: MSC',w[5:10].mean()-w[:5].mean(),stats.ttest_rel(w[5:10],w[:5]));print('pooled iMSC vs MSC',stats.ttest_ind(w[10:],w[:10]))
# partial reprogramming, signature defined without this cohort
u,n=Z['SIG']['no_GSE333770'];Y=E['GSE333770'];g=lambda k:[f'{k}-{i}_Count' for i in (1,2,3)]
for nn,l in (('old vs young',Y[g('O')].mean(axis=1)-Y[g('Y')].mean(axis=1)),('partial vs old',Y[g('O-IPR')].mean(axis=1)-Y[g('O')].mean(axis=1))):a,b_=cam(l,u),cam(l,n);print(nn,'up %.2f p=%.2g'%a[1::2],'dn %.2f p=%.2g'%b_[1::2])
# donor age in GSE97311
Y=E['GSE97311'];s=score(Y,U,N);print('aged vs fetal',s[c(Y,'^aged')].mean()-s[c(Y,'^fetal')].mean(),stats.ttest_ind(s[c(Y,'^aged')],s[c(Y,'^fetal')]));l=Y[c(Y,'^aged')].mean(axis=1)-Y[c(Y,'^fetal')].mean(axis=1);print(cam(l,U),cam(l,N))
# passage dependence in the two long series
Y=E['GSE119987'];s=score(Y,U,N);r=gzip.open(M+'GSE119987/GSE119987_series_matrix.txt.gz','rt').read();ch=[[q.strip('"') for q in l.split('\t')[1:]] for l in r.split('\n') if l.startswith('!Sample_characteristics')];pdl=[float(q.split(': ')[1]) for q in [h for h in ch if h[0].startswith('population doubling')][0]]
o=pd.DataFrame({'line':[q.split('_p')[0] for q in Y],'pdl':pdl,'score':s.values});print('per line spearman',{k:round(stats.spearmanr(v.pdl,v.score)[0],2) for k,v in o.groupby('line')});o.to_csv(O+'GSE119987_scores.csv',index=False)
Y=E['GSE139669'];s=score(Y,U,N);o=pd.DataFrame({'line':['Yub622' if 'Yub' in q else 'hMSC' for q in Y],'passage':[int(q.split()[-1]) for q in Y],'score':s.values});print({k:round(stats.spearmanr(v.passage,v.score)[0],2) for k,v in o.groupby('line')});o.to_csv(O+'GSE139669_scores.csv',index=False)
