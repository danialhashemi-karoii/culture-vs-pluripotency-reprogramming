"""Loads every cohort and defines comparisons. Set P4_DL (downloads), P4_RES (own results), P4_OUT."""
import pandas as pd,numpy as np,gzip,glob,io,re,os,openpyxl,warnings
from scipy import stats
from statsmodels.stats.multitest import multipletests as mt
warnings.filterwarnings('ignore');pd.set_option('display.width',230,'display.max_rows',400,'display.max_columns',40)
D=os.environ.get('P4_DL','downloads/');M=D+'m/';RES=os.environ.get('P4_RES','../gag_pathway/inputs/');O=os.environ.get('P4_OUT','results/')
hg=pd.read_csv(D+'hgnc.txt',sep='\t',dtype=str);hg=hg[hg.locus_group=='protein-coding gene'];PC=set(hg.symbol);ENS=dict(zip(hg.ensembl_gene_id,hg.symbol));ENT=dict(zip(hg.entrez_id,hg.symbol))
PREV={p:s for s,x in zip(hg.symbol,hg.prev_symbol) if isinstance(x,str) for p in x.split('|') if p not in PC}
sym=lambda i:i if i in PC else PREV.get(i)
def rna(d,mp=None):
    d=d.apply(pd.to_numeric,errors='coerce').dropna();d.index=[(mp.get(str(i).split('.')[0]) if mp else sym(str(i))) for i in d.index]
    d=d[pd.notna(d.index)].groupby(level=0).sum();d=np.log2(d/d.sum()*1e6+1);return d[d.max(axis=1)>1]
def annot(g):
    a=pd.read_csv(io.StringIO(gzip.open(D+g+'.gz','rt',errors='replace').read().split('!platform_table_begin\n')[1].split('!platform_table_end')[0]),sep='\t',usecols=['ID','Gene symbol'],dtype=str,quoting=3).dropna().set_index('ID')['Gene symbol']
    return a.str.split('///').str[0].map(sym).dropna()
AN={}
def arr(a,g,f=None):
    r=gzip.open(M+(f or f'{a}/{a}_series_matrix.txt.gz'),'rt').read();ti=[x.strip('"') for x in [l for l in r.split('\n') if l.startswith('!Sample_title')][0].split('\t')[1:]]
    e=pd.read_csv(io.StringIO(r.split('!series_matrix_table_begin\n')[1].split('!series_matrix_table_end')[0]),sep='\t',index_col=0).apply(pd.to_numeric,errors='coerce').dropna();e.columns=ti;e.index=e.index.astype(str)
    if e.max().max()>100:e=np.log2(e.clip(lower=32))
    A=AN.setdefault(g,annot(g));e=e[e.index.isin(A.index)];s=A.reindex(e.index).values;o=e.mean(axis=1).values;return e.assign(s=s,o=o).sort_values('o',ascending=False).drop_duplicates('s').set_index('s').drop(columns='o')
def qn(e):
    r=np.sort(e.values,axis=0).mean(axis=1);return pd.DataFrame({c:np.interp(stats.rankdata(e[c]),np.arange(1,len(e)+1),r) for c in e},index=e.index)
c=lambda Y,*k:[x for x in Y.columns if any(re.search(i,x) for i in k)]
os.makedirs(O,exist_ok=True)
E={}
a=pd.read_csv(M+'GSE332751/GSE332751_expression_matrix_TPM.tsv.gz',sep='\t',index_col=0).drop(columns='gene_symbol');E['GSE332751']=rna(a,ENS)
a=pd.read_csv(M+'GSE233634/GSE233634_gene_FPKM.txt.gz',sep='\t',index_col=0);E['GSE233634']=rna(a[[i for i in a if re.match(r'P\d+_\d',i)]],ENS)
a=pd.read_csv(M+'GSE276163/GSE276163_ASCs_mRNA_readcount.txt.gz',sep='\t',dtype={'gene_name':str});a=a.set_index('gene_name');a.columns=['D1_p5','D1_p10','D1_p15','D2_p5','D2_p10','D2_p15','D3_p5','D3_p10','D3_p15','D4_p5','D4_p10','D5_p5','D5_p10','D6_p5','D6_p10'];E['GSE276163']=rna(a)
a=pd.read_csv(M+'GSE178514/GSE178514_AllGeneFPKM_mRNA.txt.gz',sep='\t',index_col=0);a.columns=[re.sub(r'P(\d+?)(393|411|413)-FPKM',r'D\2_p\1',i) for i in a];E['GSE178514']=rna(a,ENT)
a=pd.read_csv(M+'GSE137186/GSE137186_raw.counts.txt.gz',sep='\t',low_memory=False);n=[re.search(r'(PN\d+_p\d+(_a)?)\.BAM',str(i)) for i in a.columns];a=a.iloc[3:].set_index('Feature') if a.Feature.iloc[1]=='SampleName' else a.set_index('Feature')
a=a[[i for i in a if re.search(r'Sample_\d+\.PN',i)]];a=a.loc[:,~a.columns.str.contains(r'_a\.BAM')];a.columns=[re.search(r'PN\d+_p\d+',i).group() for i in a.columns];E['GSE137186']=rna(a,ENS if str(a.index[50]).startswith('ENSG') else None)
a=pd.read_csv(D+'ifn.gz',sep='\t',index_col=0);a=a[[i for i in a if 'DMEM' in i]];a.columns=[re.sub(r'.*Donor (\d).*Passage (\d)',r'D\1_p\2',i) for i in a];E['GSE291956']=rna(a)
a=pd.read_csv(M+'GSE333770/GSE333770_GEO_upload_raw_counts.csv.gz',index_col=0,low_memory=False);E['GSE333770']=rna(a[[i for i in a if i.endswith('_Count')]],ENS)
a=arr('GSE56530','GPL570');a.columns=[f"{'inv' if '/inv' in i else 'n'}_T{re.search('T([12])',i).group(1)}_{re.search(r'T[12] ([YS])',i).group(1)}_D{re.search(r'Donor ?(\d)',i).group(1)}_{re.search(r'rep(\d)',i).group(1)}" for i in a];E['GSE56530']=qn(a)
a=arr('GSE119987','GPL571');r=gzip.open(M+'GSE119987/GSE119987_series_matrix.txt.gz','rt').read();ch=[[x.strip('"') for x in l.split('\t')[1:]] for l in r.split('\n') if l.startswith('!Sample_characteristics')];don=[x.split(': ')[1] for x in ch[0]];pas=[int(x.split(': ')[1]) for x in ch[2]];a.columns=[f'{d}_p{p}' for d,p in zip(don,pas)];E['GSE119987']=a
E['GSE149171']=arr('GSE149171','an')
a=arr('GSE139669','GPL6480');E['GSE139669']=a
a37=arr('GSE37067','GPL6244','GSE37067/GSE37067-GPL6244_series_matrix.txt.gz');a54=arr('GSE54766','GPL6244');E['GSE37067']=a37;E['GSE54766']=a54
a=pd.read_csv(M+'GSE125632/GSE125632_FPKM_iMSC_manuscript.txt.gz',sep='\t',index_col=0,low_memory=False);a=a[[f'Sample_{i}' for i in range(1,21)]];a.columns=[f'{g}_D{i}' for g in ('MSC','MSCsen','iMSC','iMSCsen') for i in range(1,6)];E['GSE125632']=rna(a,ENS)
# pluripotent and iPSC-derived MSC cohorts
E['GSE310465']=rna(pd.read_csv(D+'g465.gz',sep='\t').drop_duplicates('Gene').set_index('Gene'))
b=pd.read_csv(D+'g480.gz',sep='\t',index_col=0);v=b.loc[:,'A1BG':].T;E['GSE272480']=rna(v)
w=pd.DataFrame({re.sub(r'.*GSM\d+_(.*)\.txt\.gz',r'\1',f):pd.read_csv(f,sep='\t',skiprows=1,index_col=0).iloc[:,0].groupby(level=0).sum() for f in sorted(glob.glob(M+'GSE206172/raw/*'))});E['GSE206172']=rna(w)
w={}
for f in sorted(glob.glob(D+'x128/*')):
    x=pd.read_csv(f,sep='\t',index_col=0);w[re.sub(r'.*GSM\d+_(.*)\.txt\.gz',r'\1',f)]=x.iloc[:,0].groupby(level=0).sum()
E['GSE206128']=rna(pd.DataFrame(w))
u=pd.read_csv(M+'GSE276291/GSE276291_B6MSCvsUCMSC_all.txt.gz',sep='\t');u=u.set_index('gene_id').filter(like='Expression_');E['GSE276291']=rna(u)
s=openpyxl.load_workbook(M+'GSE328274/GSE328274_gene.count.matrix.annotation.xlsx',read_only=True).worksheets[0];R=[r[:10] for r in s.iter_rows(values_only=True)];k=pd.DataFrame(R[1:],columns=R[0]).set_index('Gene id');E['GSE328274']=rna(k[['A1','A2','A3','B1','B2','B3']],ENS)
E['GSE97311']=arr('GSE97311','an');E['GSE95060']=arr('GSE95060','an');E['GSE140450']=arr('GSE140450','an');E['GSE131499']=arr('GSE131499','an')
E['GSE289438']=rna(pd.read_csv(M+'GSE289438/GSE289438_H1-iMSC_expression_matrix_TPM.csv.gz',index_col=0),ENS)
t=pd.read_csv(D+'a.gz',encoding='utf-8-sig').drop_duplicates('Geneid').set_index('Geneid').iloc[:,2:];E['GSE310818']=rna(t)
q=pd.read_csv(D+'c.gz',sep='\t').drop(columns='EnsemblID').dropna().set_index('Symbols');E['GSE242158']=rna(q)
A=pd.read_csv(D+'f658.gz',index_col=0);E['GSE264658']=rna(A)
X=pd.read_csv(RES+'expression_matrix_rma_symbols.csv.gz',index_col=0);X.index=[sym(str(i)) for i in X.index];X=X[pd.notna(X.index)];X=X[~X.index.duplicated()];E['Own']=X
f=glob.glob(M+'GSE287058/raw/*ft_counts*');E['GSE287058']=rna(pd.DataFrame({re.search(r'_([A-Z]+\d)_ft',i).group(1):pd.read_csv(i,sep='\t',header=None,index_col=0).iloc[:,0] for i in f}))
f=[i for i in glob.glob(M+'GSE227766/raw/*') if re.search(r'_(C|Q|IR|E)\d_RNA',i)];E['GSE227766']=rna(pd.DataFrame({re.search(r'_([A-Z]+\d)_RNA',i).group(1):pd.read_csv(i,sep='\t',header=None,index_col=0).iloc[4:,0] for i in f}),ENS)
def cam(l,S,r=.01):
    """competitive shift in SD units and its SE (normal scores, inter-gene correlation r)"""
    l=l.dropna();S=[x for x in S if x in l.index];m=len(S);n=len(l)
    if m<10:return m,np.nan,np.nan,np.nan
    z=pd.Series(stats.norm.ppf((stats.rankdata(l)-.5)/n),index=l.index);y=z[S];d=y.mean()-z.drop(S).mean();se=(z.var()*((1+(m-1)*r)/m+1/(n-m)))**.5;return m,d,se,2*stats.norm.sf(abs(d/se))
def rem(d,se):
    """DerSimonian-Laird random effects with Hartung-Knapp interval"""
    d=np.array(d,float);v=np.array(se,float)**2;w=1/v;mu=(w*d).sum()/w.sum();Q=(w*(d-mu)**2).sum();k=len(d);t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum()));w=1/(v+t2);mu=(w*d).sum()/w.sum();s=max((w*(d-mu)**2).sum()/(k-1)/w.sum(),0)**.5;h=stats.t.ppf(.975,k-1)*s
    return dict(k=k,est=mu,lo=mu-h,hi=mu+h,p=2*stats.t.sf(abs(mu/s),k-1),I2=max(0,1-(k-1)/Q) if Q>0 else 0,tau2=t2)
