import pickle,numpy as np,pandas as pd
from scipy import stats
Z=pickle.load(open('work/main.pkl','rb'));X=Z['X'];MOD=Z['MOD'];P=Z['P']
def t(b,a):
    v=(X[b].var(axis=1)*(len(b)-1)+X[a].var(axis=1)*(len(a)-1))/(len(a)+len(b)-2);s=np.sqrt(v);return (X[b].mean(axis=1)-X[a].mean(axis=1))/((s+s.median())*np.sqrt(1/len(a)+1/len(b)))
def cam(t,s,r=.01):
    m=len(s);n=len(t);z=pd.Series(stats.norm.ppf((stats.rankdata(t)-.5)/n),index=t.index);a=z[s].mean()-z.drop(s).mean();return round(a,2),2*stats.norm.sf(abs(a)/(z.var()*((1+(m-1)*r)/m+1/(n-m)))**.5)
g=lambda k:[c for c in X if c.lower().startswith(k)]
I,S,E,H=g('hipsc'),g('msc'),g('mem'),g('hpl');D={'iPSC v MEM':(I,E),'iPSC v MEM noMEM4':(I,[c for c in E if c!='MEM4']),'iPSC v hPL':(I,H),'iPSC v MSC':(I,S),'iPSC v MSC LA only':([c for c in I if '5-2' not in c],[c for c in S if 'BM' not in c]),'MEM v MSC':(E,S),'MEM noMEM4 v MSC':([c for c in E if c!='MEM4'],S)}
for k,(b,a) in D.items():
    T=t(b,a);print(k,len(b),len(a),{m:tuple(float('%.2g'%q) for q in cam(T,MOD[m].split())) for m in ('CS/DS synthesis','HS synthesis','Lysosomal degradation')})
c=Z['core'];d=X[I].mean(axis=1)-X[[x for x in S+E+H if x!='MEM4']].mean(axis=1);print('core w/o MEM4',d[c].round(2).to_dict())
