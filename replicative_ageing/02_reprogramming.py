"""Signature in iPSCs, iPSC-derived MSCs (iMSC), ESC-derived MSCs, matched-gene control, time courses, donor-matched cohort."""
from lib import *
import pickle
Z=pickle.load(open(O+'sig.pkl','rb'));SIG=Z['SIG'];U,N=SIG['main'];CC=Z['cc'];sub=Z['sub']
diff=lambda Y,b,a:Y[b].mean(axis=1)-Y[a].mean(axis=1)
G={}  # cohort -> groups
Y=E['Own'];G['Own']=dict(prim=c(Y,'^MEM'),ps=c(Y,'hIPSC'))
Y=E['GSE310818'];G['GSE310818']=dict(prim=c(Y,'BJ_FB'),ps=c(Y,'BJ_iPSC'))
Y=E['GSE242158'];G['GSE242158']=dict(prim=c(Y,'^BJ'),ps=c(Y,'^OSKM_'),esc=c(Y,'^H9'))
Y=E['GSE264658'];G['GSE264658']=dict(prim=c(Y,'ADSC'),ps=c(Y,'CiPS'))
Y=E['GSE37067'];G['GSE37067']=dict(prim=c(Y,'early'),late=c(Y,'late'),ps=c(Y,'iPSC'))
Y=E['GSE97311'];G['GSE97311']=dict(prim=c(Y,'^aged MSC','^fetal MSC'),ps=c(Y,'^iPSC'),esc=c(Y,'^H[19]'),im=[x for x in c(Y,'^iMSC') if 'hESC' not in x],em=c(Y,'^iMSC \\(hESC'))
Y=E['GSE310465'];G['GSE310465']=dict(prim=c(Y,'^Bone','^Adipose','^Dental'),ps=c(Y,'^iPS_'),im=c(Y,'(crest|Somite|mesoderm|mesenchyme)-derived_mes'))
Y=E['GSE272480'];G['GSE272480']=dict(prim=c(Y,'^(BM|AD|UC|CP|CV|DP)-MSC'),ps=c(Y,'^hiPSC'),im=c(Y,'iMSC','^NC-MSC-MP6'))
Y=E['GSE140450'];G['GSE140450']=dict(prim=c(Y,'^BMSC'),ps=c(Y,'iPS d0'),im=c(Y,'^iPS-MSC'))
Y=E['GSE206172'];G['GSE206172']=dict(prim=c(Y,'^h(AC|BM|UC)'),im=c(Y,'^XF'))
Y=E['GSE276291'];G['GSE276291']=dict(prim=c(Y,'UCMSC'),im=c(Y,'B6MSC'))
Y=E['GSE328274'];G['GSE328274']=dict(prim=c(Y,'^A'),im=c(Y,'^B'))
Y=E['GSE95060'];G['GSE95060']=dict(prim=c(Y,r'^MSC\d_TCP'),im=c(Y,r'^iMSC\d_TCP'))
Y=E['GSE131499'];nt=lambda p:[x for x in c(Y,p) if '-T' not in x];G['GSE131499']=dict(prim=nt('^1[23] native'),im=nt('^1[23] (TEX|ARG)'),em=nt('^34 '))
Y=E['GSE125632'];G['GSE125632']=dict(prim=c(Y,'^MSC'),im=c(Y,'^iMSC'))
Y=E['GSE289438'];G['GSE289438']=dict(prim=c(Y,'^(AD|BM|UC)_'),esc=c(Y,r'^H1_\d'),em=c(Y,'^H1_MSCs'))
nm=dict(ps='iPSC',esc='ESC',im='iPSC-MSC',em='ESC-MSC',late='late MSC');L={}
for k,g in G.items():
    for t in nm:
        if t in g:L[(nm[t],k)]=diff(E[k],g[t],g['prim'])
print({k:{a:len(b) for a,b in g.items()} for k,g in G.items()})
def row(l,U,N):
    a=cam(l,U);b=cam(l,N);l=l.dropna();C=[x for x in CC if x in l.index];u=l.reindex(U).dropna();n=l.reindex(N).dropna()
    # combined: up minus down
    return dict(up=a[1],up_se=a[2],up_p=a[3],dn=b[1],dn_se=b[2],dn_p=b[3],net=(a[1]-b[1])/2,net_se=(a[2]**2+b[2]**2)**.5/2,up_med=u.median()-l.median(),dn_med=n.median()-l.median(),prolif=cam(l,CC)[1],nU=len(u),nN=len(n))
def table(U,N):return pd.DataFrame({k:row(l,U,N) for k,l in L.items()}).T
T=table(U,N);T['p_net']=2*stats.norm.sf(abs(T.net/T.net_se));T['fdr_net']=mt(T.p_net,method='fdr_bh')[1];print(T.round(2).to_string());T.to_csv(O+'cell_state_tests.csv')
mr=[]
for s,(u,n) in SIG.items():
    t=table(u,n)
    for ty in ('iPSC','iPSC-MSC'):
        x=t.loc[ty]
        for a in ('up','dn','net'):mr.append(dict(signature=s,state=ty,arm=a,**rem(x[a],x[a+'_se'])))
        if s=='main':
            for drop in ['GSE140450']:
                y=x.drop(drop);[mr.append(dict(signature='main, without '+drop,state=ty,arm=a,**rem(y[a],y[a+'_se']))) for a in ('up','dn','net')]
for k,g_ in sub.items():
    a='up' if k.startswith('up') else 'dn'
    for ty in ('iPSC','iPSC-MSC'):
        w=[cam(L[i],g_)[1:3] for i in L if i[0]==ty and pd.notna(cam(L[i],g_)[1])];mr.append(dict(signature=k,state=ty,arm=a,**rem([i[0] for i in w],[i[1] for i in w])))
# proliferation genes removed
u=[x for x in U if x not in CC];n=[x for x in N if x not in CC];print('removed cc',len(U)-len(u),len(N)-len(n))
mr=pd.DataFrame(mr);print(mr.round(3).to_string());mr.to_csv(O+'meta_analysis.csv',index=False)
# difference iPSC vs iMSC on same cohorts
sh=[k for k,g in G.items() if 'ps' in g and 'im' in g];print('cohorts with all three states',sh)
def score(Y,U,N,ref):
    z=Y.sub(Y[ref].mean(axis=1),axis=0);sd=1;return z.reindex(U).mean()-z.reindex(N).mean()
rt=[]
for k in sh:
    s=score(E[k],U,N,G[k]['prim']);a,b=s[G[k]['ps']].mean(),s[G[k]['im']].mean();rt.append((k,a,b,b/a,s[G[k]['prim']].std(),stats.ttest_ind(s[G[k]['im']],s[G[k]['prim']],equal_var=False).pvalue))
print(pd.DataFrame(rt,columns=['cohort','iPSC-prim','iMSC-prim','fraction kept','sd prim','welch p']).round(3).to_string());pd.DataFrame(rt,columns=['cohort','ipsc','imsc','fraction_kept','sd_primary','welch_p']).to_csv(O+'fraction_kept.csv',index=False)
# matched genes: same iPSC change and same primary expression, not in signature
rng=np.random.default_rng(1);mg=[]
bad=set(SIG['no_GSE332751'][0])|set(SIG['no_GSE332751'][1])|set(SIG['all7'][0])|set(SIG['all7'][1])|set(U)|set(N)
for k in sh:
    p=L[('iPSC',k)];i=L[('iPSC-MSC',k)];x=E[k][G[k]['prim']].mean(axis=1);d=pd.DataFrame({'p':p,'i':i,'x':x}).dropna();pool=d[~d.index.isin(bad)]
    for a,S in (('up',U),('dn',N)):
        S_=[g for g in S if g in d.index];sp,sx=d.p.std(),d.x.std();cand=[np.argsort((((pool.p.values-d.p[g])/sp)**2+((pool.x.values-d.x[g])/sx)**2))[:30] for g in S_];o=d.i[S_].mean();iv=pool.i.values
        m=np.array([np.mean([iv[rng.choice(q)] for q in cand]) for _ in range(2000)]);mg.append((k,a,len(S_),d.p[S_].mean(),o,m.mean(),*np.percentile(m,[2.5,97.5]),2*min((1+(m<=o).sum())/2001,(1+(m>=o).sum())/2001)))
mg=pd.DataFrame(mg,columns=['cohort','arm','n','ipsc_change','imsc_change','matched_mean','lo','hi','p']);print(mg.round(3).to_string());mg.to_csv(O+'matched_genes.csv',index=False)
# per-sample scores in each cohort
sc=[]
for k,g in G.items():
    s=score(E[k],U,N,g['prim']);inv={x:t for t,v in g.items() for x in v}
    for x,v in s.items():sc.append((k,x,inv.get(x,''),v))
for k,ref in (('GSE206128',c(E['GSE206128'],'XF-iMSC')),('GSE54766',c(E['GSE54766'],'d35')),('GSE333770',c(E['GSE333770'],'^Y-'))):
    u_,n_=(U,N) if k!='GSE333770' else SIG['no_GSE333770'];s=score(E[k],u_,n_,ref);sc+=[(k,x,'',v) for x,v in s.items()]
sc=pd.DataFrame(sc,columns=['cohort','sample','state','score']);sc.to_csv(O+'sample_scores.csv',index=False)
for k in ('GSE125632','GSE97311','GSE37067','GSE54766','GSE206128','GSE333770','GSE140450','GSE131499','GSE289438','GSE310465'):print(k,sc[sc.cohort==k].set_index('sample').score.round(2).to_dict())
Y=E['GSE310818'];s=score(Y,U,N,c(Y,'BJ_FB'));print({t:s[c(Y,'^BJ_'+t+'_')].round(2).tolist() for t in ('FB','D6','D16','D24','iPSC')})
X=pd.DataFrame({f'{a} {b}':l for (a,b),l in L.items()});X.insert(0,'list',['up' if g in set(U) else 'down' if g in set(N) else '' for g in X.index]);X[X.list!=''].sort_values('list').to_csv(O+'signature_states.csv')
# gene level: how many reset genes stay reset
ip=pd.DataFrame({k[1]:l for k,l in L.items() if k[0]=='iPSC'});im=pd.DataFrame({k[1]:l for k,l in L.items() if k[0]=='iPSC-MSC'});gl=[]
for a,S,s_ in (('up',U,-1),('down',N,1)):
    x=pd.DataFrame({'ip':ip.median(axis=1).reindex(S)*s_,'fi':(ip.reindex(S)*s_>.4).sum(axis=1)/ip.reindex(S).notna().sum(axis=1),'im':im.median(axis=1).reindex(S)*s_,'fm':(im.reindex(S)*s_>.4).sum(axis=1)/im.reindex(S).notna().sum(axis=1)});r=x[(x.ip>.58)&(x.fi>=.7)];k=r[(r.im>.58)&(r.fm>=.7)];b=r[(r.im<.2)];gl.append((a,len(S),len(r),len(k),len(b)));print(a,'signature',len(S),'reset in iPSC',len(r),'kept in iMSC',len(k),list(k.index),'returned (median<.2)',len(b),list(b.index))
pickle.dump(dict(L=L,G=G,T=T,sc=sc,mg=mg,mr=mr,sh=sh,gl=gl),open(O+'state.pkl','wb'))
