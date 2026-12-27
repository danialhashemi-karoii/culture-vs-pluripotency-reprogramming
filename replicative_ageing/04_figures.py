"""Figures 1-6 and S1 from the result tables."""
from lib import *
import pickle,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#999999','axes.labelcolor':'#191919','xtick.color':'#444444','ytick.color':'#191919','pdf.fonttype':42,'axes.linewidth':.7,'axes.titlesize':8.5,'axes.titleweight':'bold','axes.titlelocation':'left'})
BL,OR,AQ,GR='#257de0','#f47230','#00b894','#8a8a8a';F=O+'figures/';os.makedirs(F,exist_ok=True)
Z=pickle.load(open(O+'sig.pkl','rb'));W=pickle.load(open(O+'state.pkl','rb'));U,N=Z['SIG']['main'];T=W['T'];sc=W['sc'];mr=W['mr'];st=pd.read_csv(O+'signature_tests.csv',index_col=0)
def save(f,n):
    f.savefig(F+n+'.png',dpi=300,bbox_inches='tight');f.savefig(F+n+'.pdf',bbox_inches='tight');f.savefig(F+n+'.tif',dpi=300,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'});plt.close(f)
def lab(ax,s,x=-.02):ax.annotate(s,(0,1),xycoords='axes fraction',xytext=(-26,12),textcoords='offset points',fontsize=12,fontweight='bold')
def zero(ax,v=False):(ax.axvline if v else ax.axhline)(0,color='#bbbbbb',lw=.8,zorder=0)
def forest(ax,names,d,se,col,meta=None,xl=''):
    n=len(names);y=np.arange(n)[::-1]+(1.4 if meta else 0);zero(ax,True);ax.errorbar(d,y,xerr=1.96*np.array(se),fmt='o',ms=5.5,color=col,elinewidth=1.4,mec='white',mew=.6)
    t=list(y);l=list(names)
    if meta:ax.fill([meta['lo'],meta['est'],meta['hi'],meta['est']],[0,.28,0,-.28],color='#191919');t.append(0);l.append('Random effects')
    ax.set_yticks(t);ax.set_yticklabels(l);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_xlabel(xl);ax.set_ylim(-.7,max(t)+.7)
def strip(ax,gr,cols,seed=0):
    rng=np.random.default_rng(seed)
    for i,(k,v) in enumerate(gr):
        ax.scatter(i+rng.uniform(-.13,.13,len(v)),v,s=26,color=cols[i],edgecolor='white',lw=.6,zorder=3);ax.plot([i-.27,i+.27],[np.mean(v)]*2,color='#191919',lw=1.6,zorder=2)
    ax.set_xticks(range(len(gr)));ax.set_xticklabels([k for k,_ in gr]);ax.set_xlim(-.6,len(gr)-.4);zero(ax)
# Figure 1
P,V=Z['P'],Z['V'];H=P[Z['disc']].join(V,how='left').reindex(U+N);H=H.loc[list(H.loc[U].median(axis=1).sort_values(ascending=False).index)+list(H.loc[N].median(axis=1).sort_values(ascending=False).index)]
f=plt.figure(figsize=(7.4,7.6));g=f.add_gridspec(2,2,width_ratios=[1.15,1],height_ratios=[1,1.15],wspace=.75,hspace=.38)
ax=f.add_subplot(g[:,0]);cm=LinearSegmentedColormap.from_list('d',['#1c5cab','#8fbdf0','#f0f0f0','#f7ae88','#b8430c']);cm.set_bad('#ffffff');im=ax.imshow(np.ma.masked_invalid(H.values),aspect='auto',cmap=cm,vmin=-2,vmax=2,interpolation='nearest')
ax.set_xticks(range(H.shape[1]));ax.set_xticklabels(H.columns,rotation=90,fontsize=7);ax.axhline(len(U)-.5,color='white',lw=3);ax.axvline(len(Z['disc'])-.5,color='white',lw=3);ax.set_yticks([len(U)/2,len(U)+len(N)/2]);ax.set_yticklabels([f'{len(U)} up',f'{len(N)} down'],rotation=90,va='center');ax.tick_params(length=0);[s.set_visible(False) for s in ax.spines.values()]
ax.text(len(Z['disc'])/2-.5,-2.5,'Discovery',ha='center');ax.text(len(Z['disc'])+len(V.columns)/2-.5,-2.5,'Validation',ha='center');lab(ax,'a')
cb=f.colorbar(im,ax=ax,orientation='horizontal',fraction=.03,pad=.14);cb.set_label('log2 change, late vs early passage');cb.outline.set_visible(False)
ax=f.add_subplot(g[0,1]);v=st[st.type=='validation'];n=len(v);y=np.arange(n)[::-1]+1.4;zero(ax,True)
for a,cl,o,nm in (('up',OR,.14,'59 up genes'),('dn',BL,-.14,'78 down genes')):
    ax.errorbar(v[a+'_eff'],y+o,xerr=1.96*v[a+'_se'],fmt='o',ms=5.5,color=cl,elinewidth=1.4,mec='white',mew=.6,label=nm);m=rem(v[a+'_eff'],v[a+'_se']);ax.errorbar([m['est']],[o],xerr=[[m['est']-m['lo']],[m['hi']-m['est']]],fmt='D',ms=6,color=cl,elinewidth=1.8,mec='white',mew=.6)
ax.set_yticks(list(y)+[0]);ax.set_yticklabels(list(v.index)+['Random effects']);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_xlabel('Shift, late vs early passage (SD)');ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.4,1),ncol=2,fontsize=7,handletextpad=.1,columnspacing=.8);lab(ax,'b')
ax=f.add_subplot(g[1,1]);v=st[st.type.isin(['quiescence','stress senescence'])];nn=[i if 'GSE' not in i else 'WI-38, contact' for i in v.index];nn=['WI-38, irradiation' if i=='IR' else 'WI-38, etoposide' if i=='Etoposide' else i.replace('serum withdrawal','low serum') for i in nn];y=np.arange(len(v))[::-1]+np.r_[np.full(9,.6),0,0];zero(ax,True)
for a,cl,o in (('up',OR,.14),('dn',BL,-.14)):ax.errorbar(v[a+'_eff'],y+o,xerr=1.96*v[a+'_se'],fmt='o',ms=5.5,color=cl,elinewidth=1.4,mec='white',mew=.6)
ax.set_yticks(y);ax.set_yticklabels(nn);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_xlabel('Shift, arrested vs proliferating (SD)');lab(ax,'c');save(f,'Figure1')
# Figure 2
M_=lambda s,t,a:mr[(mr.signature==s)&(mr.state==t)&(mr.arm==a)].iloc[0].to_dict()
f,A=plt.subplots(2,3,figsize=(7.6,5.6),sharex='col',gridspec_kw=dict(wspace=.12,hspace=.32,height_ratios=[9,10]))
for r,(t,cl,tt) in enumerate((('iPSC',BL,'iPSC vs somatic cells'),('iPSC-MSC',OR,'iPSC-derived MSC vs primary MSC'))):
    x=T.loc[t]
    for j,(a,h) in enumerate((('up','Late-passage up genes'),('dn','Late-passage down genes'),('net','Net shift'))):
        ax=A[r,j];forest(ax,['This study' if i=='Own' else i for i in x.index],x[a],x[a+'_se'],cl,M_('main',t,a),'Shift (SD)' if r else '');ax.set_title((tt+'\n' if j==0 else '\n')+h,fontsize=8,fontweight='bold' if j==0 else 'normal',loc='left')
        if j:ax.set_yticklabels([])
    lab(A[r,0],'ab'[r]);A[r,0].texts[-1].set_position((-70,18))
save(f,'Figure2')
# Figure 3
f,A=plt.subplots(1,4,figsize=(7.6,2.7),gridspec_kw=dict(wspace=.38))
for i,(k,ax) in enumerate(zip(W['sh'],A)):
    s=sc[sc.cohort==k];fr=pd.read_csv(O+'fraction_kept.csv',index_col=0).fraction_kept[k];strip(ax,[(n,s[s.state==z].score.values) for n,z in (('MSC','prim'),('iPSC','ps'),('iMSC','im'))],[GR,BL,OR]);ax.set_title(f'{k}\n{fr*100:.0f}% of shift kept',fontsize=8,fontweight='normal')
A[0].set_ylabel('Replicative ageing score (log2)');save(f,'Figure3')
# Figure 4
f,A=plt.subplots(1,3,figsize=(7.6,3.1),gridspec_kw=dict(wspace=1.15,width_ratios=[1,.8,1]))
ax=A[0];zero(ax,True);kk=list(Z['sub']);y=np.arange(4)[::-1]
for t,cl,o,nm in (('iPSC',BL,.13,'iPSC'),('iPSC-MSC',OR,-.13,'iMSC')):
    q=mr[mr.signature.isin(kk)&(mr.state==t)].set_index('signature').loc[kk];ax.errorbar(q.est,y+o,xerr=[q.est-q.lo,q.hi-q.est],fmt='o',ms=6,color=cl,elinewidth=1.5,mec='white',mew=.6,label=nm)
ax.set_yticks(y);ax.set_yticklabels([f"{k.split(',')[0].capitalize()}, {'arrest-linked' if 'also' in k else 'not arrest-linked'}\n({len(Z['sub'][k])} genes)" for k in kk]);ax.tick_params(axis='y',length=0);ax.set_ylim(-.6,3.6);ax.set_xlabel('Shift (SD)');ax.legend(frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.4,1),handletextpad=.1);lab(ax,'a');A[0].texts[-1].set_position((-90,16))
ax=A[1];m=W['mg'];zero(ax,True);y=np.arange(8)[::-1];m=m.sort_values(['arm','cohort'],ascending=[False,True]);ax.barh(y,m.hi-m.lo,left=m.lo,height=.5,color='#d9d9d9',label='Matched genes, 95%');ax.scatter(m.imsc_change,y,s=30,color=OR,edgecolor='white',lw=.6,zorder=3,label='Signature genes');ax.set_yticks(y);ax.set_yticklabels([f"{c_}, {'up' if a=='up' else 'down'}" for c_,a in zip(m.cohort,m.arm)]);ax.tick_params(axis='y',length=0);ax.set_xlabel('iMSC vs MSC (log2)');ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.3,1),fontsize=7);lab(ax,'b');ax.texts[-1].set_position((-80,16))
ax=A[2];zero(ax,True);ss=['main','four','all7','no_GSE276163','no_GSE178514','no_GSE137186','no_GSE291956','no_GSE332751','strict'];nmz={'main':'Main','four':'Without GSE333770','all7':'All 7 cohorts','strict':'Threshold 0.58'};y=np.arange(len(ss))[::-1]
for t,cl,o in (('iPSC',BL,.15),('iPSC-MSC',OR,-.15)):
    q=pd.DataFrame([M_(s,t,'net') for s in ss]);ax.errorbar(q.est,y+o,xerr=[q.est-q.lo,q.hi-q.est],fmt='o',ms=5,color=cl,elinewidth=1.4,mec='white',mew=.6)
ax.set_yticks(y);ax.set_yticklabels([nmz.get(s,s.replace('no_','Without ')) for s in ss]);ax.tick_params(axis='y',length=0);ax.set_xlabel('Net shift (SD)');lab(ax,'c');ax.texts[-1].set_position((-78,16));[a.spines['left'].set_visible(False) for a in A];save(f,'Figure4')
# Figure 5
f,A=plt.subplots(2,2,figsize=(7.2,5.4),gridspec_kw=dict(wspace=.28,hspace=.5));A=A.ravel()
def course(ax,gr,title,cols):
    strip(ax,gr,cols);ax.plot(range(len(gr)),[np.mean(v) for _,v in gr],color='#bbbbbb',lw=1.5,zorder=1);ax.set_title(title,fontsize=8);ax.set_ylabel('Replicative ageing score (log2)')
q=sc[sc.cohort=='GSE310818'].set_index('sample').score;course(A[0],[(n,q[[i for i in q.index if i.startswith(p)]].values) for n,p in (('Fibroblast','BJ_FB'),('d6','BJ_D6_'),('d16','BJ_D16_'),('d24','BJ_D24_'),('iPSC','BJ_iPSC'))],'Reprogramming, BJ (GSE310818)',[GR,'#666666','#666666','#666666',BL])
q=sc[sc.cohort=='GSE54766'].set_index('sample').score;course(A[1],[('iPSC' if d=='d0' else d,q[[i for i in q.index if (i.startswith('iPSC_') if d=='d0' else re.search('_'+d+r'\b',i))]].values) for d in ('d0','d7','d14','d21','d28','d35')],'iPSC to iMSC (GSE54766)',[BL]+['#666666']*4+[OR]);print(q.round(2).to_dict())
q=sc[sc.cohort=='GSE140450'].set_index('sample').score;print(q.round(2).to_dict())
course(A[2],[(n,q[[i for i in q.index if re.search(p,i)]].values) for n,p in (('iPSC','iPS d0'),('d2','^d2-'),('d8','^d8-'),('d10','^d10-'),('d14','^d14-'),('iMSC','^iPS-MSC'),('BM\nMSC','^BMSC'))],'iPSC to iMSC (GSE140450)',[BL]+['#666666']*4+[OR,GR])
q=sc[sc.cohort=='GSE206128'].set_index('sample').score;print(q.round(2).to_dict());course(A[3],[(n,q[[i for i in q.index if re.search(p,i)]].values) for n,p in (('iPSC','iPSC|1231A3|hiPS'),('NCC\nd10','^NCC_D10'),('NCC\nPN0','^NCC.*PN0'),('NCC\nPN2','^NCC.*PN2'),('NCC\nPN4','^NCC.*PN4'),('NCC\nPN7','^NCC.*PN7'),('iMSC','XF-iMSC'))],'iPSC through neural crest (GSE206128)',[BL]+['#666666']*5+[OR])
[lab(a,s) for a,s in zip(A,'abcd')];save(f,'Figure5')
# Figure 6
f,A=plt.subplots(2,2,figsize=(7.2,5.6),gridspec_kw=dict(wspace=.6,hspace=.5));A=A.ravel()
ax=A[0];x=T[T.index.get_level_values(0).isin(['ESC','ESC-MSC'])];nn=[f"{'ESC' if a=='ESC' else 'ESC-derived MSC'}, {b}" for a,b in x.index];o=np.argsort([0 if 'derived' not in i else 1 for i in nn],kind='stable');x=x.iloc[o];y=np.arange(len(x))[::-1];zero(ax,True);[ax.errorbar(d,yy,xerr=1.96*s,fmt='o',ms=6,color=BL if a=='ESC' else OR,elinewidth=1.4,mec='white',mew=.6) for d,s,yy,a in zip(x.net,x.net_se,y,x.index.get_level_values(0))];ax.set_yticks(y);ax.set_yticklabels([nn[i] for i in o],fontsize=7);ax.set_xlabel('Net shift vs primary somatic cells (SD)');ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_title('Cells that were never aged',fontsize=8);ax.set_ylim(-.6,len(x)-.4)
ax=A[1];x=T.loc['iPSC-MSC'];ax.scatter(x.prolif,x.net,s=34,color=OR,edgecolor='white',lw=.6,zorder=3);zero(ax);zero(ax,True)
off={'GSE272480':(-46,0),'GSE310465':(4,5),'GSE206172':(5,-7),'GSE125632':(-46,-4),'GSE328274':(-8,-11),'GSE97311':(-20,7),'GSE140450':(-22,6),'GSE276291':(5,-2),'GSE131499':(-46,-2),'GSE95060':(6,-2)}
[ax.annotate(k,(a,b),xytext=off.get(k,(4,4)),textcoords='offset points',fontsize=6.3,color='#444444') for k,a,b in zip(x.index,x.prolif,x.net)];ax.set_xlabel('Proliferation gene shift (SD)');ax.set_ylabel('Net ageing shift (SD)');ax.set_title('iMSC vs primary MSC by cohort',fontsize=8);ax.margins(x=.14)
q=sc[sc.cohort=='GSE97311'];ax=A[2];s=q.set_index('sample').score;g_=lambda p,no='@':[v for i,v in s.items() if re.search(p,i) and not re.search(no,i)];strip(ax,[('Aged\nMSC',g_('^aged MSC')),('Foetal\nMSC',g_('^fetal MSC')),('iPSC',g_('^iPSC')),('iMSC',g_('^iMSC','hESC')),('ESC-\nMSC',g_('hESC'))],[GR,GR,BL,OR,AQ]);ax.set_ylabel('Replicative ageing score (log2)');ax.set_title('Donor age (GSE97311)',fontsize=8);print({k:len(g_(p)) for k,p in (('a','^aged MSC'),('f','^fetal'))})
ax=A[3];s=sc[sc.cohort=='GSE333770'].set_index('sample').score;strip(ax,[('Young',s[[f'Y-{i}_Count' for i in (1,2,3)]].values),('Old',s[[f'O-{i}_Count' for i in (1,2,3)]].values),('Old, partially\nreprogrammed',s[[f'O-IPR-{i}_Count' for i in (1,2,3)]].values)],[GR,GR,AQ]);ax.set_ylabel('Replicative ageing score (log2)');ax.set_title('Partial reprogramming (GSE333770)',fontsize=8)
[lab(a,s) for a,s in zip(A,'abcd')];save(f,'Figure6')
# S1
f,A=plt.subplots(2,2,figsize=(7.2,5.6),gridspec_kw=dict(wspace=.3,hspace=.5));A=A.ravel()
a=pd.read_csv(O+'GSE119987_scores.csv');[A[0].plot(v.sort_values('pdl').pdl,v.sort_values('pdl').score,'-o',ms=3.5,lw=1.1,color=['#0d366b','#257de0','#8fbdf0','#b8430c','#f47230'][i],label=k) for i,(k,v) in enumerate(a.groupby('line'))];A[0].set_xlabel('Population doublings');A[0].legend(frameon=False,ncol=3,fontsize=6.5,loc='upper left');A[0].set_ylim(top=a.score.max()+.9);A[0].set_title('Umbilical cord lines (GSE119987)',fontsize=8)
a=pd.read_csv(O+'GSE139669_scores.csv');[A[1].scatter(v.passage,v.score,s=22,color=cl,edgecolor='white',lw=.5,label=k) for (k,v),cl in zip(a.groupby('line'),(BL,OR))];A[1].set_xlabel('Passage');A[1].legend(frameon=False);A[1].set_title('Bone marrow lines (GSE139669)',fontsize=8)
b=pd.read_csv(O+'GSE125632_label_check.csv',index_col=0);x=np.arange(1,21);A[2].bar(x,b['Y genes'],color=[GR]*10+[OR]*10,width=.75);A[2].set_xticks([1,5,10,15,20]);A[2].set_xlabel('Column number in deposited table');A[2].set_ylabel('Mean Y-linked expression (log2)');A[2].set_title('GSE125632, sex-marker check',fontsize=8)
A[3].scatter(x[:10],b.score[:10],s=28,color=GR,edgecolor='white',lw=.6,label='Primary MSC');A[3].scatter(x[10:],b.score[10:],s=28,color=OR,edgecolor='white',lw=.6,label='iMSC');zero(A[3]);A[3].set_xticks([1,5,10,15,20]);A[3].set_xlabel('Column number in deposited table');A[3].legend(frameon=False,fontsize=7,loc='upper right');A[3].set_ylim(top=b.score.max()+.8);A[3].set_title('GSE125632, score by column',fontsize=8)
[A[i].set_ylabel('Replicative ageing score (log2)') for i in (0,1,3)];[lab(a,s) for a,s in zip(A,'abcd')];save(f,'FigureS1')
