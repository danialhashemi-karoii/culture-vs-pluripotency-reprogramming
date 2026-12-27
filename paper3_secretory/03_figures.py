"""Figures 1-6 and S1-S2 for paper 3. Run after 01 and 02."""
import pandas as pd,numpy as np,pickle,matplotlib as mpl;mpl.use('Agg');import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy import stats
O='output/';F_=O+'figures/'
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c2c2c2','axes.labelcolor':'#191919','xtick.color':'#555555','ytick.color':'#555555','axes.titlesize':8.5,'axes.titleweight':'bold','axes.titlelocation':'left','pdf.fonttype':42,'xtick.major.size':2,'ytick.major.size':2,'legend.frameon':False})
B,OR,GN,GR,INK='#257de0','#f47230','#00936f','#b9b9b9','#191919'
CM=LinearSegmentedColormap.from_list('d',['#0e3d7e','#257de0','#84b9f3','#efefef','#f6a3a3','#ec4647','#8c1c1d'])
Z=pickle.load(open('work/p3.pkl','rb'));Y=pickle.load(open('work/p3b.pkl','rb'));P,CORE,mod,MOD,EARLY,SETS,X,W,pr,rp,CP=[Z[k] for k in 'P CORE mod MOD EARLY SETS X W pr rp CP'.split()]
def save(f,n):
    f.savefig(F_+n+'.png',dpi=300,bbox_inches='tight',facecolor='w');f.savefig(F_+n+'.pdf',bbox_inches='tight');f.savefig(F_+n+'.tif',dpi=300,bbox_inches='tight',facecolor='w',pil_kwargs={'compression':'tiff_lzw'});plt.close(f)
def tag(a,l,x=-.02,y=1.03):a.text(x,y,l,transform=a.transAxes,fontsize=11,fontweight='bold',ha='right',va='bottom')
def heat(a,E,Q,v=1.4,fs=6.3):
    im=a.pcolormesh(np.ma.masked_invalid(E.values.astype(float)),cmap=CM,norm=TwoSlopeNorm(0,-v,v),edgecolors='w',linewidth=1.2);a.invert_yaxis();a.set_xticks(np.arange(E.shape[1])+.5,E.columns);a.set_yticks(np.arange(len(E))+.5,E.index);a.tick_params(length=0);[s.set_visible(False) for s in a.spines.values()]
    for i in range(E.shape[0]):
        for j in range(E.shape[1]):
            x=E.values[i,j]
            if np.isfinite(x):a.text(j+.5,i+.5,f'{x:.2f}'.replace('-','−')+('*' if Q.values[i,j]<.05 else ''),ha='center',va='center',fontsize=fs,color='w' if abs(x)>.6*v else INK,fontweight='bold' if Q.values[i,j]<.05 else 'normal')
    return im
MO=['ER entry and folding']+EARLY+['Post-Golgi and exocytosis','Endocytic coat'];own=['MEM_vs_MSC','hPL_vs_MSC','iPSC_vs_MSC','iPSC_vs_MEM'];ownl=['MEM\nvs MSC','hPL\nvs MSC','hiPSC\nvs MSC','hiPSC\nvs MEM']
E=W.pivot(index='set',columns='contrast',values='effect');Q=W.pivot(index='set',columns='contrast',values='fdr');n=W.drop_duplicates('set').set_index('set').n;ALL='Early secretory pathway (all)'
# ---- Fig 1
f,a=plt.subplots(1,2,figsize=(7.4,3.3),gridspec_kw=dict(width_ratios=[1,1.05],wspace=.38));r=MO[:6]+[ALL]+MO[6:]
e=E.loc[r,own].copy();q=Q.loc[r,own];e.index=[(k if k!=ALL else 'Early secretory, all')+f' ({len(SETS[k])})' for k in r];e.columns=ownl;heat(a[0],e,q);a[0].add_patch(plt.Rectangle((0,1),4,6,fill=False,ec=INK,lw=1));a[0].set_title('Gene-set shift');tag(a[0],'a',-.72)
g=X.loc[CORE];s=(g.sub(g[[c for c in X if c.startswith('MSC')]].mean(axis=1),axis=0)).mean();x=a[1];gp=[('MSC',GR),('MEM',B),('hPL',GN),('hIPSC',OR)]
for i,(k,c) in enumerate(gp):
    v=s[[c_ for c_ in X if c_.startswith(k)]];x.scatter(i+np.linspace(-.12,.12,len(v)),v,s=34,c=c,ec='w',lw=.8,zorder=3);x.plot([i-.25,i+.25],[v.mean()]*2,c=INK,lw=1.4,zorder=2)
x.axhline(0,c='#e2e2e2',lw=.8,zorder=0);x.set_xticks(range(4),['MSC\n(n=4)','MEM\n(n=4)','hPL\n(n=2)','hiPSC\n(n=4)']);x.set_ylabel('Mean log2 expression of 137 genes,\nrelative to MSC');x.set_title('Early secretory set, each array');tag(x,'b',-.2);save(f,'Figure1')
# ---- Fig 2 replication
lab={'BJ, OSKM (GSE310818)':'BJ fibroblast, OSKM (GSE310818)†','PUS7-mutant FB (GSE310818)':'PUS7-mutant fibroblast (GSE310818)','BJ, OSKM (GSE242158)':'BJ fibroblast, OSKM (GSE242158)†','Dermal FB, Sendai (GSE224698)':'Dermal fibroblast, Sendai (GSE224698)','Adipose MSC, chemical (GSE264658)':'Adipose MSC, chemical (GSE264658)','Menstrual MSC (GSE139085)':'Menstrual blood MSC (GSE139085)','BM-MSC (GSE139085)':'Bone marrow MSC (GSE139085)†','Dermal FB (GSE139085)':'Dermal fibroblast (GSE139085)','iPSC to MSC, reversed sign (GSE206128)':'iPSC vs MSC derived from them (GSE206128)'}
r=MO[:6]+[ALL]+MO[6:];e=E.loc[r,list(lab)].T;q=Q.loc[r,list(lab)].T;pe=rp.set_index('set');e.loc['p']=pe.effect[r];q.loc['p']=pe.fdr[r];e.index=[lab.get(i,'Protein: two fibroblast lines (Munoz 2011)') for i in e.index];e.columns=['ER entry,\nfolding','COPII,\nERES','COPI,\nARF','Cargo\nreceptors','Tethers,\nSNAREs','Golgi\nstructure','Early\nsecretory, all','Post-Golgi,\nexocytosis','Endocytic\ncoat']
f,x=plt.subplots(figsize=(6.6,3.5));im=heat(x,e,q);x.axhline(8,c='w',lw=5);x.axhline(9,c='w',lw=5);x.xaxis.tick_top();x.tick_params(axis='x',labelsize=6.6);c=f.add_axes([.93,.2,.013,.55]);b=f.colorbar(im,cax=c,extend='both');b.set_label('Gene-set shift, pluripotent vs somatic',fontsize=6.8);b.outline.set_visible(False);c.tick_params(length=0,labelsize=6.3);save(f,'Figure2')
# ---- Fig 3 protein
f,a=plt.subplots(1,2,figsize=(7.4,3.5),gridspec_kw=dict(width_ratios=[1.15,1],wspace=.62));x=a[0];rng=np.random.default_rng(0);od=MO+['All other proteins']
for i,k in enumerate(od):
    v=pr.lfc.reindex(SETS[k]).dropna() if k in SETS else pr.lfc[[z for z in pr.index if z not in mod]];big=len(v)>200
    x.scatter(v,i+rng.uniform(-.27,.27,len(v)),s=3 if big else 16,c=GR if k not in EARLY else B,alpha=.35 if big else .9,lw=0 if big else .5,ec='w',zorder=2);x.plot([v.median()]*2,[i-.36,i+.36],c=INK,lw=1.6,zorder=4)
for nme,dy in (('SEC23B',0),('COPG2',0)):
    i=od.index(mod[nme]);x.annotate(nme,(pr.lfc[nme],i),(1.9,i-.0),fontsize=6.4,style='italic',va='center',arrowprops=dict(arrowstyle='-',lw=.5,color='#666666'))
x.axvline(0,c='#dddddd',lw=.8,zorder=0);x.set_yticks(range(len(od)),[f"{k} ({len(pr.lfc.reindex(SETS[k]).dropna()) if k in SETS else sum(z not in mod for z in pr.index)})" for k in od]);x.invert_yaxis();x.set_xlim(-7,7);x.set_xlabel('Protein log2 ratio, hiPSC / fibroblast');x.set_title('Protein change by module');tag(x,'a',-.72)
x=a[1];j=P.loc[CORE].dropna(subset=['protein_lfc']);x.axhline(0,c='#dddddd',lw=.8);x.axvline(0,c='#dddddd',lw=.8);x.scatter(j.lfc_iPSCvMEM,j.protein_lfc,s=22,c=B,ec='w',lw=.6,zorder=3)
for g_,d in {'SEC23A':(5,-3),'SEC23B':(5,2),'COPG1':(5,2),'COPG2':(-4,5),'SEC22B':(-1,-10),'SEC24D':(5,-3),'ARFGAP3':(-4,5),'USO1':(5,-2)}.items():x.annotate(g_,(j.lfc_iPSCvMEM[g_],j.protein_lfc[g_]),d,textcoords='offset points',fontsize=6.4,style='italic',ha='left' if d[0]>0 else 'right')
rho=stats.spearmanr(j.lfc_iPSCvMEM,j.protein_lfc)[0];x.text(.03,.96,f'Spearman {rho:.2f}, n = {len(j)}',transform=x.transAxes,fontsize=6.8,va='top');x.set_xlabel('mRNA log2 fold change, hiPSC vs MEM');x.set_ylabel('Protein log2 ratio, hiPSC / fibroblast');x.set_title('mRNA and protein, early set');tag(x,'b',-.17);save(f,'Figure3')
# ---- Fig 4 paralogues
f,a=plt.subplots(1,3,figsize=(7.4,3.4),gridspec_kw=dict(width_ratios=[1,1,1.15],wspace=.28));nm={'own':'Own arrays (MEM control)',**{k:v.replace('†','') for k,v in lab.items()}}
data={'own':(X,[c for c in X if c.startswith('MEM')],[c for c in X if c.startswith('hIPSC')])};SRC={'GSE310818':'TC','GSE242158':'c1','GSE224698':'F','GSE264658':'A','GSE139085':'e','GSE206128':'M'}
for k in lab:data[k]=(Z[SRC[k.split('(')[1][:-1]]],*CP[k])
for ax,(g1,g2),l in zip(a[:2],(('SEC23A','SEC23B'),('COPG1','COPG2')),'ab'):
    for i,(k,(D,so,ip)) in enumerate(data.items()):
        r=D.loc[g1]-D.loc[g2];u,v=r[so].mean(),r[ip].mean();ax.plot([u,v],[i,i],c='#d0d0d0',lw=2,zorder=1);ax.scatter(u,i,s=30,c=B,ec='w',lw=.8,zorder=3);ax.scatter(v,i,s=30,c=OR,ec='w',lw=.8,zorder=3)
    ax.axvline(0,c='#bbbbbb',lw=.8,ls=':');ax.set_yticks(range(len(data)),[nm[k].replace(' (GSE','\n(GSE') if k!='own' else 'Own arrays\n(MEM control)' for k in data] if l=='a' else ['']*len(data),fontsize=6);ax.invert_yaxis();ax.set_xlabel(f'log2 {g1} / {g2}');ax.set_title(f'{g1} to {g2}',style='italic');tag(ax,l,-.62 if l=='a' else -.02)
a[0].legend(handles=[Line2D([],[],marker='o',ls='',c=c,ms=5,label=t) for c,t in ((B,'Somatic'),(OR,'Pluripotent'))],loc='upper center',bbox_to_anchor=(1.1,-.16),ncol=2,fontsize=6.8,handletextpad=.1)
x=a[2];pg='SAR1A SAR1B SEC23A SEC23B SEC24A SEC24B SEC24C SEC24D SEC31A SEC31B COPG1 COPG2 COPZ1 COPZ2'.split();T=Y['Q'].T;ex=[c for c in T.index if '(GSE' in c];
for i,g_ in enumerate(pg):
    v=T.loc[ex,g_].dropna();y=i+(i//2 if i<8 else (i//2))*.35;x.scatter(v,[y]*len(v),s=12,c=GR,lw=0,zorder=2);x.scatter(T.loc['iPSC_vs_MEM',g_],y,s=26,c=B,ec='w',lw=.6,zorder=4)
    if np.isfinite(T.loc['Protein (Munoz 2011)',g_]):x.scatter(T.loc['Protein (Munoz 2011)',g_],y,s=26,marker='D',c=OR,ec='w',lw=.6,zorder=3)
x.axvline(0,c='#bbbbbb',lw=.8,ls=':');x.set_yticks([i+(i//2)*.35 for i in range(len(pg))],pg,style='italic',fontsize=6.3);x.invert_yaxis();x.set_xlabel('log2 fold change, pluripotent vs somatic');x.set_title('Paralogous coat subunits');x.legend(handles=[Line2D([],[],marker=m,ls='',c=c,ms=s_,label=t) for m,c,s_,t in (('o',B,5,'Own arrays'),('o',GR,3.5,'External mRNA'),('D',OR,4.5,'Protein'))],loc='upper center',bbox_to_anchor=(.4,-.16),ncol=3,fontsize=6.5,handletextpad=.1,columnspacing=.8);tag(x,'c',-.2);save(f,'Figure4')
# ---- Fig 5 timing
f,a=plt.subplots(1,3,figsize=(7.4,2.7),gridspec_kw=dict(wspace=.42));SC=Y['SC'];gd,pl=Y['gd'],Y['pl']
D=Y['res']['BJ'];x=a[0]
for c,k in ((B,'secretory'),(OR,'pluripotency')):x.plot(range(5),D[k],c=c,lw=2,marker='o',ms=5,mec='w',mew=.8)
x.set_xticks(range(5),['FB','D6','D16','D24','iPSC']);x.set_title('Bulk, BJ line');x.text(1.75,.86,'Pluripotency\ngenes gained',fontsize=6.6,ha='right',va='center');x.text(2.45,.2,'Secretory\ngenes lost',fontsize=6.6,va='center');tag(x,'a',-.2)
x=a[1]
for c,s_ in ((B,gd),(OR,pl)):v=SC.reindex([z for z in s_ if z in SC.index]).mean();x.plot(range(9),(v-v.iloc[0])/(v.iloc[-1]-v.iloc[0]),c=c,lw=2,marker='o',ms=5,mec='w',mew=.8)
x.set_xticks(range(9),['D0','2','4','6','8','10','12','14','\niPSC']);x.set_title('Single cells, pooled');tag(x,'b',-.2)
for x in a[:2]:x.set_ylabel('Progress to iPSC level');x.set_ylim(-.06,1.08);x.grid(axis='y',color='#eeeeee',lw=.6);x.set_axisbelow(True)
x=a[2];M=Z['M'];st={'iPSC':'1231A3_iPSC','NCC\nd10':'NCC_D10','NCC\nPN0':'NCC_expand_PN0','NCC\nPN2':'NCC_expand_PN2-','NCC\nPN4':'NCC_expand_PN4-','NCC\nPN7':'NCC_expand_PN7-','MSC':'XF-iMSC'};v=M.reindex([z for z in CORE if z in M.index]).mean()
for i,(k,s_) in enumerate(st.items()):
    w=v[[c for c in M if c.startswith(s_)]]-v[[c for c in M if c.startswith('1231A3')]].mean();x.scatter(i+np.linspace(-.14,.14,len(w)),w,s=20,c=OR if i==0 else (B if i==6 else GR),ec='w',lw=.6,zorder=3);x.plot([i-.28,i+.28],[w.mean()]*2,c=INK,lw=1.3,zorder=2)
x.axhline(0,c='#e2e2e2',lw=.8,zorder=0);x.set_xticks(range(7),st,fontsize=6.4);x.set_ylabel('Early secretory set,\nmean log2 vs iPSC');x.set_title('iPSC to MSC');tag(x,'c',-.25);save(f,'Figure5')
# ---- Fig 6 CREB3L1
f,a=plt.subplots(1,3,figsize=(8,3.3),gridspec_kw=dict(width_ratios=[.8,1.35,1],wspace=.72));x=a[0];k_=['own',*[k for k in lab]]
for i,k in enumerate(k_):v=P.lfc_iPSCvMEM['CREB3L1'] if k=='own' else Z['L'][k]['CREB3L1'];x.plot([0,v],[i,i],c='#cfe0f6',lw=3,solid_capstyle='butt');x.scatter(v,i,s=28,c=B,ec='w',lw=.6,zorder=3)
x.axvline(0,c='#bbbbbb',lw=.8);x.set_yticks(range(len(k_)),['Own arrays']+[k.split('(')[0].strip().replace(', reversed sign','').replace(' FB',' FB')+'\n'+k.split('(')[1][:-1] for k in k_[1:]],fontsize=5.8);x.invert_yaxis();x.set_xlabel('log2 fold change,\npluripotent vs somatic');x.set_title('CREB3L1 mRNA',style='italic');tag(x,'a',-.55)
x=a[1];rw=Y['rw'];r=MO[1:6]+[ALL]+[MO[0]]+MO[6:];c_=['active CREB3L1 (GSE23334)','CREB3L1CA','CREB3L1FL','MITF','SP1','siCREB3L1 (GSE194088)'];e=rw.pivot(index='set',columns='experiment',values='effect').loc[r,c_];q=rw.pivot(index='set',columns='experiment',values='fdr').loc[r,c_];e.index=['COPII, ERES','COPI, ARF','Cargo receptors','Tethers, SNAREs','Golgi structure','Early secretory, all','ER entry, folding','Post-Golgi','Endocytic coat'];e.columns=['active\nCREB3L1¹','active\nCREB3L1²','full-length\nCREB3L1²','MITF²','SP1²','CREB3L1\nknockdown³'];heat(x,e,q,1.6,5.8);x.set_xticks(np.arange(6)+.5,e.columns,rotation=55,ha='right',rotation_mode='anchor',fontsize=6.2);x.set_yticks(np.arange(9)+.5,e.index,fontsize=6.4);x.set_title('Gene-set shift after perturbation');tag(x,'b',-.42)
x=a[2];d=Y['CR']['active CREB3L1 (GSE23334)'][0];j=[z for z in CORE if z in d.index];x.axhline(0,c='#dddddd',lw=.8);x.axvline(0,c='#dddddd',lw=.8);x.scatter(d[j],P.lfc_iPSCvMEM[j],s=18,c=B,ec='w',lw=.5,zorder=3)
for g_,o in {'KDELR3':(-4,-2),'SEC24D':(5,-2),'SEC23A':(-2,-9),'SEC31A':(6,3),'ARFGAP3':(5,-2)}.items():x.annotate(g_,(d[g_],P.lfc_iPSCvMEM[g_]),o,textcoords='offset points',fontsize=6.2,style='italic',ha='left' if o[0]>0 else 'right')
r_=stats.spearmanr(d[j],P.lfc_iPSCvMEM[j])[0];x.text(.97,.97,f'Spearman {r_:.2f}\nn = {len(j)}'.replace('-','−'),transform=x.transAxes,fontsize=6.6,ha='right',va='top');x.set_xlabel('log2 change, active CREB3L1 in HeLa');x.set_ylabel('log2 fold change, hiPSC vs MEM');x.set_title('Induction and loss');tag(x,'c',-.2);save(f,'Figure6')
# ---- S1 genes
cs=[EARLY[:2],EARLY[2:4],EARLY[4:]];f,a=plt.subplots(1,3,figsize=(7.4,8.6),gridspec_kw=dict(wspace=.45));cl=['lfc_MEM','lfc_hPL','lfc_iPSCvMEM']+['ext_'+k for k in lab]+['protein_lfc'];cn=['MEM vs MSC','hPL vs MSC','hiPSC vs MEM']+[k.split('(')[0].replace(', reversed sign','').strip()+' '+k.split('(GSE')[1][-4:-1] for k in lab]+['Protein']
hmax=max(sum(len(SETS[m])+2 for m in c) for c in cs)
for x,c in zip(a,cs):
    y=0
    for m in c:
        s_=P.loc[SETS[m]].sort_values('lfc_iPSCvMEM');x.text(0,y+1.3,m,fontweight='bold',fontsize=7);y+=1.7;im=x.pcolormesh(np.arange(len(cl)+1),np.arange(len(s_)+1)+y,np.ma.masked_invalid(s_[cl].values.astype(float)),cmap=CM,norm=TwoSlopeNorm(0,-3,3),edgecolors='w',linewidth=.5)
        for i,g_ in enumerate(s_.index):x.text(-.2,y+i+.55,g_,ha='right',va='center',fontsize=5.4,style='italic')
        y+=len(s_)
    x.set_ylim(hmax,-.2);x.set_xlim(0,len(cl));x.axis('off')
    for i,t in enumerate(cn):x.text(i+.35,-.1,t,rotation=90,fontsize=4.9,va='bottom',color='#555555')
c=f.add_axes([.68,.12,.2,.009]);b=f.colorbar(im,cax=c,orientation='horizontal',extend='both');b.set_label('log2 fold change (blank: not measured)',fontsize=6.3);b.outline.set_visible(False);c.tick_params(length=0,labelsize=6);save(f,'FigureS1')
