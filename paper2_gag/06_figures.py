import pandas as pd,numpy as np,pickle,matplotlib as mpl;mpl.use('Agg');import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch,Rectangle
from matplotlib.lines import Line2D
from scipy import stats
O='results/';F=O+'figures/'
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c2c2c2','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','axes.titlesize':8.5,'axes.titleweight':'bold','axes.titlelocation':'left','pdf.fonttype':42,'xtick.major.size':2,'ytick.major.size':2,'legend.frameon':False})
B,OR,GR,INK='#257de0','#f47230','#b9b9b9','#191919'
CM=LinearSegmentedColormap.from_list('d',['#0e3d7e','#257de0','#84b9f3','#efefef','#f6a3a3','#ec4647','#8c1c1d'])
Z=pickle.load(open('work/main.pkl','rb'));Y=pickle.load(open('work/time.pkl','rb'));P,G,mod,MOD,spec,core,X,M=[Z[k] for k in 'P G mod MOD spec core X M'.split()]
def save(f,n):f.savefig(F+n+'.png',dpi=300,bbox_inches='tight',facecolor='w');f.savefig(F+n+'.pdf',bbox_inches='tight');f.savefig(F+n+'.tif',dpi=300,bbox_inches='tight',facecolor='w',pil_kwargs={'compression':'tiff_lzw'});plt.close(f)
def tag(a,l,x=-.02,y=1.03):a.text(x,y,l,transform=a.transAxes,fontsize=11,fontweight='bold',ha='right',va='bottom')
def heat(a,D,v=3,lw=1.2):
    im=a.pcolormesh(np.ma.masked_invalid(D.values.astype(float)),cmap=CM,norm=TwoSlopeNorm(0,-v,v),edgecolors='w',linewidth=lw);a.invert_yaxis()
    a.set_xticks(np.arange(D.shape[1])+.5,D.columns);a.set_yticks(np.arange(len(D))+.5,D.index);a.tick_params(length=0);[s.set_visible(False) for s in a.spines.values()];return im
def cb(f,im,ax,l):
    c=f.colorbar(im,cax=ax,extend='both');c.set_label(l,fontsize=7);c.outline.set_visible(False);c.ax.tick_params(labelsize=6.5,length=0)
# --- Fig 1
mp=pd.read_csv(O+'metabolic_pathways.csv');f,a=plt.subplots(1,2,figsize=(7.4,3.5),gridspec_kw=dict(width_ratios=[1.25,1],wspace=.95))
x=a[0];x.axhline(0,c='#e7e7e7',lw=.8);x.axvline(0,c='#e7e7e7',lw=.8);x.scatter(mp.iPSC_vs_MSC,mp.hPL_vs_MSC,s=12,c=GR,lw=0,alpha=.8)
lab={'Glycosaminoglycan metabolism':('GAG metabolism',34,-52,'left'),'Chondroitin sulfate/dermatan sulfate metabolism':('CS/DS metabolism',34,-50,'left'),'Heparan sulfate/heparin (HS-GAG) metabolism':('HS metabolism',-14,26,'center'),'Glycolysis':('Glycolysis',14,-22,'left'),'Citric acid cycle (TCA cycle)':('TCA cycle',18,-32,'left'),'Respiratory electron transport':('Respiratory electron\ntransport',18,34,'left')}
for n,(t,dx,dy,ha) in lab.items():
    r=mp[mp.name==n].iloc[0];c=OR if 'ulfate' in n or 'Glycosamino' in n else B;x.scatter(r.iPSC_vs_MSC,r.hPL_vs_MSC,s=34,c=c,ec='w',lw=.8,zorder=3);x.annotate(t,(r.iPSC_vs_MSC,r.hPL_vs_MSC),(dx,dy),textcoords='offset points',ha=ha,fontsize=7,arrowprops=dict(arrowstyle='-',lw=.5,color='#666666'))
x.set_xlabel('Pathway shift, hiPSC vs MSC (mean z)');x.set_ylabel('Pathway shift, hPL vs MSC (mean z)');x.set_title('178 metabolic pathways');tag(x,'a',-.12)
x.legend(handles=[Line2D([],[],marker='o',ls='',c=c,ms=5,label=l) for c,l in ((OR,'GAG pathways'),(B,'Energy metabolism'),(GR,'Other'))],fontsize=6.5,loc='upper center',handletextpad=.1,columnspacing=1,ncol=3,bbox_to_anchor=(.45,-.17))
cc=['MEM_vs_MSC','hPL_vs_MSC','iPSC_vs_MSC','iPSC_vs_MEM'];E=M.pivot(index='module',columns='contrast',values='effect')[cc];Q=M.pivot(index='module',columns='contrast',values='fdr')[cc];od=E.iPSC_vs_MEM.sort_values().index;E=E.loc[od];Q=Q.loc[od];n=M.drop_duplicates('module').set_index('module').n
E.index=[f'{i} ({n[i]})' for i in E.index];E.columns=['MEM\nvs MSC','hPL\nvs MSC','hiPSC\nvs MSC','hiPSC\nvs MEM'];im=heat(a[1],E,1.4)
for i in range(8):
    for j in range(4):
        q=Q.values[i,j];v=E.values[i,j];a[1].text(j+.5,i+.5,f'{v:.2f}'+('*' if q<.05 else ''),ha='center',va='center',fontsize=6.5,color='w' if abs(v)>.75 else INK,fontweight='bold' if q<.05 else 'normal')
a[1].set_title('GAG modules');tag(a[1],'b',-.95);save(f,'Figure1')
# --- Fig 2
f=plt.figure(figsize=(7.4,8.6));gs=f.add_gridspec(2,1,height_ratios=[2.15,1],hspace=.2);top=gs[0].subgridspec(1,4,wspace=1.05);colz=[['Precursor supply','Linker','Hyaluronan'],['HS synthesis','KS synthesis'],['CS/DS synthesis','Lysosomal degradation'],['Core proteins and receptors']]
mx=max(sum(sum(mod[g]==m for g in G) for m in c)+2*len(c) for c in colz)
for k,c in enumerate(colz):
    x=f.add_subplot(top[k]);y=0
    for m in c:
        s=P.loc[[g for g in G if mod[g]==m]].sort_values('lfc_iPSC');x.text(0,y+1.35,m,fontweight='bold',fontsize=7.2);y+=1.7
        im=x.pcolormesh(np.arange(4),np.arange(len(s)+1)+y,s[['lfc_MEM','lfc_hPL','lfc_iPSC']].values,cmap=CM,norm=TwoSlopeNorm(0,-4,4),edgecolors='w',linewidth=.8)
        for i,g in enumerate(s.index):x.text(-.15,y+i+.55,g,ha='right',va='center',fontsize=5.8,style='italic',fontweight='bold' if g in spec else 'normal',color=INK if g in spec else '#666666');(x.text(3.15,y+i+.6,'●',fontsize=5,va='center',color=OR) if g in core else None)
        y+=len(s)
    x.set_xlim(0,3);x.set_ylim(mx+1,0);x.axis('off')
    for i,t in enumerate(['MEM','hPL','hiPSC']):x.text(i+.5,-.25,t,rotation=0,ha='center',fontsize=5.4,color='#666666')
    if k==0:x.text(-1.6,-1.0,'a',fontsize=11,fontweight='bold')
c=f.add_axes([.14,.415,.14,.009]);b=f.colorbar(im,cax=c,orientation='horizontal',extend='both');b.set_label('log2 fold change vs MSC',fontsize=6.5);b.outline.set_visible(False);c.tick_params(labelsize=6,length=0)
x=f.add_subplot(gs[1]);cs=P.loc[core].sort_values('lfc_iPSC').index;R=X.loc[cs].sub(X.loc[cs,[c for c in X if c.startswith('MSC')]].mean(axis=1),axis=0);gp={'MSC':('#8a8a8a','o'),'MEM':(B,'s'),'hPL':('#00b894','D'),'hiPSC':(OR,'^')}
for j,(pre,(co,mk)) in enumerate(gp.items()):
    cl=[c for c in X if c.lower().startswith(pre.lower())]
    for i,g in enumerate(cs):x.scatter(i+(j-1.5)*.17+np.linspace(-.05,.05,len(cl)),R.loc[g,cl],s=16,c=co,marker=mk,ec='w',lw=.4,zorder=3)
    x.scatter([],[],s=20,c=co,marker=mk,label=f'{pre} (n={len(cl)})')
x.axhline(0,c='#c2c2c2',lw=.8);x.set_xticks(range(len(cs)),cs,style='italic',color=INK,fontsize=6.6);x.set_ylabel('log2 expression\nrelative to MSC mean');x.legend(ncol=4,loc='upper left',fontsize=6.8,handletextpad=.1);x.set_title('Fourteen robust-core genes, all arrays',pad=8);tag(x,'b',-.07,1.06);x.grid(axis='y',color='#eeeeee',lw=.6);x.set_axisbelow(True);save(f,'Figure2')
# --- Fig 3 culture
f,a=plt.subplots(1,2,figsize=(7.4,3.7),gridspec_kw=dict(width_ratios=[1.2,1],wspace=.75));x=a[0];s=P.loc[spec]
for k,co,l in ((False,GR,'Other reprogramming-specific GAG genes'),(True,OR,'Robust core')):
    w=s[s.core==k];x.scatter(w.lfc_iPSC.abs(),w.max_same_culture,s=22,c=co,ec='w',lw=.5,label=f'{l} (n={len(w)})',zorder=2+k)
z=np.array([0,6.6]);x.plot(z,z,c='#666666',lw=.8,ls=':');x.plot(z,z/3,c='#666666',lw=.8);x.text(3.75,3.3,'equal effect',fontsize=6.5,color='#666666');x.text(6.5,2.35,'one third',fontsize=6.5,color='#666666',ha='right')
off={'SULF1':(4,3),'GPC1':(3,4),'CHST3':(4,2),'PODXL':(4,2),'HGSNAT':(4,3),'EXT1':(4,-7),'BGN':(-2,5),'CD44':(4,2),'PTPRZ1':(-6,-9),'SPOCK1':(4,2),'CHSY3':(-4,-7),'HS6ST2':(4,2),'SRGN':(-3,5),'B3GNT7':(4,-2)}
for g,d in off.items():
    if g in s.index:x.annotate(g,(abs(s.lfc_iPSC[g]),s.max_same_culture[g]),d,textcoords='offset points',fontsize=6.3,style='italic',ha='right' if d[0]<0 else 'left')
x.set_xlim(.7,6.7);x.set_ylim(-.12,4.3);x.set_xlabel('|log2 fold change|, hiPSC vs MSC');x.set_ylabel('Largest culture effect in the same direction\n(|log2 fold change|)');x.legend(fontsize=6.5,loc='upper center',handletextpad=.1,bbox_to_anchor=(.45,-.14));x.set_title('Culture effect per gene',pad=10);tag(x,'a',-.12,1.05)
sp=Y['sp'];od=['GAG lysosomal enzymes','Other lysosomal genes','CS/DS synthesis','Collagen biosynthesis and modifying enzymes','ER to Golgi Anterograde Transport','Asparagine N-linked glycosylation','O-linked glycosylation of mucins','Glycosphingolipid biosynthesis'];nn=['GAG lysosomal enzymes','Other lysosomal genes','CS/DS synthesis','Collagen biosynthesis','ER-to-Golgi transport','N-linked glycosylation','Mucin O-glycosylation','Glycosphingolipid synthesis']
x=a[1]
for i,k in enumerate(od):
    h,p=[sp.loc[k,c][1] for c in ('hPL_vs_MSC','iPSC_vs_MEM')];x.plot([h,p],[i,i],c='#dddddd',lw=2,zorder=1);x.scatter(h,i,s=30,c=B,ec='w',lw=.6,zorder=3);x.scatter(p,i,s=30,c=OR,marker='^',ec='w',lw=.6,zorder=3)
x.axvline(0,c='#c2c2c2',lw=.8);x.set_yticks(range(len(od)),[f'{t} ({sp.loc[k,"iPSC_vs_MEM"][0]})' for t,k in zip(nn,od)],color=INK);x.set_ylim(len(od)-.4,-.6);x.set_xlabel('Gene-set shift (mean z)');x.set_title('Specificity controls',pad=10);x.scatter([],[],c=B,s=25,label='hPL vs MSC (culture)');x.scatter([],[],c=OR,marker='^',s=25,label='hiPSC vs MEM');x.legend(fontsize=6.5,loc='upper center',bbox_to_anchor=(.4,-.16),ncol=2,handletextpad=.1,columnspacing=.8);tag(x,'b',-.72,1.05);save(f,'Figure3')
# --- Fig 4 replication
ex=[c for c in P if c.startswith('ext_')];H=P.loc[spec,['module','lfc_iPSC']+ex].sort_values('lfc_iPSC');h2=H.drop(columns='module');h2.columns=['This study','BJ','PUS7-mut FB','BJ','MnSC','BM-MSC','Dermal FB']
f=plt.figure(figsize=(7.4,7.2));gs=f.add_gridspec(2,2,width_ratios=[1.05,1],wspace=.5,hspace=.35);x=f.add_subplot(gs[:,0]);im=heat(x,h2,5,.8);x.set_yticklabels(h2.index,fontsize=6,style='italic',color=INK);x.xaxis.tick_top();x.set_xticklabels(h2.columns,rotation=45,ha='left',fontsize=6.8)
for lo,hi,t in ((1.05,2.95,'GSE310818'),(3.02,3.98,'GSE242158'),(4.05,6.95,'GSE139085')):x.plot([lo,hi],[45.5,45.5],c='#666666',lw=1,clip_on=False);x.text((lo+hi)/2,46.0+(1.0 if t=='GSE242158' else 0),t,ha='center',va='top',fontsize=6)
x.text(-.24,1.09,'a',transform=x.transAxes,fontsize=11,fontweight='bold');cb(f,im,f.add_axes([.475,.52,.012,.2]),'log2 fold change, hiPSC vs somatic')
e=Z['e'];c=lambda k:[t for t in e if k in t];bm=e[c('bone marrow')].mean(axis=1);es=e[c('Embryonic')].mean(axis=1)-bm;ip=e[c('iPS_')].mean(axis=1)-bm;g=[q for q in G if q in e.index]
x=f.add_subplot(gs[0,1]);x.plot([-9,6],[-9,6],c='#c2c2c2',lw=.8);x.scatter(es[g],ip[g],s=14,c=B,ec='w',lw=.4);x.set_xlabel('hESC vs BM-MSC (log2 fold change)');x.set_ylabel('hiPSC vs BM-MSC\n(log2 fold change)');x.set_title(f'GAG panel, hiPSC and hESC (n={len(g)})');x.text(.05,.9,f'Spearman ρ = {stats.spearmanr(es[g],ip[g])[0]:.2f}',transform=x.transAxes);tag(x,'b',-.2)
x=f.add_subplot(gs[1,1]);allsp=P.index[P['class'].str.startswith('reprog')];bar=[('GAG, reprogramming-\nspecific',spec,OR),('All reprogramming-\nspecific genes',list(allsp),GR),('Whole GAG panel',G,B)]
for i,(l,s,co) in enumerate(bar):
    w=P.loc[s];w=w[w.n_ext==6];k=(w.n_conc==6).sum();r=k/len(w);x.barh(i,r*100,color=co,height=.5);x.text(r*100+1.5,i,f'{k}/{len(w)}',va='center',fontsize=7)
x.set_yticks(range(3),[b[0] for b in bar],color=INK);x.invert_yaxis();x.set_xlim(0,118);x.set_xticks([0,25,50,75,100]);x.set_xlabel('Genes concordant in all six comparisons (%)');x.set_title('Direction agreement');tag(x,'c',-.45);save(f,'Figure4')
# --- Fig 5 timing
fr=Y['f'].loc[Y['ga']];tt=Y['tt'][Y['ga']].sort_values();fr=fr.loc[tt.index];SEQ=LinearSegmentedColormap.from_list('s',['#ffffff','#cce3fd','#6aabf1','#257de0','#0e3d7e'])
f=plt.figure(figsize=(7.4,6.4));gs=f.add_gridspec(4,3,width_ratios=[1.35,1,1],wspace=.55,hspace=.65);x=f.add_subplot(gs[:,0]);im=x.pcolormesh(fr.values.clip(0,1),cmap=SEQ,vmin=0,vmax=1,edgecolors='w',linewidth=.8);x.invert_yaxis();x.set_yticks(np.arange(len(fr))+.5,[f'{g} {"↓" if P.lfc_iPSC[g]<0 else "↑"}' for g in fr.index],fontsize=6.3,color=INK);x.set_xticks(np.arange(5)+.5,['FB','D6','D16','D24','iPSC']);x.tick_params(length=0);[s.set_visible(False) for s in x.spines.values()];x.set_title('Bulk, BJ (GSE310818)');tag(x,'a',-.3,1.01)
c=f.add_axes([.14,.055,.2,.011]);b=f.colorbar(im,cax=c,orientation='horizontal');b.set_label('Fraction of FB-to-iPSC change completed',fontsize=6.5);b.outline.set_visible(False);c.tick_params(labelsize=6,length=0)
SC=Y['SC'];tp=['D0','D2','D4','D6','D8','D10','D12','D14','iPSC'];ex=['EXT1','HS3ST5','EXT2','B3GNT7','CD44','PTPRZ1','BGN','GPC3']
for i,g in enumerate(ex):
    x=f.add_subplot(gs[i//2,1+i%2]);v=SC.loc[g,tp].values;x.plot(range(9),v,c=B if P.lfc_iPSC[g]<0 else OR,lw=1.8,marker='o',ms=3.6,mec='w',mew=.5);x.set_title(g,style='italic',fontsize=8);x.set_ylim(0,max(v)*1.12);x.set_xticks([0,3,5,8],['D0','D6','D10','iPSC'],fontsize=5.8);x.tick_params(labelsize=6);x.grid(axis='y',color='#eeeeee',lw=.6)
    if i%2==0:x.set_ylabel('log2(CPM+1)',fontsize=6.5)
    if i==0:tag(x,'b',-.3,1.1)
save(f,'Figure5')
# --- Fig 6 model
f,x=plt.subplots(figsize=(7.4,4.1));x.axis('off');x.set_xlim(0,100);x.set_ylim(0,58)
def box(X0,Y0,w,h,t,b,fc,ec):
    x.add_patch(FancyBboxPatch((X0,Y0),w,h,boxstyle='round,pad=0,rounding_size=1.4',fc=fc,ec=ec,lw=1));x.text(X0+w/2,Y0+h-2.2,t,ha='center',va='top',fontsize=7.6,fontweight='bold');x.text(X0+w/2,Y0+(h-5)/2,b,ha='center',va='center',fontsize=7,linespacing=1.45)
lo,le,hi,he,ne,nn_='#e6f1fe',B,'#fdeadf',OR,'#f3f3f3','#b9b9b9'
x.text(17,56,'Mesenchymal stromal cell',ha='center',fontweight='bold',fontsize=9);x.text(50,56,'Reprogramming',ha='center',fontweight='bold',fontsize=9);x.text(83,56,'hiPSC',ha='center',fontweight='bold',fontsize=9)
box(2,37,30,15,'Stromal proteoglycans','BGN, SRGN, CD44',lo,le);box(2,20,30,15,'HS chain assembly','EXT1, EXT2, GLCE, NDST1',lo,le);box(2,3,30,15,'CS chain assembly','CSGALNACT2, CHPF, CHPF2,\nCHST3',lo,le)
x.add_patch(FancyBboxPatch((36,3),28,49,boxstyle='round,pad=0,rounding_size=1.4',fc=ne,ec=nn_,lw=1))
for y,t,b_ in ((47,'Early','EXT1 falls, HS3ST5 rises'),(31.5,'Intermediate','B3GNT7, GPC3 and HS6ST2\nrise'),(14.5,'Late, at iPSC establishment','BGN, SPOCK1 and\nCSGALNACT2 fall')):x.text(50,y,t,ha='center',va='top',fontsize=7.6,fontweight='bold');x.text(50,y-3.2,b_,ha='center',va='top',fontsize=7,linespacing=1.45)
for p,q in ((39.5,34),(22.5,17)):x.annotate('',(50,q),(50,p),arrowprops=dict(arrowstyle='-|>',color='#666666',lw=1,mutation_scale=9))
box(68,37,30,15,'Pluripotent proteoglycans','GPC2, GPC3, PTPRZ1',hi,he);box(68,20,30,15,'HS sulfation profile','HS6ST2, HS3ST5',hi,he);box(68,3,30,15,'KS and hyaluronan synthesis','B3GNT7, HAS3',hi,he)
for p,q in ((32.4,35.6),(64.4,67.6)):x.annotate('',(q,27.5),(p,27.5),arrowprops=dict(arrowstyle='-|>',color='#666666',lw=1.4,mutation_scale=11))
x.text(50,-1,'Inferred from mRNA. Lysosomal GAG-degrading enzymes also fall, but with the whole lysosomal programme and already after a change of medium.',ha='center',fontsize=6.8,color='#666666');save(f,'Figure6')
# --- Supplementary methylation
f,a=plt.subplots(1,2,figsize=(7,3.1),gridspec_kw=dict(wspace=.35))
for x,(k,m),l in zip(a,Y['me'].items(),'ab'):
    g=[q for q in G if q in m.index and abs(m.d_iPSCvMSC[q])<=1];x.axhline(0,c='#e7e7e7',lw=.8);x.axvline(0,c='#e7e7e7',lw=.8);x.scatter(m.d_iPSCvMSC[g],P.lfc_iPSC[g],s=14,c=B,ec='w',lw=.4);r=stats.spearmanr(m.d_iPSCvMSC[g],P.lfc_iPSC[g]);x.set_title(f'{k.capitalize()} (n={len(g)}, ρ = {r[0]:.2f}, p = {r[1]:.2f})');x.set_xlabel('Δβ, iPSC vs BM-MSC');x.set_ylabel('log2 fold change, hiPSC vs MSC');tag(x,l,-.12);print(k,len(g),r)
    for q in ('BGN','LUM','DCN','CHST3','CSGALNACT2'):
        if q in g:x.annotate(q,(m.d_iPSCvMSC[q],P.lfc_iPSC[q]),(4,2),textcoords='offset points',fontsize=6.5,style='italic')
save(f,'FigureS1')
