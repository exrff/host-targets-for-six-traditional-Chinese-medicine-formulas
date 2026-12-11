from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
R = Path(__file__).resolve().parents[1]
T = R / 'Supplementary_Tables'
F = R / 'figures'
F.mkdir(exist_ok=True)
from matplotlib.text import Text
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'axes.linewidth':.7,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none'})
K=['repair','inflammation','other_immune_regulation'];LAB=['Repair','Inflammation','Other immune regulation'];COL=['#3b768c','#b2764d','#806393'];MOD=['TR03','TR04','TR05','TR06','TR07'];ML=['Epithelial migration','Epithelial proliferation','ECM organization','Angiogenesis','Epithelial differentiation']
S=pd.read_csv(T/'S3a_dimension_scores.csv');E=pd.read_csv(T/'S5a_external_scores.csv');C=pd.read_csv(T/'S3b_component_contributions.csv');P=pd.read_csv(T/'S6b_protein_correlations.csv');stats=json.loads((R/'data/final_statistics.json').read_text(encoding='utf-8'))
LEG=[]
def fig(size=(7.2,4)): return plt.figure(figsize=(174/25.4, size[1]))
def axes(f,rect,title):
 a=f.add_axes(rect);a.set_title(title,loc='left',fontweight='bold',pad=10);return a
def save(f,name,title,legend):
 for artist in f.findobj(Text):
  artist.set_fontsize(max(8, artist.get_fontsize()))
 f.savefig(F/(name+'.pdf'));f.savefig(F/(name+'.svg'));f.savefig(F/(name+'.png'),dpi=300);f.savefig(F/(name+'.tiff'),dpi=600,pil_kwargs={'compression':'tiff_lzw'});plt.close(f)
 LEG.append({'id':name,'title':title,'legend':legend})
def cbar(f,im,rect,label):
 cb=f.colorbar(im,cax=f.add_axes(rect),orientation='horizontal' if rect[2]>rect[3] else 'vertical');cb.ax.set_label('<colorbar>');cb.set_label(label,fontsize=6.5,labelpad=2);return cb
def heat(a,arr,limit,yticklabels=None):
 assert np.all(np.isfinite(arr)|np.isnan(arr));im=a.imshow(arr,aspect='auto',cmap='PuOr_r',vmin=-limit,vmax=limit,interpolation='nearest')
 if yticklabels is not None:a.set_yticks(range(len(yticklabels)),yticklabels)
 a.tick_params(length=0);return im
# Figure 1
f=fig((7.2,3.8));a=axes(f,[.20,.28,.30,.52],'a  Gene coverage');cv=pd.read_csv(R/'data/coverage.csv');yy=np.arange(3)
a.barh(yy,cv.full_genes,color='#dbe4e8',label='Full set');a.barh(yy,cv.panel_genes,color='#87aab5',label='Original panel');a.hlines(yy,cv.eligible_min,cv.eligible_max,color='#254854',lw=3,label='Eligible range');a.set_yticks(yy,LAB);a.invert_yaxis();a.set_xlim(0,1300);a.set_xlabel('Gene count');f.legend(*a.get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.20,.035),ncol=3,fontsize=6)
b=axes(f,[.64,.28,.30,.52],'b  Shared memberships');over=np.array(stats['overlap']);po=np.array(stats['panel_overlap']);im=b.imshow(over,cmap='Blues',vmin=0,vmax=1400,aspect='auto');b.set_yticks(range(3),['R','F','I']);b.set_xticks(range(3),['R','F','I']);b.tick_params(length=0)
for i in range(3):
 for j in range(3):b.text(j,i,f'{over[i,j]}\n({po[i,j]} panel)',ha='center',va='center',fontsize=6.5,color='white' if over[i,j]>750 else '#183442')
f.text(.64,.16,'All three: 57 genes (41 on panel)',fontsize=7)
save(f,'Figure_1','Functional definitions and HGNC-mapped coverage','a Full gene-set sizes, HGNC-mapped original-panel coverage and minimum–maximum eligible membership across all 145 conditions. b Diagonal cells give full set sizes; off-diagonal cells give pairwise intersections, including the three-way intersection. Parentheses give original-panel counts. R, repair; F, inflammation; I, other immune regulation. The three dimensions share 57 genes, of which 41 map to the original panel. Each gene is counted once within a dimension. Source: Supplementary Table S2.')
# Figure 2
f=fig((7.2,5));a=axes(f,[.22,.66,.65,.18],'a  Material response map');mat=S.pivot(index='readout',columns='order',values='relative').reindex(K);assert (mat>0).all().all();im=heat(a,np.log2(mat.to_numpy()),.30,LAB);a.set_xticks([0,24,49,74,99,124,144],[1,25,50,75,100,125,145]);a.set_xlabel('Material condition in fixed order');cbar(f,im,[.895,.66,.012,.18],'log2 relative response')
b=axes(f,[.20,.20,.29,.28],'b  Background references');b.barh(yy-.17,[stats[k]['label_above95'] for k in K],.3,color='#7892ad',label='Treatment labels');b.barh(yy+.17,[stats[k]['matched_above95'] for k in K],.3,color='#b17c5d',label='Matched genes');b.set_yticks(yy,LAB);b.invert_yaxis();b.set_xlim(0,145);b.set_xlabel('Conditions above 95th percentile');b.legend(loc='upper center',bbox_to_anchor=(.5,-.26),ncol=1,fontsize=6)
c=axes(f,[.65,.20,.29,.28],'c  Conditional range widths');rng=np.random.default_rng(42)
for j,k in enumerate(K):
 g=S[S.readout==k];v=g.conditional_high-g.conditional_low;xx=j+rng.uniform(-.22,.22,len(g));ok=g.QC.eq('unflagged');c.scatter(xx[ok],v[ok],s=4,color=COL[j],alpha=.7);c.scatter(xx[~ok],v[~ok],s=6,color='#999999',marker='x');c.plot([j-.15,j+.15],[v.median()]*2,color='#172936',lw=1.5)
c.set_xticks(range(3),['R','F','I']);c.set_ylabel('Width');c.set_ylim(bottom=0)
save(f,'Figure_2','Continuous responses across 145 material conditions','a All 145 conditions, in fixed sample-manifest order. Colors show log2 relative response; zero denotes matched-background magnitude. Color limits are −0.30 to +0.30; saturated cells denote values beyond those limits, with every exact value retained in the source table. b Counts exceeding the descriptive 95th percentile of the treatment-label and matched-gene references. c Widths of conditional 2.5th–97.5th percentile ranges from 1000 treatment/control well resamples, holding normalization, eligibility and background strata fixed. Horizontal marks show medians. All conditions were retained. Source: Supplementary Tables S3 and S4.')
# Figure 3
f=fig((7.2,5));a=axes(f,[.29,.58,.56,.28],'a  Repair process contributions');rc=C[C.axis=='repair'].pivot(index='component',columns='order',values='excess_contribution').reindex(MOD);im=heat(a,rc.to_numpy(),.16,ML);a.set_xticks([])
b=axes(f,[.29,.17,.56,.28],'b  Inflammatory annotation contributions');roles=['process','positive_regulation','negative_regulation','regulation_unspecified'];rl=['Process participation','Positive regulation','Negative regulation','Unspecified regulation'];ic=C[C.axis=='inflammation'].pivot(index='component',columns='order',values='excess_contribution').reindex(roles);heat(b,ic.to_numpy(),.16,rl);b.set_xticks([0,24,49,74,99,124,144],[1,25,50,75,100,125,145]);b.set_xlabel('Material condition in fixed order');cbar(f,im,[.89,.29,.012,.42],'Contribution to relative response minus 1')
save(f,'Figure_3','Processes contributing to the dimension-level responses','a Five repair-process contributions and b four inflammatory annotation-role contributions for all 145 conditions. Each gene’s observed absolute effect and matched-stratum expectation are apportioned equally among its component memberships within the parent dimension, using the parent denominator. Component excesses sum to the corresponding parent relative response minus one. Color limits are ±0.16; exact contributions are in Supplementary Table S3. Positive/negative regulation describes annotation roles, and the plotted sign describes excess over matched background. Independent process scores are shown in Figure S2.')
# Figure 4
f=fig((7.2,5));a=axes(f,[.29,.60,.64,.25],'a  Repair responses in migration perturbations');names=['HEK_adPitx1_vs_adGFP','HEK_adSOX2_vs_adGFP','NOK_siSOX2_vs_siCON','NOK_siPITX1_vs_siCON'];labels=['PITX1 OE, epidermal (+)','SOX2 OE, epidermal (+)','SOX2 KD, oral (−)','PITX1 KD, oral (−)']
for j,n in enumerate(names):
 r=E[(E.contrast==n)&(E.readout=='repair')&(E.projection=='full')].iloc[0];a.hlines(j,r.conditional_low,r.conditional_high,color='#5483a0' if j<2 else '#b47a50');a.scatter(r.relative,j,s=16,color='#5483a0' if j<2 else '#b47a50',zorder=3)
a.set_yticks(range(4),labels,fontsize=6);a.invert_yaxis();a.axvline(1,color='gray',lw=.6,ls='--');a.set_xlabel('Repair relative response')
b=axes(f,[.29,.18,.25,.23],'b  Inflammatory magnitude');c=axes(f,[.68,.18,.25,.23],'c  Signed change');ns=['LPS_vs_Vehicle','LPSDex_vs_LPS','LPSDex_vs_Vehicle'];ls=['LPS / vehicle','Dex + LPS / LPS','Dex + LPS / vehicle']
for j,n in enumerate(ns):
 r=E[(E.contrast==n)&(E.readout=='inflammation')&(E.projection=='full')].iloc[0];b.hlines(j,r.conditional_low,r.conditional_high,color='#b47a50');b.scatter(r.relative,j,s=16,color='#b47a50');c.scatter(r.signed,j,s=16,color='#b47a50')
b.set_yticks(range(3),ls,fontsize=8); c.set_yticks(range(3),['']*3); b.invert_yaxis(); c.invert_yaxis()
b.axvline(1,color='gray',lw=.6,ls='--');c.axvline(0,color='gray',lw=.6,ls='--');b.set_xlabel('Relative response');c.set_xlabel('Mean signed effect')
save(f,'Figure_4','Response magnitude and direction in external states','a Repair relative responses in four GSE97616 perturbations with source-reported migration directions [8]. OE, overexpression; KD, knockdown. Three expression samples were available per group. b Inflammatory magnitudes and c mean signed effects for GSE208041 LPS/dexamethasone comparisons, with four expression samples per group [9]. Dots are point summaries; segments in a and b show conditional 2.5th–97.5th percentile ranges from 1000 fixed-preprocessing resamples. Signed effects in c are point summaries. Migration observations were linked at condition level. All 20 external comparisons and measurement projections appear in Figures S3 and S6. Source: Supplementary Table S5.')
# Figure 5
fm=pd.read_csv(T/'S7a_formula_component_profiles.csv');order=list(dict.fromkeys(fm.pinyin));formulas=['QFPD','XFBD','HSBD'];arr=np.full((len(order),9),np.nan);present=np.zeros_like(arr,bool);missing=np.zeros_like(arr,bool);flags={}
for r in fm.itertuples():
 i=order.index(r.pinyin);j=formulas.index(r.formula)*3+K.index(r.readout);present[i,j]=True;arr[i,j]=np.log2(r.relative) if np.isfinite(r.relative) else np.nan;missing[i,j]=not np.isfinite(r.relative);flags[r.pinyin]=r.QC=='flagged'
f=fig((7.2,7.4));a=axes(f,[.24,.12,.60,.77],'');cmap=plt.get_cmap('PuOr_r').copy();cmap.set_bad('white');im=a.imshow(arr,aspect='auto',cmap=cmap,vmin=-.30,vmax=.30,interpolation='nearest')
a.set_yticks(range(len(order)),[n+(' †' if flags[n] else '') for n in order],fontsize=6.5);a.set_xticks(range(9),['R','F','I']*3);a.tick_params(length=0)
for j,short in enumerate(formulas):a.text(j*3+1,-1.35,short,ha='center',va='bottom',fontsize=8,fontweight='bold')
for i in range(len(order)):
 for j in range(9):
  if missing[i,j]:a.add_patch(plt.Rectangle((j-.5,i-.5),1,1,facecolor='#d9d9d9',edgecolor='none'));a.text(j,i,'×',ha='center',va='center',fontsize=7,color='#555555')
  elif np.isfinite(arr[i,j]):a.text(j,i,f'{2**arr[i,j]:.3f}',ha='center',va='center',fontsize=6,color='white' if abs(arr[i,j])>.22 else '#172936')
for x in [2.5,5.5]:a.axvline(x,color='#384957',lw=.8)
cbar(f,im,[.89,.30,.014,.42],'log2 relative response');f.text(.24,.065,'R  Repair    F  Inflammation    I  Other immune regulation',fontsize=6.5)
save(f,'Figure_5','Component profiles of three named formulas','Profiles of separately assayed components in Qingfei Paidu Decoction (QFPD), Xuanfei Baidu Formula (XFBD) and Huashi Baidu Formula (HSBD). Source rosters are formula IDs 30, 33 and 34 in Qiao et al. Supplementary Table S1 [6]. Rows use the source pinyin names; full Latin names and identities are in Supplementary Table S7. R, F and I denote repair, inflammation and other immune regulation. Cell numbers are relative responses; colors are their log2 transforms, with fixed limits ±0.30. White cells indicate a material absent from that formula; gray cells with crosses indicate an ingredient unmeasured in the 145-material screen. Daggers mark diagnostic flags. Processed forms are retained separately. Each matched component has three treatment wells and same-plate controls; formula coverage is 20/21, 12/13 and 12/14. These are component profiles, with no formula co-treatment aggregation. Source: Supplementary Table S7.')
# Figure 6
f=fig((7.2,4.4));a=axes(f,[.38,.20,.54,.61],'');selected=[]
for proxy in ['protein_abs4','protein_abs2']:
 for k in K:selected.append(P[(P.proxy==proxy)&(P.metric=='relative')&(P.readout==k)].iloc[0])
for j,r in enumerate(selected):a.hlines(j,r.loo_min,r.loo_max,color=COL[j%3],lw=2);a.scatter(r.rho,j,color=COL[j%3],s=24,zorder=3);a.text(1.02,j,f'{r.rho:.3f}',transform=a.get_yaxis_transform(),ha='left',va='center',fontsize=8)
a.set_yticks(range(6),[('Four proteins | ' if i<3 else 'Two proteins | ')+LAB[i%3] for i in range(6)]);a.invert_yaxis();a.axvline(0,color='gray',ls='--',lw=.6);a.axhline(2.5,color='#d4d9dd',lw=.6);a.set_xlim(-1,1.05);a.set_xlabel('Spearman correlation (eight matched materials)')
save(f,'Figure_6','Protein correspondence across endpoint definitions','Full-cohort Spearman correlations (dots, annotated values) and minimum–maximum spans across all eight leave-one-material analyses (segments). The four-protein endpoint averages absolute log2 ratios for CXCL8, CSF2, CCL2 and CCL4; the two-protein endpoint uses CXCL8 and CCL4 from the same source experiment [13]. All comparisons use relative transcriptional responses and eight compatible material identities. The omission spans describe sensitivity to material inclusion. Raw-response alternatives are in Figure S5. Source: Supplementary Table S6.')
# Figure S1
f=fig((7.2,6.8));rng=np.random.default_rng(1)
for j,k in enumerate(K):
 a=axes(f,[.13,.71-j*.29,.79,.17],chr(97+j)+'  '+LAB[j]);g=S[S.readout==k].sort_values('order');colors=np.where(g.QC.eq('unflagged'),COL[j],'#aaaaaa');a.vlines(g.order,g.conditional_low,g.conditional_high,color=colors,lw=.5);a.scatter(g.order,g.relative,c=colors,s=4);a.axhline(1,color='gray',ls='--',lw=.5);a.set_xlim(0,146);a.set_ylabel('Relative response');a.set_xticks([1,25,50,75,100,125,145])
a.set_xlabel('Material condition in fixed order');save(f,'Figure_S1','Conditional response ranges for every material','All 145 point summaries and conditional 2.5th–97.5th percentile ranges in each dimension. Ranges come from 1000 resamples of treatment and control assay units with fixed preprocessing. Gray marks denote 36 flagged conditions; colored marks denote 109 unflagged conditions. Axis limits accommodate every point and interval. Source: Supplementary Table S3.')
# Figure S2
pr=pd.read_csv(T/'S3c_repair_process_scores.csv');f=fig((7.2,4.6));a=axes(f,[.27,.28,.58,.52],'');pm=pr.pivot(index='readout',columns='order',values='relative').reindex(MOD);assert (pm>0).all().all();lim=np.max(np.abs(np.log2(pm.to_numpy())));im=heat(a,np.log2(pm.to_numpy()),lim,ML);a.set_xticks([0,24,49,74,99,124,144],[1,25,50,75,100,125,145]);a.set_xlabel('Material condition in fixed order');cbar(f,im,[.89,.28,.012,.52],'log2 relative response');save(f,'Figure_S2','Independent profiles of the five repair processes','Each process is scored using its own eligible membership and matched denominator, across all 145 conditions. Colors show log2 relative responses, with symmetric limits spanning all values. These process profiles complement the parent-denominator contributions in Figure 3. Source: Supplementary Table S3.')
# Figure S3
ex=E[E.projection=='full'];ids=pd.read_csv(T/'S5b_external_contrast_ids.csv');co=ids.contrast.tolist();yl=[str(r.figure_id)+' '+str(r.contrast).replace('_',' ') for r in ids.itertuples()];f=fig((7.2,7))
for j,(metric,label) in enumerate([('relative','log2 relative response'),('signed','Mean signed effect')]):
 a=axes(f,[.49+j*.25,.22,.18,.65],chr(97+j)+'  '+('Magnitude' if j==0 else 'Direction'));mm=ex.pivot(index='contrast',columns='readout',values=metric).reindex(index=co,columns=K).to_numpy();mm=np.log2(mm) if metric=='relative' else mm;lim=max(.1,np.nanmax(abs(mm)));im=heat(a,mm,lim,yl if j==0 else ['']*20);a.set_xticks(range(3),['R','F','I']);cbar(f,im,[.49+j*.25,.10,.18,.012],label).orientation
save(f,'Figure_S3','All external expression-state comparisons','All 20 related contrasts across five study families. a Full-range log2 relative response and b mean signed gene effect. R, repair; F, inflammation; I, other immune regulation. Color scales use separate units for magnitude and direction. Samples, control sharing, experimental units, donor pairing, full memberships and conditional ranges are given in Supplementary Table S5. There were 101 unique GEO samples. Source: Supplementary Table S5.')
# Figure S4
ss=pd.read_csv(T/'S4b_sensitivity_ranks.csv');mm=ss.pivot(index='variant',columns='readout',values='rho').reindex(columns=K);f=fig((7.2,4.6));a=axes(f,[.32,.24,.54,.57],'');im=a.imshow(mm,aspect='auto',cmap='Blues',vmin=0,vmax=1);a.set_yticks(range(len(mm)),mm.index.str.replace('_',' '));a.set_xticks(range(3),['Repair','Inflammation','Other immune\nregulation']);a.tick_params(length=0)
for i in range(len(mm)):
 for j in range(3):a.text(j,i,f'{mm.iloc[i,j]:.3f}',ha='center',va='center',fontsize=7,color='white' if mm.iloc[i,j]>.65 else '#172936')
cbar(f,im,[.91,.24,.012,.57],'Spearman rank agreement');save(f,'Figure_S4','Sensitivity of the dimension-level material rankings','Spearman agreement with the primary definition over the finite paired material scores, with pair counts retained in the source table. Count5/count20 change the raw-count threshold; common restricts to the common eligible pool; experimental uses experimental GO evidence; no IEA only removes genes supported only by IEA annotations; immune gene exclusion removes inflammation-member genes from other immune regulation; repair without IN01 removes inflammation-member genes from repair. Unchanged dimensions remain at one. Source: Supplementary Table S4.')
# Figure S5
f=fig((7.2,6));a=axes(f,[.40,.17,.52,.69],'');pp=P.copy();pp['key']=pp.proxy.map({'protein_abs4':'4 proteins','protein_abs2':'2 proteins'})+' | '+pp.metric+' | '+pp.readout.map(dict(zip(K,LAB)))
for i,r in enumerate(pp.itertuples()):a.hlines(i,r.loo_min,r.loo_max,color='#758ca1',lw=1.6);a.scatter(r.rho,i,s=17,color='#2f4e69')
a.set_yticks(range(len(pp)),pp.key,fontsize=6);a.invert_yaxis();a.set_xlim(-1,1);a.axvline(0,color='gray',ls='--',lw=.6);a.set_xlabel('Spearman correlation');save(f,'Figure_S5','Protein endpoint and transcriptional metric alternatives','All 12 comparisons combining three dimensions, four- or two-protein endpoints and relative or raw transcriptional magnitudes. Dots show full-cohort correlations for eight matched materials, and segments give all leave-one-material minimum–maximum spans. All endpoints come from the same shared-control source experiment. Source: Supplementary Table S6.')
# Figure S6
f=fig((7.2,7));a=axes(f,[.49,.15,.43,.71],'');ee=E[E.readout=='other_immune_regulation'].pivot(index='contrast',columns='projection',values='relative').reindex(co);yy=np.arange(20);a.hlines(yy,ee.full,ee.panel,color='#acb9c2');a.scatter(ee.full,yy,facecolor='white',edgecolor='#54748e',s=18,label='Full range');a.scatter(ee.panel,yy,color='#b47a50',marker='s',s=12,label='Original panel');a.set_yticks(yy,yl,fontsize=6);a.invert_yaxis();a.axvline(1,color='gray',ls='--',lw=.6);a.set_xlabel('Other immune regulation: relative response');a.legend(loc='lower right',fontsize=6)
save(f,'Figure_S6','Immune-regulation responses under panel projection','The same 20 external contrasts calculated over the full measured range (circles) and the original targeted panel (squares). Normalization factors and gene effects remain fixed, while eligible memberships and matched backgrounds change together. Lines link the same contrast. Common-gene-pool projections and all three dimensions are retained in Supplementary Table S5. Source: Supplementary Table S5.')
print('Exported',len(LEG),'figures')
