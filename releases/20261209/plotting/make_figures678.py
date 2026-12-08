"""Plot saved evidence only. No model calls or candidate executions."""
from pathlib import Path
import json,csv,tomllib,collections
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
O=Path(__file__).parent;R=O.parents[1];B=R/'experiment_master/low_touch_oneshot/revision_20260916'
read=lambda p:json.loads(p.read_text(encoding='utf-8-sig'))
cols={'Astra-6':'#216C8C','Sol-6.1':'#2B7F62','Astra-6.2':'#C66A86'}
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.titlesize':10,'axes.titleweight':'bold','axes.labelsize':9,'axes.edgecolor':'black','axes.linewidth':.7,'text.color':'black','axes.labelcolor':'black','svg.fonttype':'none','pdf.fonttype':42})
def axis(a,t):
 a.set_title(t,loc='left',pad=14);a.grid(axis='y',color='#E4E8EB',lw=.7);a.set_axisbelow(True)
def save(fig,n):
 for ax in fig.axes:
  ax.xaxis.label.set_fontweight('normal');ax.yaxis.label.set_fontweight('normal')
  for tick in ax.get_xticklabels()+ax.get_yticklabels():tick.set_fontweight('normal')
  for text in ax.texts:text.set_fontweight('normal')
 for e in ['png','svg','pdf']:fig.savefig(O/f'Figure_{n}.{e}',dpi=300,bbox_inches='tight')
 plt.close(fig)
data=read(R/'outputs/astra62_extension_20261203/figure_data.json')
fig,aa=plt.subplots(1,2,figsize=(10,3.6),sharey=True);fig.subplots_adjust(wspace=.18,bottom=.23)
for a,keys,title in zip(aa,[('initial_public','selected_public'),('initial_vle','selected_vle')],['A  Public acceptance','B  Complete VLE success on private suite B']):
 axis(a,title)
 for i,r in enumerate(data):
  c=cols[r['model']];v0,v1=r[keys[0]],r[keys[1]]
  a.scatter(i-.13,10,marker='D',color=c,s=32,zorder=4)
  a.scatter(i,v0,facecolor='white',edgecolor=c,s=38,zorder=4)
  a.scatter(i+.13,v1,color=c,s=38,zorder=4)
  a.plot([i,i+.13],[v0,v1],color=c,lw=.8)
  groups=collections.defaultdict(list)
  for x,v in [(i-.13,10),(i,v0),(i+.13,v1)]:groups[v].append(x)
  for v,xx in groups.items():a.annotate(f'{v}/10',(np.mean(xx),v),xytext=(0,-18 if v==v0 and v0!=v1 else 10),textcoords='offset points',ha='center',color=c,fontsize=9)
 a.set(xticks=range(3),xticklabels=[r['model'] for r in data],ylim=(0,11.5),yticks=[0,2,4,6,8,10],xlim=(-.5,2.5))
aa[0].set_ylabel('Replicates passing (of 10)',fontweight='bold')
for a in aa:
 for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontweight('bold')
fig.legend([Line2D([],[],marker='D',color='black',ls=''),Line2D([],[],marker='o',mfc='white',color='black',ls=''),Line2D([],[],marker='o',color='black',ls='')],['Baseline','Initial submission','Selected submission'],loc='lower center',bbox_to_anchor=(.5,.055),ncol=3,frameon=False)
save(fig,6)
# Reorder archived failure states to the Methods order, retaining all case identities.
old=read(R/'outputs/jcim_manuscript_20261013_mixed_figures/figure_data.json')
refs=list(csv.DictReader((R/'experiment_master/low_touch_oneshot/results/clapeyron_private_phase_benchmark_20260829/references/accepted_reference_points.csv').open()))
by={r['case_id']:r for r in refs};curves=list(dict.fromkeys(r['curve_id'] for r in refs))
def curvekey(c):
 s=c.lower();return (0 if '110' in s else 1 if '120' in s else 2 if '230' in s else 3 if '320' in s else 4)
curves.sort(key=curvekey);order=[];groups=[]
for c in curves:
 ids=sorted([k for k in old['case_order'] if by[k]['curve_id']==c],key=lambda k:float(by[k]['plot_order']))
 groups.append((c,len(order),len(ids)));order+=ids
assert len(order)==33 and len(groups)==5
cats=['pass','density_convergence_exception','runtime_log_domain','nonconvergence_or_nonfinite','numeric_mismatch']
palette=['#E6EBEF','#555555','#C5AC25','#AE2430','#000000']
labels=['Density search stopped (33)','Logarithm of a negative number (19)','Non-finite or failed search (5)','Incorrect value (1)']
matrix=np.array([[cats.index(r['cases'][old['case_order'].index(k)]) for k in order] for r in old['failure_matrix']]);assert (matrix>0).sum()==58
fig=plt.figure(figsize=(10,8.2));gs=fig.add_gridspec(2,2,height_ratios=[1.9,1],hspace=.85,wspace=.35)
a=fig.add_subplot(gs[0,:]);a.set_title('A  VLE failures in the Astra-6 and Sol-6.1 whole-source replicates',loc='left',pad=40)
xx=[];header=['N$_2$/CH$_4$, 110 K','N$_2$/CH$_4$, 120 K','CH$_4$/propane, 230 K','propane/n-hexane, 320 K','propane/n-hexane, 360 K']
for gi,(c,start,n) in enumerate(groups):
 x0=start+gi*.65;xx.extend(x0+np.arange(n));a.text(x0+(n-1)/2,-1.1,header[gi],ha='center',va='bottom',fontsize=8)
yy=[i+(.7 if i>=10 else 0) for i in range(20)]
for i,y in enumerate(yy):
 for j,x in enumerate(xx):a.add_patch(Rectangle((x-.48,y-.45),.96,.9,fc=palette[matrix[i,j]],ec='white',lw=.3))
 a.text(xx[-1]+1.2,y,f'{sum(matrix[i]==0)}/33',va='center',ha='center',fontsize=8)
a.text(xx[-1]+1.2,-2.0,'Passing\nstates',ha='center',va='bottom',fontsize=8,fontweight='bold')
a.set(xlim=(-.6,xx[-1]+2.2),ylim=(yy[-1]+.6,-.6),yticks=yy,yticklabels=[('Astra-6 ' if 'ASTRA' in r['run_id'] else 'Sol-6.1 ')+r['run_id'].rsplit('-',1)[-1] for r in old['failure_matrix']],xticks=[])
a.tick_params(length=0,labelsize=8);a.set_xlabel('States ordered by liquid composition within each isotherm',labelpad=10,fontsize=8,fontweight='bold')
for t in a.get_yticklabels():t.set_fontweight('bold')
a.legend([Rectangle((0,0),1,1,fc=c) for c in palette[1:]],labels,loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,frameon=False,fontsize=8)
for j,(field,scale,yl,title) in enumerate([('P_Pa',1e6,'Bubble pressure (MPa)','B  N$_2$/CH$_4$, 120 K: bubble pressure'),('y1',1,'Vapor nitrogen mole fraction','C  N$_2$/CH$_4$, 120 K: vapor composition')]):
 a=fig.add_subplot(gs[1,j]);axis(a,title);rr=old['reference_curve'];cc=old['candidate_curve'];x=[float(r['x1']) for r in rr];v=[float(r[field])/scale for r in cc]
 a.plot(x,[float(r[field])/scale for r in rr],'o-',color='black',ms=3,label='Independent reference')
 a.plot(x,v,'x--',color='#B53640',ms=4,label='Astra-6 R09')
 a.annotate('trivial root',(x[-1],v[-1]),xytext=(-28,-9) if j==0 else (-2,-20),textcoords='offset points',ha='right',va='top',color='#B53640',fontsize=8,arrowprops={'arrowstyle':'-','color':'#B53640','lw':.7,'shrinkA':3,'shrinkB':4})
 a.set(xlabel='Liquid nitrogen mole fraction',ylabel=yl,xticks=[.1,.3,.5,.7,.9]);a.tick_params(labelsize=8)
 a.xaxis.label.set_size(8);a.yaxis.label.set_size(8);a.xaxis.label.set_fontweight('bold');a.yaxis.label.set_fontweight('bold')
 for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontweight('bold')
 a.legend(frameon=False,fontsize=8,loc='upper center',bbox_to_anchor=(.5,-.26))
save(fig,7)
# Full property data from one saved selected Astra-6.2 submission; verify common pass pattern.
source=B/'astra62_whole_20261203/evaluation/extra_selected/WM62-T-S-ASTRA62-R01/score_summary.json'
details=read(source)['details'];fields=['rho','alphaV','T','Cp0','Cp','Cv','ssound']
available=set(r['field'] for r in details)
print('Property fields:',available)
fieldaliases={'T':['T','T_K','temperature'],'Cp0':['Cp0_idealgas','Cp0','cp0','cp0_idealgas','Cp_ideal'],'alphaV':['alpha_V','alphaV','alpha']}
for key,aliases in fieldaliases.items():
 actual=next((x for x in aliases if x in available),None)
 if actual:fields[fields.index(key)]=actual
assert set(fields)==available,(fields,available)
allpaths=list((B/'astra62_whole_20261203/evaluation/extra_selected').glob('*/score_summary.json'))
legacy=B/'titan_whole_migration_20261010'
for p in legacy.rglob('score_summary.json'):
 if p.parent.parent.name=='extra_selected':
  dd=read(p)
  if dd.get('native_pass')==42 and dd.get('independent_pass')==18:allpaths.append(p)
assert len({p.parent.name for p in allpaths})==30
for p in allpaths:
 dd=read(p)['details'];assert len(dd)==42
 assert [sum(r['independent_pass'] for r in dd if r['field']==f) for f in fields]==[6,6,6,0,0,0,0]
cases=tomllib.loads((B/'titan_whole_migration_20261010/private_qualification/cases.toml').read_text())['cases'];caseby={c['case_id']:c for c in cases}
ys=[0,1,2,3.8,4.8,5.8,6.8];names=['Density','Thermal expansion','Temperature from pressure and density','Ideal-gas $C_p$','$C_p$','$C_v$','Speed of sound']
fig,(a,b)=plt.subplots(1,2,figsize=(10,5.8),gridspec_kw={'width_ratios':[1,1.35]},sharey=True);fig.subplots_adjust(left=.34,right=.98,wspace=.18,bottom=.22,top=.86)
a.set_title('A  States passing by reference',loc='left',pad=45);b.set_title('B  Deviation from independent reference',loc='left',pad=45)
export=[]
for i,(f,y) in enumerate(zip(fields,ys)):
 rr=[r for r in details if r['field']==f];assert len(rr)==6
 for j,k in enumerate(['native_pass','independent_pass']):
  n=sum(r[k] for r in rr);a.add_patch(Rectangle((j-.45,y-.38),.9,.76,fc='#555555' if n==6 else '#F0F0F0',ec='white'));a.text(j,y,f'{n}/6',ha='center',va='center',color='white' if n==6 else 'black')
 tol=rr[0]['rtol']*100;b.plot([tol,tol],[y-.32,y+.32],color='#999999',lw=2)
 for r in rr:
  c=caseby[r['case_id']];species=c['species'][0];delta=(r['candidate']-r['independent'])/r['independent']*100
  b.scatter(max(abs(delta),.001),y,marker='o' if species.lower() in ['methane','ch4'] else '^',s=25,color='black',zorder=3)
  export.append(dict(property=f,case_id=r['case_id'],species=species,T_K=c['T_K'],P_Pa=c['P_Pa'],candidate=r['candidate'],native=r['native'],independent=r['independent'],signed_deviation_percent=delta,relative_tolerance_percent=tol,native_pass=r['native_pass'],independent_pass=r['independent_pass']))
  if r['case_id'].startswith('W-01-') and f in ['Cp','ssound']:
   b.annotate(f'{delta:+.1f}%',(abs(delta),y),xytext=(-6 if f=='Cp' else 6,-15),textcoords='offset points',ha='right' if f=='Cp' else 'left',fontsize=8)
a.set(xlim=(-.5,1.5),xticks=[0,1],xticklabels=['Native Fortran\noutputs','Independent\nreference'],yticks=ys,yticklabels=names,ylim=(8.0,-1));a.xaxis.tick_top();a.tick_params(length=0,labelsize=9)
a.text(-.48,-.65,'From the residual part only',fontsize=8,va='center')
a.text(-.48,3.15,'Using the ideal-gas heat capacity',fontsize=8,va='center')
for j,s in enumerate(['42/42','18/42']):a.text(j,7.65,s,ha='center',va='center')
b.set(xscale='log',xlim=(.0008,100),xticks=[.001,.01,.1,1,10,100],xticklabels=['< 0.001','0.01','0.1','1','10','100'],xlabel='Absolute deviation (%)');b.tick_params(axis='y',left=False,labelleft=False);b.grid(axis='x',color='#E4E8EB',lw=.7)
b.legend([Line2D([],[],marker='o',color='black',ls=''),Line2D([],[],marker='^',color='black',ls=''),Line2D([],[],marker='|',color='#999999',ls='',ms=10)],['CH$_4$','N$_2$','Row tolerance'],loc='upper center',bbox_to_anchor=(.5,-.18),ncol=3,frameon=False,fontsize=8)
save(fig,8)
with (O/'Figure_8_property_data.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.DictWriter(f,fieldnames=list(export[0]));w.writeheader();w.writerows(export)
(O/'figures678_audit.json').write_text(json.dumps(dict(new_model_runs=0,new_candidate_executions=0,property_source=str(source.relative_to(R)),property_summaries_checked=len(allpaths),unique_property_replicates_checked=len({p.parent.name for p in allpaths}),failed_states=int((matrix>0).sum()),failure_counts={c:int((matrix==i).sum()) for i,c in enumerate(cats)}),indent=2))
