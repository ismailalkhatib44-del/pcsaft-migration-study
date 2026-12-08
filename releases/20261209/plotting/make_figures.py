from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
O=Path(__file__).parent;R=O.parents[1]
read=lambda p:json.loads(p.read_text(encoding='utf-8-sig'))
D=read(R/'outputs/final_layout_20261205/figure_data.json');S=D['records'];stats=D['stats']
res=read(R/'outputs/final_layout_20261205/resource_data.json')
M=list(stats);C=dict(zip(M,['#855EAD','#B85C20','#216C8C','#2B7F62','#C66A86']))
ink='#000000';grid='#E4E8EB';lab=lambda m:m.replace(' ','-')
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.labelsize':10,'axes.labelweight':'bold','axes.titlesize':11,'axes.titleweight':'bold','axes.titlecolor':'black','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'black','axes.linewidth':.7,'text.color':ink,'axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','svg.fonttype':'none','pdf.fonttype':42})
def axis(a,title,orient='y'):
 a.set_title(title,loc='left',pad=14);a.grid(axis=orient,color=grid,lw=.7);a.set_axisbelow(True)
 a.spines[['top','right']].set_visible(True)
def save(fig,n):
 for a in fig.axes:
  a.title.set_color('black');a.title.set_fontweight('bold')
  a.xaxis.label.set_fontweight('normal');a.yaxis.label.set_fontweight('normal')
  for tick in a.get_xticklabels()+a.get_yticklabels():tick.set_fontweight('normal');tick.set_color('black')
  for spine in a.spines.values():spine.set_edgecolor('black')
 for e in ['png','pdf','svg']:fig.savefig(O/f'Figure_{n}.{e}',dpi=250,bbox_inches='tight')
 plt.close(fig)
fig=plt.figure(figsize=(6.7,6.8));gs=fig.add_gridspec(2,1,height_ratios=[1,1],hspace=.7)
a=fig.add_subplot(gs[0]);axis(a,'A  Public acceptance through repair')
for m in M:
 vals=[sum(r['public']=='True' and (m=='Astra 6.2' or int(r['selected_shot'])<=k) for r in S if r['model']==m) for k in range(6)]
 a.plot(range(6),vals,'o-',c=C[m],ms=4,lw=1.3)
a.set(xlabel='Public repair round (0 = initial submission)',ylabel='Replicates passing (of 30)',ylim=(-1,34),yticks=[0,10,20,30],xlim=(-.15,5.15),xticks=range(6))
a.annotate('30/30 each · four LLMs',(5,30),xytext=(-8,-15),textcoords='offset points',ha='right',va='top',fontsize=8.5)
a.annotate('16/30',(5,16),xytext=(-8,-13),textcoords='offset points',ha='right',va='top',color=C[M[0]],fontsize=9)
a.legend([Line2D([],[],marker='o',color=C[m],lw=1) for m in M],[lab(m) for m in M],loc='upper center',bbox_to_anchor=(.5,-.27),ncol=5,frameon=False,fontsize=8,columnspacing=1.1,handlelength=1.6)
a=fig.add_subplot(gs[1]);axis(a,'B  Repair time','x')
for i,m in enumerate(M[:4]):
 rr=next(r for r in res if r['model']==m and r['phase']=='Repair');v=rr['seconds']/3600
 a.scatter(v,i,c=C[m],s=35,zorder=3)
 label=(f'≥ {v:.2f} h' if i==0 else f'{v:.2f} h')+f" · {stats[m]['recorded_repairs']} rounds"
 a.annotate(label,(v,i),xytext=(0,-12),textcoords='offset points',ha='right' if i==0 else 'left',va='top',fontsize=9,color=C[m])
a.set(yticks=range(4),yticklabels=[lab(m) for m in M[:4]],ylim=(3.9,-.6),xlim=(0,6),xticks=range(7),xlabel='Recorded model response time across repair calls (h)')
save(fig,2)
fig,aa=plt.subplots(2,1,figsize=(9,7.0));fig.subplots_adjust(hspace=.8)
a=aa[0];axis(a,'A  Selected submissions on the public and private suites')
for i,m in enumerate(M):
 xs=np.arange(3)+(i-2)*.09;vv=[stats[m][k] for k in ['public','joint','vle']]
 a.scatter(xs,vv,color=C[m],s=30,zorder=3)
for j,key in enumerate(['public','joint','vle']):
 groups={}
 for i,m in enumerate(M):groups.setdefault(stats[m][key],[]).append((j+(i-2)*.09,m))
 for n,points in groups.items():
  x=np.mean([p[0] for p in points]);color=ink if len(points)>1 else C[points[0][1]]
  a.annotate(f'{n}/30',(x,n),xytext=(0,11 if n!=29 else -18),textcoords='offset points',ha='center',color=color,fontsize=9)
a.set(xticks=range(3),xticklabels=['Public','Public + private suite A','Public + private suite B\n(all 33 states)'],ylabel='Replicates passing (of 30)',ylim=(-3,36),xlim=(-.5,2.5),yticks=[0,10,20,30])
a.legend([Line2D([],[],marker='o',color=C[m],ls='') for m in M],[lab(m) for m in M],loc='upper center',bbox_to_anchor=(.5,-.24),frameon=False,ncol=5,fontsize=8.5)
a=aa[1];axis(a,'B  Complete VLE replicates and passing VLE states')
for i,m in enumerate(M):
 v=stats[m]['vle']/30*100;p=stats[m]['states']/990*100;a.plot([i,i],[v,p],color=C[m],lw=1)
 shift=.055 if v==p or m=='Sol 6.1' else 0
 a.scatter(i-shift,v,c=C[m],s=35,zorder=3);a.scatter(i+shift,p,facecolor='white',edgecolor=C[m],s=35,zorder=3)
 a.annotate(f"{stats[m]['vle']}/30",(i-shift,v),xytext=(-7,-19 if v==p else 3),textcoords='offset points',ha='right',fontsize=9,color=C[m])
 a.annotate(f"{stats[m]['states']}/990",(i+shift,p),xytext=(7,8),textcoords='offset points',ha='left',fontsize=9,color=C[m])
a.set(xticks=range(5),xticklabels=[lab(m) for m in M],ylabel='Passing (%)',ylim=(-9,116),yticks=[0,25,50,75,100],xlim=(-.5,4.6));a.tick_params(axis='x',labelsize=8.5)
for tick in a.get_xticklabels():tick.set_fontweight('bold')
a.legend([Line2D([],[],marker='o',color=ink,ls=''),Line2D([],[],marker='o',mfc='white',color=ink,ls='')],['Complete VLE replicates','Passing VLE states'],loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,frameon=False,fontsize=9)
save(fig,3)
records=list(csv.DictReader((R/'outputs/targeted_resource_audit_20261103/targeted_records.csv').open(encoding='utf-8-sig')))
new=read(R/'experiment_master/low_touch_oneshot/revision_20260916/astra62_targeted_20261204/analysis/summary.json')
condition={r['run_id']:r['condition'] for r in S}
for r in new['resources']:
 if r['shot']==0:records.append(dict(model='Astra 6.2',phase='Original',prompt='single',condition=condition[r['run_id']],seconds=r['duration_seconds']))
bs=['gross_source','titan_source','source_free'];times={}
fig,aa=plt.subplots(3,1,figsize=(8.3,8));fig.subplots_adjust(hspace=.62,left=.15)
for k,(a,key,title) in enumerate(zip(aa,['initial_public','vle','time'],['A  Initial public acceptance','B  Complete VLE success on private suite B','C  Mean response time of the initial submission'])):
 a.set_title(title,loc='left',pad=15)
 for i,m in enumerate(M):
  cm=LinearSegmentedColormap.from_list('row',['#F5F6F8',C[m]])
  for j,b in enumerate(bs):
   if key=='time':
    rr=[float(r['seconds'])/60 for r in records if r['model']==m and r['phase']=='Original' and r['prompt']=='single' and r['condition']==b and r['seconds']!=''];assert len(rr)==10
    n=float(np.mean(rr));txt=f'{n:.1f} min';fraction=n/20;times[f'{m}/{b}']=n
   else:n=sum(r[key]=='True' for r in S if r['model']==m and r['condition']==b);txt=f'{n}/10';fraction=n/10
   a.add_patch(Rectangle((j-.47,i-.44),.94,.88,fc=cm(fraction),ec='white'));a.text(j,i,txt,ha='center',va='center',fontsize=10,color='white' if fraction>=.7 else ink)
 a.set(xlim=(-.5,2.5),ylim=(4.5,-.5),yticks=range(5),yticklabels=[lab(m) for m in M],xticks=range(3),xticklabels=['Gross-based','Titan-based','Code-free']);a.tick_params(length=0);a.spines[['left','bottom']].set_visible(False)
save(fig,4)
(O/'data_check.json').write_text(json.dumps(dict(stats=stats,mean_initial_minutes=times,new_model_runs=0,new_scientific_runs=0),indent=2))
