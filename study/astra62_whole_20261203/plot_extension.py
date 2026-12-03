"""Plot completed archived endpoints in the established Matplotlib style."""
from pathlib import Path
import json,collections,csv,hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
O=Path(__file__).resolve().parent;R=O.parents[3]
summary=json.loads((O/'analysis/summary.json').read_text());F=R/'outputs/astra62_extension_20261203/figures';F.mkdir(parents=True,exist_ok=True)
old=json.loads((R/'outputs/jcim_external_review_20261030/data/whole_source_endpoints.json').read_text())
extra=json.loads((R/'outputs/jcim_external_review_20261030/data/whole_extra_endpoints.json').read_text())
BASE=O.parent/'titan_whole_migration_20261010'
registry={r['run_id']:r for r in [json.loads(p.read_text()) for p in (BASE/'selected').glob('*.json')]}
assert len(registry)==20
models=['Astra-6','Sol-6.1','Astra-6.2'];colors=['#216C8C','#2B7F62','#234A79'];data=[];historical=[];source_hashes={}
def raw(p):
 source_hashes[p.relative_to(R).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
 return json.loads(p.read_text())
for tag,name in [('ASTRA',models[0]),('SOL61',models[1])]:
 groups=collections.defaultdict(list)
 for r in old:
  if r['model']==tag:groups[r['run_id']].append(r)
 assert len(groups)==10
 originals=[];selected=[]
 for rid in groups:
  k=int(registry[rid]['selected_shot'])
  ip=raw(BASE/f'evaluation/public_shot0/{rid}/public_outcome.json')
  sp=raw(BASE/f'evaluation/public_shot{k}/{rid}/public_outcome.json')
  iv=raw(BASE/f'original_phase_namespace/evaluation/phase_selected/{rid}/score_summary.json')
  sv=raw(BASE/f'evaluation/phase_selected/{rid}/score_summary.json')
  for view,pub,phase,shot in [('original',ip,iv,0),('selected',sp,sv,k)]:historical.append(dict(run_id=rid,model=name,view=view,shot=shot,public=pub['public_full_pass'],vle=phase['complete_suite_pass'],passing_points=phase['passing_points']))
  originals.append(dict(public=ip['public_full_pass'],vle=iv['complete_suite_pass']))
  selected.append(dict(public=sp['public_full_pass'],vle=sv['complete_suite_pass']))
 ex=[r for r in extra if r['model']==tag and r['view']=='selected'];assert len(ex)==10
 data.append(dict(model=name,initial_public=sum(r['public'] for r in originals),selected_public=sum(r['public'] for r in selected),initial_vle=sum(r['vle'] for r in originals),selected_vle=sum(r['vle'] for r in selected),native=sum(r['native'] for r in ex),independent=sum(r['independent'] for r in ex)))
a=summary['totals'];data.append(dict(model=models[2],initial_public=a['original']['public'],selected_public=a['selected']['public'],initial_vle=a['original']['complete_vle'],selected_vle=a['selected']['complete_vle'],native=a['selected']['extra_native'],independent=a['selected']['extra_independent']))
ink='#26313B';grid='#E4E8EB'
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#7D8790','axes.linewidth':.7,'text.color':ink,'axes.labelcolor':ink,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
fig,axes=plt.subplots(1,3,figsize=(8.0,4.4));fig.subplots_adjust(wspace=.65,bottom=.25)
for j,(ax,title) in enumerate(zip(axes,['A  Public acceptance','B  Complete private VLE','C  Extra-capability\nagreement'])):
 ax.set_title(title,loc='left',pad=15);ax.grid(axis='y',color=grid,lw=.7);ax.set_axisbelow(True)
 for i,(r,c) in enumerate(zip(data,colors)):
  keys=[('initial_public','selected_public'),('initial_vle','selected_vle'),('native','independent')][j];n=420 if j==2 else 10
  vals=[]
  for k,key in enumerate(keys):
   x=i if j==2 else i+(-.1 if k==0 else .1);v=r[key]/n*100;vals.append((x,v))
   ax.scatter(x,v,s=42,facecolor='white' if k==0 else c,edgecolor=c,zorder=3)
   offset=(-5 if k==0 else 5,10 if k==0 else -18)
   if j==1 and r[keys[0]]!=r[keys[1]]:offset=(8,-18) if k==0 else (8,10)
   ax.annotate(f'{r[key]}/{n}',(x,v),xytext=offset,textcoords='offset points',ha='center',color=c,fontsize=9.5)
  ax.plot(*zip(*vals),color=c,lw=.8,alpha=.7)
 ax.set(xticks=range(3),xticklabels=models,ylim=(-10,120),yticks=[0,25,50,75,100],ylabel='Scalar comparisons passing (%)' if j==2 else 'Replicates passing (%)');ax.tick_params(axis='x',labelrotation=25,labelsize=9)
fig.legend([Line2D([],[],marker='o',mfc='white',color=ink,ls=''),Line2D([],[],marker='o',color=ink,ls='')],['Initial (A,B) / native (C)','Selected (A,B) / independent (C)'],loc='lower center',bbox_to_anchor=(.5,.02),ncol=2,frameon=False,fontsize=9)
for ext in ['png','svg','pdf']:fig.savefig(F/f'Figure_S5.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)
(F.parent/'figure_data.json').write_text(json.dumps(data,indent=2)+'\n')
(F.parent/'historical_comparison_endpoints.json').write_text(json.dumps(dict(records=historical,source_hashes=source_hashes,primary_scores_changed=False,note='Explicit views reconstructed from primary per-run outcomes; older flat endpoint export did not reliably distinguish original and selected fields. Original export retained.'),indent=2)+'\n')
print(F/'Figure_S5.png')
