from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
O=Path(__file__).parent;R=O.parents[1]
cv=json.loads((R/'outputs/jcim_external_review_20261030/data/coverage_endpoints.json').read_text())
M=['Sol 5.6','Astra 6','Sol 6.1'];C=dict(zip(M,['#B85C20','#216C8C','#2B7F62']))
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.labelweight':'normal','axes.titleweight':'bold','axes.edgecolor':'black','axes.linewidth':.7,'svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(10,6.3));gs=fig.add_gridspec(2,3,hspace=.98,wspace=.18,height_ratios=[1,.85])
first=None
for j,m in enumerate(M):
 a=fig.add_subplot(gs[0,j],sharey=first)
 if first is None:first=a
 a.set_title(chr(65+j)+'  '+m.replace(' ','-'),loc='left',pad=15)
 a.grid(axis='y',color='#E4E8EB',lw=.7);a.set_axisbelow(True)
 for x,g in enumerate(['original','augmented']):
  pair=[]
  for k,view in enumerate(['original','selected']):
   rr=[r for r in cv if r['model']==m and r['gate']==g and r['view']==view];assert len(rr)==30
   n=sum(r['complete'] for r in rr);xx=x+(-.08 if k==0 else .08);pair.append((xx,n))
   a.scatter(xx,n,facecolor='white' if k==0 else C[m],edgecolor=C[m],s=40,zorder=3)
  a.plot(*zip(*pair),color=C[m],lw=.8)
  if pair[0][1]==pair[1][1]:a.annotate(f'{pair[0][1]}/30',(x,pair[0][1]),xytext=(0,11),textcoords='offset points',ha='center',color=C[m],fontsize=9)
  else:
   for k,(xx,n) in enumerate(pair):a.annotate(f'{n}/30',(xx,n),xytext=(-5 if k==0 else 4,10),textcoords='offset points',ha='right' if k==0 else 'left',color=C[m],fontsize=9)
 a.set(xticks=[0,1],xticklabels=['Original\nsuite','Extended\nsuite'],xlim=(-.5,1.5),ylim=(0,35),yticks=[0,10,20,30])
 if j==0:a.set_ylabel('Replicates with complete VLE (of 30)')
 else:a.tick_params(axis='y',labelleft=False)
 for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontweight('normal')
a=fig.add_subplot(gs[1,:]);a.set_title('D  Selected submissions by starting condition and public suite',loc='left',pad=42)
pos=[0,1,2.3,3.3,4.6,5.6]
for i,m in enumerate(M):
 cm=LinearSegmentedColormap.from_list('row',['#F5F6F8',C[m]])
 for j,(b,g) in enumerate([(b,g) for b in ['gross_source','titan_source','source_free'] for g in ['original','augmented']]):
  rr=[r for r in cv if r['model']==m and r['base']==b and r['gate']==g and r['view']=='selected'];assert len(rr)==10
  n=sum(r['complete'] for r in rr);p=sum(r['points'] for r in rr);x=pos[j]
  a.add_patch(Rectangle((x-.47,i-.43),.94,.86,fc=cm(n/10),ec='white'))
  a.text(x,i,f'{n}/10 replicates\n{p}/330 states',ha='center',va='center',fontsize=8.3,color='white' if n>=7 else 'black')
a.set(xlim=(-.55,6.15),ylim=(2.5,-.5),yticks=range(3),yticklabels=[m.replace(' ','-') for m in M],xticks=pos,xticklabels=['Original','Extended']*3)
for x,label in zip([.5,2.8,5.1],['Gross-based','Titan-based','Code-free']):a.text(x,-.7,label,ha='center',va='bottom',fontweight='normal',fontsize=10)
a.tick_params(length=0,labelsize=9)
for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontweight('normal')
for spine in a.spines.values():spine.set_visible(False)
fig.legend([Line2D([],[],marker='o',mfc='white',color='black',ls=''),Line2D([],[],marker='o',color='black',ls='')],['Initial submission','Selected submission'],loc='upper center',bbox_to_anchor=(.5,.53),ncol=2,frameon=False,fontsize=9)
for e in ['png','svg','pdf']:fig.savefig(O/f'Figure_5.{e}',dpi=250,bbox_inches='tight')
