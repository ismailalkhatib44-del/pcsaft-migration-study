"""Promote the reviewed extension into main Figure 5; no model execution."""
from pathlib import Path
import json,hashlib
from copy import deepcopy
from lxml import etree as E
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from docx_patch import Document,text,NS,W,fragment
O=Path(__file__).parent;N=O/'main_figure_revision';N.mkdir(exist_ok=True);(N/'qa').mkdir(exist_ok=True)
data=json.loads((O/'figure_data.json').read_text());colors=['#216C8C','#2B7F62','#234A79'];ink='#26313B'
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#7D8790','axes.linewidth':.7,'text.color':ink,'axes.labelcolor':ink,'svg.fonttype':'none','pdf.fonttype':42})
fig,aa=plt.subplots(2,2,figsize=(8.6,7.0));fig.subplots_adjust(hspace=.75,wspace=.42,bottom=.10,top=.93,left=.09,right=.97)
for ax,title in zip(aa.flat,['A  Targeted versus whole-source VLE','B  Whole-source public acceptance','C  Whole-source complete private VLE','D  Whole-source extra-capability agreement']):
 ax.set_title(title,loc='left',pad=14);ax.grid(axis='y',color='#E4E8EB',lw=.7);ax.set_axisbelow(True);ax.set(ylim=(-8,120),yticks=[0,25,50,75,100],ylabel='Replicates passing (%)')
ax=aa[0,0]
for i,r in enumerate(data[:2]):
 for j,(v,marker) in enumerate([(10,'o'),(r['selected_vle'],'s')]):
  x=i+(-.12 if j==0 else .12);ax.scatter(x,v*10,marker=marker,s=43,color=colors[i],zorder=3);ax.annotate(f'{v}/10',(x,v*10),xytext=(0,10),textcoords='offset points',ha='center',color=colors[i],fontsize=10)
ax.set(xticks=[0,1],xticklabels=['Astra-6','Sol-6.1'],xlim=(-.6,1.6))
ax.legend([Line2D([],[],marker=m,color=ink,ls='') for m in ['o','s']],['Targeted','Whole-source'],loc='upper center',bbox_to_anchor=(.5,-.19),frameon=False,ncol=2,fontsize=9)
for ax,keys in [(aa[0,1],('initial_public','selected_public')),(aa[1,0],('initial_vle','selected_vle'))]:
 for i,(r,c) in enumerate(zip(data,colors)):
  vals=[]
  for k,key in enumerate(keys):
   x=i+(-.08 if k==0 else .08);v=r[key]*10;vals.append((x,v));ax.scatter(x,v,s=43,facecolor='white' if k==0 else c,edgecolor=c,zorder=3)
   offset=(0,-18 if k==0 else 10)
   ax.annotate(f'{r[key]}/10',(x,v),xytext=offset,textcoords='offset points',ha='center',color=c,fontsize=10)
  ax.plot(*zip(*vals),color=c,lw=.8,alpha=.65)
 ax.set(xticks=range(3),xticklabels=[r['model'] for r in data],xlim=(-.5,2.5))
 ax.legend([Line2D([],[],marker='o',mfc='white',color=ink,ls=''),Line2D([],[],marker='o',color=ink,ls='')],['Initial','After public repair'],loc='upper center',bbox_to_anchor=(.5,-.19),frameon=False,ncol=2,fontsize=9)
ax=aa[1,1];ax.set_ylabel('Scalar comparisons passing (%)')
for i,(r,c) in enumerate(zip(data,colors)):
 ax.plot([i,i],[r['independent']/420*100,r['native']/420*100],color=c,lw=.8,alpha=.65)
 for k,key in enumerate(['native','independent']):
  v=r[key]/420*100;ax.scatter(i,v,s=43,facecolor='white' if k==0 else c,edgecolor=c,zorder=3);ax.annotate(f'{r[key]}/420',(i,v),xytext=(0,10 if k==0 else -18),textcoords='offset points',ha='center',color=c,fontsize=10)
ax.set(xticks=range(3),xticklabels=[r['model'] for r in data],xlim=(-.5,2.5))
ax.legend([Line2D([],[],marker='o',mfc='white',color=ink,ls=''),Line2D([],[],marker='o',color=ink,ls='')],['Native source','Independent'],loc='upper center',bbox_to_anchor=(.5,-.19),frameon=False,ncol=2,fontsize=9)
for ext in ['png','svg','pdf']:fig.savefig(N/f'Figure_5.{ext}',dpi=350,bbox_inches='tight')
plt.close(fig)
main=Document(O/'PC-SAFT_Migration_JCIM_Manuscript_3Dec2026_Astra62_extension_red.docx')
caption=main.find('Figure 5. Original Astra-6')
newcaption='Figure 5. Titan migration under targeted and whole-source instructions. (A) Complete private VLE success after public-only repair for targeted and whole-source Astra-6 and Sol-6.1 submissions (ten replicates per model and scope). (B) Whole-source public acceptance and (C) complete private VLE success before and after public repair, including the later Astra-6.2 extension (ten replicates per model). Complete VLE requires all 33 states to pass. (D) Selected whole-source extra-capability agreement with the native Fortran outputs and the independent reference, pooled over 42 scalar comparisons per replicate (420 per model); these comparisons are dependent. Open and filled symbols in B and C denote initial and selected submissions, and in D denote native and independent agreement. Connectors in D compare reference measures, not development stages. Astra-6.2 was evaluated in a later campaign without targeted controls; campaign date and client changes are not isolated from model version.'
main.replace(text(caption),newcaption,caption)
for run in caption.xpath('./w:r[w:t]',namespaces=NS):
 for bold in run.xpath('./w:rPr/w:b|./w:rPr/w:bCs',namespaces=NS):bold.getparent().remove(bold)
 if (run.find(W+'t').text or '').startswith('Figure 5.'):
  rest=fragment(run,run.find(W+'t').text[len('Figure 5.'):]);run.find(W+'t').text='Figure 5.';E.SubElement(run.find(W+'rPr'),W+'b');caption.insert(caption.index(run)+1,rest)
# Replace only the Figure 5 drawing; preserve the old media part for provenance.
imagep=caption.getprevious()
while imagep is not None and not imagep.xpath('.//a:blip',namespaces=NS):imagep=imagep.getprevious()
assert imagep is not None
rels=E.fromstring(main.parts['word/_rels/document.xml.rels']);rn='{http://schemas.openxmlformats.org/package/2006/relationships}'
rid='rIdFigure5Astra62';assert not any(r.get('Id')==rid for r in rels)
E.SubElement(rels,rn+'Relationship',Id=rid,Type=NS['r']+'/image',Target='media/figure5_astra62.png')
for b in imagep.xpath('.//a:blip',namespaces=NS):b.set('{'+NS['r']+'}embed',rid)
width,height=Image.open(N/'Figure_5.png').size;cx=5486400;cy=round(cx*height/width)
for ext in imagep.xpath('.//wp:extent|.//a:xfrm/a:ext',namespaces=NS):ext.set('cx',str(cx));ext.set('cy',str(cy))
main.parts['word/_rels/document.xml.rels']=E.tostring(rels,xml_declaration=True,encoding='UTF-8',standalone=True);main.parts['word/media/figure5_astra62.png']=(N/'Figure_5.png').read_bytes()
p=main.find('The broader task proved markedly harder')
main.replace('Figure 5A','Figure 5B',p)
# The newly changed first citation must stay B; replace the later extra-capability citation separately.
main.replace('recovered in full (Figure 5B)','recovered in full (Figure 5D)',p)
p=main.find('The price of the broader scope appeared');main.replace('Complete VLE fell to','Complete VLE (Figure 5A) fell to',p)
p=main.find('To examine whether these whole-source difficulties persisted')
main.replace('(Section S8 and Figure S5 in the SI)','(Figure 5B,C; Section S8 in the SI)',p)
main.replace('All ten passed the public suite on the initial submission, without repair, and all ten passed the withheld homogeneous suite and the complete VLE benchmark (330/330 states).','All ten passed the public suite on the initial submission, without repair (Figure 5B), and all ten passed the withheld homogeneous suite and the complete VLE benchmark (330/330 states; Figure 5C).',p)
p=main.find('Every selected submission in the original 20-replicate');main.replace('Figure 5B','Figure 5D',p)
p=main.find('The Astra-6.2 extension retained');main.replace('Figure S5C','Figure 5D',p)
p=main.find('Astra-6.2 whole-source extension, per-replicate results');main.replace('Section S8, Figure S5, Tables S4–S6','Section S8, Tables S4–S6',p)
si=Document(O/'PC-SAFT_Migration_JCIM_SI_3Dec2026_Astra62_extension_red.docx')
p=si.find('Contents: S1, repair resources');si.replace('Figure S5, Tables S4–S6','main-text Figure 5, Tables S4–S6',p)
p=si.find('Figure S5. Whole-source Titan recovery');ip=p.getprevious();assert ip.xpath('.//a:blip',namespaces=NS);ip.getparent().remove(ip)
si.replace(text(p),'Whole-source comparisons, including the Astra-6.2 extension, are shown in Figure 5 of the manuscript. Tables S4–S6 below retain the per-replicate outcomes, recorded model-call resources, and tolerance-sensitivity results.',p)
for label in ['Table S4. Astra-6.2','Table S5. Recorded Astra-6.2','Table S6. Tolerance sensitivity']:
 p=si.find(label);pr=p.find(W+'pPr')
 if pr is None:pr=E.SubElement(p,W+'pPr')
 if pr.find(W+'keepNext') is None:E.SubElement(pr,W+'keepNext')
for kind,d in [('Manuscript',main),('SI',si)]:
 d.save(N/f'PC-SAFT_Migration_JCIM_{kind}_3Dec2026_main_Figure5_red.docx');d.save(N/'qa'/f'{kind.lower()}_reading.docx',reading=True)
(N/'figure_data.json').write_text(json.dumps({'whole_source':data,'targeted_selected_complete_vle':{'Astra-6':10,'Sol-6.1':10},'targeted_denominator':10,'astra62_targeted_available':False},indent=2)+'\n')
(N/'change_audit.json').write_text(json.dumps({'main':main.changes,'si':si.changes,'source_hashes':{'main':main.original_hash,'si':si.original_hash},'no_new_runs':True},indent=2)+'\n')
print(N)
