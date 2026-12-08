"""Repackage saved evidence only; no model calls or scientific execution."""
from pathlib import Path
import json,csv,collections,tomllib,copy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
R=Path(__file__).resolve().parents[2];O=Path(__file__).parent;F=O/'figures';F.mkdir(exist_ok=True)
read=lambda p:json.loads((R/p).read_text(encoding='utf-8-sig'))
M=['Luna 5.6','Sol 5.6','Astra 6','Sol 6.1','Astra 6.2'];C=dict(zip(M,['#855EAD','#B85C20','#216C8C','#2B7F62','#C66A86']));lab=lambda m:m.replace(' ','-')
T=list(csv.DictReader((R/'outputs/jcim_external_review_20261030/data/targeted/matched_lineages.csv').open(encoding='utf-8-sig')))
res=read('outputs/targeted_resource_audit_20261103/resource_summary.json');detail=read('outputs/targeted_resource_audit_20261103/source_prompt_detail.json');resources=read('outputs/final_layout_20261205/resource_data.json');info=read('outputs/jcim_external_review_20261030/data/information_endpoints.json');ir=read('outputs/jcim_information_revision_20261103/information_resource_summary.json');single=read('outputs/review_structure_20261204/single_prompt_results.json');a62=read('experiment_master/low_touch_oneshot/revision_20260916/astra62_targeted_20261204/analysis/summary.json')
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','axes.labelweight':'normal','axes.edgecolor':'black','axes.linewidth':.8,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','svg.fonttype':'none','pdf.fonttype':42})
def save(fig,n):
 for ext in ['png','svg','pdf']:fig.savefig(F/f'Figure_S{n}.{ext}',dpi=320,bbox_inches='tight')
 plt.close(fig)
def axis(a,title):
 a.set_title(title,loc='left',pad=12);a.grid(axis='y',color='#E4E8EB',lw=.7);a.set_axisbelow(True)
 for s in a.spines.values():s.set_visible(True);s.set_color('black')
fig,axs=plt.subplots(2,2,figsize=(8.1,6.7));fig.subplots_adjust(hspace=.7,wspace=.42,bottom=.16)
for j,(a,key,title) in enumerate(zip(axs.flat,['initial_public','vle','mean_minutes','mean_input_tokens'],['A  Initial public acceptance','B  Complete VLE success on private suite B','C  Mean response time of the initial submission','D  Mean input tokens of the initial submission'])):
 axis(a,title.replace(' of the initial submission','\nof the initial submission').replace(' on private suite B','\non private suite B'))
 for i,m in enumerate(M[:4]):
  vv=[]
  for k,p in enumerate(['single','staged']):
   rs=next(r for r in res if r['model']==m and r['phase']=='Original' and r['prompt']==p)
   n=sum(r[key]=='True' for r in T if r['model']==m and r['prompt']==p) if j<2 else rs[key]
   v=n if j<3 else n/1e6;x=i+(-.12 if k==0 else .12);vv.append(v)
   a.scatter(x,v,c=C[m],marker='o' if k==0 else 's',s=34,zorder=3)
   text=f'{n}/30' if j<2 else (f'{v:.1f}' if j==2 else f'{v:.2f}')
   if k==1 and vv[0]==v:continue
   a.annotate(text,(x,v),xytext=(-8 if k==0 else 9,8 if k==0 or (j<2 and v<3) else -15),textcoords='offset points',ha='center',color=C[m],fontsize=8)
 a.set(xticks=range(4),xticklabels=[lab(m) for m in M[:4]],xlim=(-.6,3.6));a.tick_params(axis='x',rotation=15)
 if j<2:a.set(ylim=(-2,34),yticks=[0,10,20,30],ylabel='Replicates passing (of 30)')
 else:a.set_ylim(0,max(a.get_ylim()[1]*1.2,1));a.set_ylabel('Response time (min per replicate)' if j==2 else 'Input tokens (millions per replicate)')
fig.legend([Line2D([],[],marker=z,color='black',ls='') for z in ['o','s']],['Single prompt','Four-stage prompt'],loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False);save(fig,1)
conditions=['gross_source','titan_source','source_free'];cl=['Gross-based','Titan-based','Code-free'];xs=[0,1,2.35,3.35,4.7,5.7]
fig,axs=plt.subplots(2,1,figsize=(8.1,4.9));fig.subplots_adjust(hspace=.9,left=.13,bottom=.13)
for a,key,title in zip(axs,['initial_public','vle'],['A  Initial public acceptance','B  Complete VLE success on private suite B']):
 a.set_title(title,loc='left',pad=56)
 for i,m in enumerate(M[:4]):
  cm=LinearSegmentedColormap.from_list('row',['#F5F6F8',C[m]])
  for j,(b,p) in enumerate((b,p) for b in conditions for p in ['single','staged']):
   n=sum(r[key]=='True' for r in T if r['model']==m and r['condition']==b and r['prompt']==p);a.add_patch(Rectangle((xs[j]-.47,i-.43),.94,.86,fc=cm(n/10),ec='white'));a.text(xs[j],i,f'{n}/10',ha='center',va='center',fontsize=9,color='white' if n>=7 else 'black')
 for x,l in zip([.5,2.85,5.2],cl):a.text(x,-1.6,l,ha='center',va='bottom',fontsize=9)
 a.set(xlim=(-.55,6.25),ylim=(3.5,-.5),xticks=xs,xticklabels=['Single\nprompt','Four-stage\nprompt']*3,yticks=range(4),yticklabels=[lab(m) for m in M[:4]]);a.xaxis.tick_top();a.tick_params(length=0,labelsize=9)
save(fig,2)
levels=['code_database','code_database_readme','full_package'];ll=['Code + database','+ README','+ scientific papers']
fig,axs=plt.subplots(2,1,figsize=(8.1,4.9));fig.subplots_adjust(hspace=.75,left=.22,right=.91)
for a,m,letter in zip(axs,M[2:4],['A','B']):
 a.set_title(letter+'  '+lab(m),loc='left',pad=13);cm=LinearSegmentedColormap.from_list('row',['#F5F6F8',C[m]])
 for i,l in enumerate(levels):
  rr=sorted([r for r in info if r['model']==m and r['level']==l],key=lambda r:r['repeat'])
  for j,r in enumerate(rr):
   n=r['points'];a.add_patch(Rectangle((j-.47,i-.43),.94,.86,fc=cm(n/33),ec='white'));a.text(j,i,f'{n}/33',ha='center',va='center',fontsize=9,color='white' if n>=24 else 'black')
  a.text(5.05,i,f'{sum(r["vle"] for r in rr)}/5',ha='center',va='center',fontsize=9)
 a.text(5.05,-.8,'Complete',ha='center',fontsize=9);a.set(xlim=(-.5,5.5),ylim=(2.5,-.5),xticks=range(5),xticklabels=range(1,6),yticks=range(3),yticklabels=ll,xlabel='Replicate');a.tick_params(length=0)
save(fig,3)
fig,axs=plt.subplots(2,3,figsize=(8.1,6));fig.subplots_adjust(wspace=.6,hspace=.8,left=.13,bottom=.12)
for j,(a,key,div,title,xlabel) in enumerate(zip(axs.flat,['seconds','input_tokens','output_tokens']*2,[1800,30000,30000,3600,1e6,1e6],['A  Initial submission: response time','B  Initial submission: input','C  Initial submission: output','D  Repair: response time','E  Repair: input','F  Repair: output'],['Response time\n(min per replicate)','Input tokens\n(thousands per replicate)','Output tokens\n(thousands per replicate)','Response time (h)','Input tokens (millions)','Output tokens (millions)'])):
 axis(a,title.replace(': ',':\n'));phase='Original' if j<3 else 'Repair'
 for i,m in enumerate(M):
  if j>=3 and m==M[4]:a.text(0,i,'Not needed',fontsize=8,va='center');continue
  rr=next(r for r in resources if r['model']==m and r['phase']==phase);v=rr[key]/div;a.scatter(v,i,c=C[m],s=27,zorder=3);a.annotate(('≥ ' if j>=3 and i==0 else '')+f'{v:.2f}',(v,i),xytext=(5,0),textcoords='offset points',va='center',fontsize=8)
 a.set(yticks=range(5),yticklabels=[lab(m) for m in M] if j%3==0 else ['']*5,ylim=(4.5,-.5),xlabel=xlabel);a.set_xlim(0,max(a.get_xlim()[1]*1.5,1))
save(fig,4)
# Tables and document, retaining the checked document's front matter and styles.
base=R/'outputs/final_layout_20261205/PCSAFT_JCIM_SI_5Dec2026_checked_purple.docx';d=Document(base);oldtables=[[[c.text for c in row.cells] for row in t.rows] for t in d.tables]
for e in list(d.element.body)[4:]:
 if e.tag!=qn('w:sectPr'):d.element.body.remove(e)
purple=RGBColor.from_string('7030A0')
def p(text,heading=False):
 q=d.add_paragraph(style='Normal');q.paragraph_format.space_after=Pt(6);q.paragraph_format.keep_with_next=heading;r=q.add_run(text);r.font.color.rgb=purple
 if heading:r.bold=True
 return q
def page():d.add_page_break()
def figure(n,caption):
 q=d.add_paragraph();q.paragraph_format.keep_with_next=True;q.add_run().add_picture(str(F/f'Figure_S{n}.png'),width=Inches(6.35));p(f'Figure S{n}. '+caption)
def table(n,caption,rows,widths=None):
 p(f'Table S{n}. '+caption,True);t=d.add_table(rows=1,cols=len(rows[0]));t.autofit=False
 if widths:
  widths=[v*6.35/sum(widths) for v in widths]
  for col,width in zip(t.columns,widths):col.width=Inches(width)
 for i,v in enumerate(rows[0]):t.rows[0].cells[i].text=str(v)
 for row in rows[1:]:
  cells=t.add_row().cells
  for c,v in zip(cells,row):c.text=str(v)
 for ri,row in enumerate(t.rows):
  pr=row._tr.get_or_add_trPr();pr.append(OxmlElement('w:cantSplit'))
  if ri==0:pr.append(OxmlElement('w:tblHeader'))
  for ci,c in enumerate(row.cells):
   if widths:c.width=Inches(widths[ci])
   for q in c.paragraphs:
    q.paragraph_format.space_after=Pt(3);q.paragraph_format.space_before=Pt(3)
    for r in q.runs:r.font.size=Pt(9);r.font.color.rgb=purple;r.bold=(ri==0)
 return t
p('Contents: S1, single and four-stage prompts (Figure S1); S2, starting condition and prompt (Figure S2); S3, documentation level (Figure S3); S4, generation resources and repair summary (Figure S4, Tables S1–S3); S5, VLE tolerance sensitivity (Table S4); S6, public repair and private-suite failures; S7, whole-source capability declarations (Table S5). Per-replicate scores, saved versions, and detailed evaluator records remain in the study archive and the shareable companion repository as specified in the Data Availability Statement. No exploratory runs are included.')
p('S1. Single and four-stage prompts',True)
p('The original four-model comparison included 240 replicates: three starting conditions, two prompts, and ten replicates per combination. The single prompt was adopted for the main comparison after both prompts had been examined; it was not designated prospectively as the primary prompt. Astra-6.2 was subsequently evaluated with the single prompt only and therefore does not enter the prompt comparison.')
p('The four-stage prompt increased initial public acceptance for Sol-5.6 from 8/30 to 15/30, while Astra-6 and Sol-6.1 remained at 26/30 and 23/30; Luna-5.6 changed from 3/30 to 2/30. Complete VLE success on private suite B changed from 0/30 to 1/30 for Luna-5.6, 9/30 to 6/30 for Sol-5.6, 30/30 to 26/30 for Astra-6, and 29/30 to 28/30 for Sol-6.1. All eight failed Astra-6 states in this comparison occurred with the four-stage prompt on CH₄/propane at 230 K. The four-stage prompt increased processed input approximately fourfold for Luna-5.6 and tenfold for the other models, without a consistent improvement in complete VLE recovery. These counts do not establish a general benefit or penalty from the four-stage prompt.')
figure(1,'Comparison of single and four-stage prompts for the original four models, with 30 replicates per model and prompt. Filled circles denote the single prompt and filled squares the four-stage prompt. (A) Initial public acceptance. (B) Complete VLE success on private suite B for the selected submissions. (C) Mean response time of the initial submission. (D) Mean input tokens of the initial submission; values for the four-stage prompt sum all four calls and include repeated and cached context. Initial response times are recorded for all 30 single-prompt replicates per model and for 29/30 Luna-5.6, 30/30 Sol-5.6, 28/30 Astra-6, and 28/30 Sol-6.1 four-stage replicates. Token records cover all 30 per group.')
page();p('S2. Starting condition and prompt',True)
p('Figure S2 separates the prompt comparison across Gross-based, Titan-based, and code-free conditions. Each entry represents ten replicates. Initial public acceptance and complete VLE recovery are distinct endpoints: the public counts describe initial submissions, whereas private suite B describes submissions selected after public-only repair. The single-prompt columns reproduce the corresponding main-text results; the four-stage columns are supplementary comparisons, not additional single-prompt replicates.')
figure(2,'Outcomes by starting condition and prompt for the original four models. (A) Initial public acceptance and (B) complete VLE success on private suite B after public selection. Each tile gives the number of passing replicates out of ten. Within each starting condition, the single prompt and four-stage prompt are shown side by side. Astra-6.2 has no four-stage comparison.')
p('S3. Documentation level',True)
p('Thirty additional single-prompt Titan replicates examined three nested documentation levels using Astra-6 and Sol-6.1: code and database; addition of the README; and addition of two scientific papers and eight equation-page images. The common instructions, specified parameters, source comments, and public examples remained available at every level. These were new replicates, not subsets of the original comparison, with five replicates per model and level.')
p('All thirty initial submissions passed the public suite and private suite A without repair. Astra-6 completed all five private-suite-B replicates at every level (165/165 states per level). Sol-6.1 completed 4/5, 3/5, and 4/5, with 159/165, 129/165, and 132/165 passing states. One README and one full-documentation submission failed all states; two others passed 27/33 and 30/33. Thus, additional documentation did not consistently improve recovery in this comparison. Astra-6 was already at complete recovery, and five replicates per setting provide limited resolution for the Sol-6.1 differences. These results do not establish that documentation is unnecessary or harmful, or whether the models used the papers.')
figure(3,'Private-suite-B results by documentation level for (A) Astra-6 and (B) Sol-6.1. Each tile reports passing states out of 33 for one replicate; the right-hand column gives complete replicates out of five. All initial submissions passed the public suite and private suite A, so initial and selected submissions coincide. Mean input usage at the three levels was '+ '; '.join(lab(m)+': '+', '.join(f'{next(r["mean_input_tokens"] for r in ir if r["model"]==m and r["level"]==l)/1000:.1f}' for l in levels)+' thousand tokens' for m in M[2:4])+'. Input includes cached context.')
page();p('S4. Initial-generation and repair resources',True)
p('Figure S4 and Table S1 describe the same 150 single-prompt replicates as the main comparison (30 per model). Response time is the wall-clock interval from sending a model request to receiving its complete response; it is not CPU time, evaluator time, elapsed workflow time, or monetary cost. Input includes cached tokens, not an additional category. All initial calls have recorded time and token usage. Only 89 of 101 Luna-5.6 repair calls have resource records; its repair totals are therefore lower bounds, with no imputation. Input per recorded repair call for the original four models was approximately 0.10–0.115 million tokens.')
p('The two Astra-6.2 repair calls followed an evaluator failure rather than a scientific failure and are omitted from the repair figure. Their recorded burden (12.68 min, 192,338 input tokens, and 31,404 output tokens) remains included in Table S1. All original scores and logs are retained in the study records.')
figure(4,'Resources for the 150 single-prompt replicates. (A–C) Mean response time, input tokens, and output tokens of initial submissions. (D–F) Recorded totals for public repair. Luna-5.6 totals are lower bounds because only 89/101 repair calls have resource records; all 28 Sol-5.6, four Astra-6, and seven Sol-6.1 calls are recorded. Astra-6.2 repair resources are omitted from the plot for the reason described in S4, but retained in Table S1. Input includes cached tokens. These quantities measure model interactions, not CPU use or financial cost.')
rows=[['LLM','Phase','Calls recorded / actual','Response time (h)','Input (million tokens)','Output (million tokens)']]
for m in M:
 for phase in ['Original','Repair']:
  r=next(r for r in resources if r['model']==m and r['phase']==phase);rows.append([lab(m),'Initial' if phase=='Original' else 'Repair',f'{r["records"]}/{r["expected"]}',f'{r["seconds"]/3600:.2f}',f'{r["input_tokens"]/1e6:.3f}',f'{r["output_tokens"]/1e6:.3f}'])
table(1,'Recorded single-prompt resources. Values are totals, not per-replicate means. Luna-5.6 repair totals exclude the twelve missing records; Astra-6.2 includes the two infrastructure-triggered calls.',rows,[.85,.6,.95,.9,1.5,1.5])
names={'runtime_exception':'Calculation stopped with an error','finite_numerical_mismatch':'Incorrect finite value','nonfinite_or_unconverged_unresolved':'Nonfinite result; convergence not established','compilation_loading':'Compilation/loading error','interface_output_completeness':'Incomplete output/interface','explicit_numerical_search_failure':'Solver did not converge'}
rows=[['LLM','Round','Entering','Accepted','Remaining failure types']]
for r in single['failure_by_repair']:
 rows.append([lab(r['model']),'Initial' if r['round']==0 else str(r['round']),r['submissions'],r['accepted'],'; '.join(f'{names[k]}: {v}' for k,v in r['modes'].items()) or 'None'])
rows.append(['Astra-6.2','Initial','30','30','None on scientific re-evaluation'])
table(2,'Public acceptance and remaining failures by repair round for the 150 single-prompt replicates. Accepted counts are newly accepted at that round, not cumulative totals. Failure types can overlap. The two Astra-6.2 infrastructure-triggered calls are retained in Table S1 but are not scientific failures. See S6 for examples and classification limitations.',rows,[.8,.5,.5,.55,3.45])
# Append Astra-6.2 condition-specific initial means from saved records.
lookup={r['run_id']:r for r in a62['records']}
for b in conditions:
 rr=[r for r in a62['resources'] if int(r['shot'])==0 and lookup[r['run_id']]['condition']==b]
 assert len(rr)==10
 detail.append(dict(model=M[4],basis=b,prompt='single',trials=10,timed=10,mean_minutes=np.mean([r['duration_seconds']/60 for r in rr]),mean_input_tokens=np.mean([r['input_tokens'] for r in rr])))
rows=[['LLM','Starting condition','Prompt','Response time (min)','Input (thousand tokens)']]
for m in M:
 for b,title in zip(conditions,cl):
  for prompt,pl in [('single','Single'),('staged','Four-stage')]:
   rr=[r for r in detail if r['model']==m and r['basis']==b and r['prompt']==prompt]
   if not rr:continue
   r=rr[0];rows.append([lab(m),title,pl,f'{r["mean_minutes"]:.2f}'+(' †' if r['timed']<10 else ''),f'{r["mean_input_tokens"]/1000:.1f}'])
table(3,'Mean resources of the initial submission by LLM, starting condition, and prompt (ten replicates per row). Four-stage values sum four calls. † Time is available for nine of ten replicates; other rows have ten time records. Token records cover all ten in every row. Astra-6.2 was evaluated only with the single prompt.',rows,[.85,1.25,1,1.5,1.7])
page();p('S5. VLE tolerance sensitivity',True)
p('Table S4 varies the numerical error bounds by factors of 0.5, 1, 2, and 5 using saved errors, without executing candidate codes again. Convergence and physical-consistency requirements remain unchanged. Complete-replicate counts do not change over this range. The original four-model comparison includes both prompts; it is labelled separately from the single-prompt Astra-6.2 extension. Coverage controls reused from the original comparison are not additional unique originals. Across the original 110 selected code-free submissions, no more than eight of 3,630 state classifications change; this is a state-level sensitivity statement, not an independent replicate count.')
tol=oldtables[2];tol[0]=['Experiment / condition','LLM','n','Complete at all bounds','States ×0.5','States ×1','States ×2','States ×5']
out=[tol[0]]
for row in tol[1:]:
 ex,m,condition,n,complete,*states=row;condition=condition.replace('all conditions/deliveries','all conditions, both prompts').replace('augmented tests','extended public suite').replace('original tests','original public suite').replace('full package','+ scientific papers');ex={'1':'Baseline','2':'Documentation','3':'Coverage','4':'Whole-source'}[ex];out.append([ex+': '+condition,m,n,complete]+states)
out+= [['Whole-source: Astra-6.2','Astra-6.2','10','10/10']+['330/330']*4,['Baseline: Astra-6.2, single prompt','Astra-6.2','30','30/30']+['990/990']*4]
table(4,'Sensitivity of selected-submission VLE outcomes to numerical bounds. Each state column uses the indicated multiplier. Complete outcomes are invariant. The baseline rows for the original four models pool the two prompts (60 per model), not the 30-per-model main comparison.',out,[1.45,.65,.25,.8,.7,.7,.7,.7])
page();p('S6. Public repair and private-suite failures',True)
p('The single-prompt failure summary covers 150 initial submissions and 142 actual repair calls (101 Luna-5.6, 28 Sol-5.6, four Astra-6, seven Sol-6.1, and two Astra-6.2). Failures are described as an output/interface problem, a calculation stopping with an error, a solver failing to converge, or an incorrect returned value. Where saved outputs are nonfinite but do not establish the cause, the classification remains unresolved rather than being assigned to solver nonconvergence. Several failure types can occur in one submission; counts of types therefore need not sum to the number of unsuccessful submissions.')
p('Table S2 reports the failure types by repair round. Luna-5.6 retained fourteen public failures after repair five: nine calculations stopping with an error, three nonfinite outcomes with cause unresolved, and two incorrect finite results. This distinction avoids interpreting an inability to execute a calculation as measured disagreement with the EoS.')
p('For Astra-6 and Sol-6.1, all four and seven initial public failures, respectively, concerned residual entropy. The saved values follow an ideal-gas reference at the same temperature and pressure rather than at the same temperature and density expected by the public suite. Subtracting R ln Z aligns the conventions; this distinguishes reference alignment from correction of the underlying EoS. Both models passed after one repair in every affected replicate.')
p('The six Sol-5.6 single-prompt replicates requiring a second repair were AS-F-S-SOL-R01, AS-F-S-SOL-R07, AS-G-S-SOL-R02, AS-G-S-SOL-R03, AS-G-S-SOL-R05, and AS-G-S-SOL-R10. Compilation and runtime barriers were cleared after the first repair; these six retained the entropy-reference mismatch and passed after the second. The three initial compilation/loading failures also produced incomplete outputs as a downstream consequence.')
p('Two publicly accepted Luna-5.6 submissions failed private suite A. LT-T-S-LUNA-R04 (Titan-based, selected initial submission) passed fugacity, state, and caloric comparisons but failed all 24 fixed-density pressure comparisons because the pressure function had an incompatible argument signature. LT-F-S-LUNA-R09 (code-free, selected after repair four) passed state, pressure, and caloric comparisons but failed all 40 fugacity comparisons. These are distinct from its public-suite failures: one exposes an interface not exercised publicly, and the other disagreement in withheld fugacity calculations. They reduce combined public and private-suite-A acceptance from 16/30 to 14/30. Private results did not inform repair or selection.')
p('S7. Whole-source capability declarations',True)
p('The whole-source comparison includes ten Titan-based single-prompt replicates for each of Astra-6, Sol-6.1, and Astra-6.2. The Astra-6.2 extension was generated on 3 December 2026 using the existing whole-source instructions, input files, public suite, and private criteria; all ten initial submissions passed without repair and completed all 330 VLE states. The corresponding Astra-6 and Sol-6.1 selected submissions completed 7/10 and 6/10 VLE replicates. All thirty selected whole-source submissions reproduced the native Fortran reference in 42/42 additional-property comparisons, whereas 18/42 agreed with the independent reference under its declared ideal-gas heat-capacity conventions.')
p('Table S5 records the models’ own capability declarations. “Implemented” denotes declared preservation and “changed” denotes a declared modification; neither status independently certifies correctness. Numerical checks cover only the listed properties and states. The solid-phase routines, full database, association terms, and mixture acoustics are not certified by this inventory. Faithful reproduction of the Titan ideal-gas heat-capacity behavior is distinct from agreement with an independent convention, as discussed in the main manuscript.')
caps=[]
for f in (R/'experiment_master/low_touch_oneshot/revision_20260916/astra62_whole_20261203/submissions/shot0').glob('*/capabilities.toml'):caps.append(tomllib.loads(f.read_text(encoding='utf-8-sig'))['capabilities'])
assert len(caps)==10
rows=[['Titan routine','Astra-6','Sol-6.1','Astra-6.2','Numerical coverage']]
rawcap={}
for row in oldtables[1][1:]:
 name,a,b,coverage=row;counter=collections.Counter()
 for cap in caps:
  matches=[x for x in cap if x['source_routine']==name]
  if not matches:matches=[x for x in cap if name.lower() in x['source_routine'].lower() and '/' not in x['source_routine']]
  counter.update([matches[0]['status'] if len(matches)==1 else 'not separately declared'])
 rawcap[name]=dict(counter)
 expand=lambda v:v.replace(' I',' implemented').replace(' C',' changed').replace(' U',' unsupported')
 rows.append([name,expand(a),expand(b),', '.join(f'{v} {k}' for k,v in counter.items()),coverage])
table(5,'Capability declarations of the thirty selected whole-source submissions (ten per model). Counts describe declared status, not a numerical pass rate. “Not separately declared” means that no unique routine-level entry could be matched; it is not treated as unsupported.',rows,[1.5,1.15,1.15,1.15,1.35])
(O/'capability_counts.json').write_text(json.dumps(rawcap,indent=2))
dest=O/'PCSAFT_JCIM_SI_9Dec2026_updated_purple.docx';d.save(dest)
(O/'figure_table_crosswalk.txt').write_text('Old figure S2 -> S1\nOld figure S5 -> S2\nOld figure S3 -> S3\nOld figure S1 -> S4\nOld figure S4 -> Table S3\nTable S1: resource summary\nOld Table S8 -> Table S2: single-prompt failures by repair\nTable S3: initial resources by condition and prompt\nOld tolerance Tables S3/S6/S13 -> S4\nOld capability Table S2 -> S5\nDetailed failure examples -> S6 prose\nPer-replicate outcome tables and standalone Astra-6.2 sections removed; original evidence retained.\nMain manuscript cross-references must follow this mapping.\n')
print(dest);print('tables',len(d.tables),'figures',len(d.inline_shapes));print('Astra62 resources',[r for r in detail if r['model']==M[4]]);print('caps',rawcap)
