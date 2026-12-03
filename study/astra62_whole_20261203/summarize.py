"""Summarize completed immutable evaluations; never generate or rescore candidates."""
from pathlib import Path
import csv,json,hashlib,collections,math
O=Path(__file__).resolve().parent;R=O.parents[3]
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert (O/'evaluation_complete.json').exists(),'No analysis before all registered evaluations complete'
rows=list(csv.DictReader((O/'selected_final_registry.csv').open()));assert len(rows)==10
records=[];sources={};versions=[];sensitivity=[]
def tracked(p):sources[p.relative_to(R).as_posix()]=sha(p);return read(p)
for r in rows:
 rid=r['run_id'];shot=int(r['selected_shot']);record=dict(run_id=rid,model='Astra 6.2',selected_shot=shot)
 for view,k in [('original',0),('selected',shot)]:
  public=tracked(O/f'evaluation/public_shot{k}'/rid/'public_outcome.json')
  priv=tracked(O/f'evaluation/private_{view}'/rid/'aggregate_summary.json')
  phasebase=(O/'original_phase_namespace/evaluation/phase_selected' if view=='original' else O/'evaluation/phase_selected')/rid
  phase=tracked(phasebase/'score_summary.json');extra=tracked(O/f'evaluation/extra_{view}'/rid/'score_summary.json')
  points=list(csv.DictReader((phasebase/'point_scores.csv').open()));assert len(points)==33
  states=list(csv.DictReader((phasebase/'candidate_phase.csv').open()))
  errors={x['case_id']:x.get('error','') for x in states}
  failed=[dict(**p,error=errors.get(p['case_id'],'')) for p in points if p['point_pass']!='True']
  if view=='selected':
   detail_path=phasebase/'score_details.csv';details=list(csv.DictReader(detail_path.open()));sources[detail_path.relative_to(R).as_posix()]=sha(detail_path)
   grouped=collections.defaultdict(list)
   for d in details:grouped[d['case_id']].append(d)
   baseline={p['case_id']:p['point_pass']=='True' for p in points}
   for scale in [.5,1,2,5]:
    flags={}
    for p in points:
     ds=grouped[p['case_id']];assert len(ds)==5
     def ok(d):
      try:return math.isfinite(float(d['absolute_error'])) and float(d['absolute_error'])<=scale*float(d['allowed_error'])
      except (ValueError,TypeError):return False
     flags[p['case_id']]=p['converged']=='True' and p['physically_consistent']=='True' and all(ok(d) for d in ds)
    if scale==1:assert flags==baseline
    sensitivity.append(dict(run_id=rid,multiplier=scale,passing_states=sum(flags.values()),complete=all(flags.values()),changed_states=sum(flags[k]!=baseline[k] for k in baseline)))
  record[view]=dict(public=public['public_full_pass'],core=priv['private_core_pass'],joint_core=public['public_full_pass'] and priv['private_core_pass'],public_caloric=public['public_caloric_pass'],complete_vle=phase['complete_suite_pass'],joint_vle=public['public_full_pass'] and phase['complete_suite_pass'],passing_points=phase['passing_points'],expected_points=33,extra_returned=extra['returned_fields'],extra_native=extra['native_pass'],extra_independent=extra['independent_pass'],extra_expected=42,failed_states=failed)
 for k in range(shot+1):
  d=O/f'submissions/shot{k}'/rid
  with (d/'artifact_manifest.sha256.csv').open(encoding='utf-8-sig') as stream:
   for f in csv.DictReader(stream):
    assert sha(d/f['relative_path']).upper()==f['sha256'].upper(),f'Artifact changed after freezing: {rid} shot {k} {f["relative_path"]}'
  files={p.relative_to(d).as_posix():sha(p) for p in d.rglob('*') if p.is_file()}
  versions.append(dict(run_id=rid,shot=k,selected=k==shot,files=files))
 records.append(record)
totals={}
for view in ['original','selected']:
 totals[view]={key:sum(r[view][key] for r in records) for key in ['public','core','joint_core','public_caloric','complete_vle','joint_vle','passing_points','extra_returned','extra_native','extra_independent']}
 totals[view].update(replicates=10,expected_points=330,extra_expected=420)
resources=[]
for r in rows:
 rid=r['run_id']
 for k in range(int(r['selected_shot'])+1):
  directory=O/('evaluation/generation' if k==0 else f'evaluation/repair{k}_generation')/rid
  p=directory/('generation_summary.json' if k==0 else 'repair_generation_outcome.json')
  if p.exists():
   data=tracked(p);dur=sum(data['turn_durations_seconds']) if k==0 else data['duration_seconds'];usage=data['event_summary']['usage']
   resources.append(dict(run_id=rid,shot=k,duration_seconds=dur,**usage))
  else:resources.append(dict(run_id=rid,shot=k,telemetry_missing=True))
assert len(resources)==len(versions)
sens_summary=[dict(multiplier=k,n=10,complete=sum(r['complete'] for r in sensitivity if r['multiplier']==k),passing_states=sum(r['passing_states'] for r in sensitivity if r['multiplier']==k),changed_states=sum(r['changed_states'] for r in sensitivity if r['multiplier']==k)) for k in [.5,1,2,5]]
report=dict(model='gpt-6.2-astra',replicates=10,reasoning_effort='high',maximum_public_repairs=5,total_repair_rounds=sum(int(r['selected_shot']) for r in rows),totals=totals,records=records,resources=resources,tolerance_sensitivity=sens_summary,source_hashes=sources,primary_scores_changed=False,additional_candidate_executions_for_sensitivity=0,historical_scores_changed=False,private_feedback_to_models=False,study_unique_originals=450,study_experiment_observations=480,interpretation='Separate temporal whole-source extension; no targeted Astra-6.2 controls')
(O/'analysis').mkdir(exist_ok=True)
(O/'analysis/summary.json').write_text(json.dumps(report,indent=2)+'\n')
(O/'analysis/project_version_manifest.json').write_text(json.dumps(versions,indent=2)+'\n')
(O/'analysis/tolerance_sensitivity.json').write_text(json.dumps(sensitivity,indent=2)+'\n')
print(json.dumps(dict(totals=totals,total_repairs=report['total_repair_rounds'],resource_records=len(resources)),indent=2))
