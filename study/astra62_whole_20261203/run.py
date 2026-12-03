"""Ten pre-registered Astra-6.2 whole-source replicates; reuse frozen evaluators."""
import csv,hashlib,importlib.util,json,msvcrt,os,subprocess,sys,tempfile,traceback
from datetime import datetime,timezone
from pathlib import Path
O=Path(__file__).resolve().parent;R=O.parents[3];S=O.parents[1]
BASE=O.parent/'titan_whole_migration_20261010'
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def dump(p,obj):
 p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8');tmp.replace(p)
def mod(name,p):
 spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
L=mod('astra62_legacy_launch',BASE/'launch.py')
def verify():
 for rec in json.loads((O/'input_freeze.json').read_text())['files']:
  p=R/rec['path'];assert p.is_file() and sha(p)==rec['sha256'],str(p)
def generation():
 g=L.generation();g.REGISTRY=O/'run_registry.csv';g.GENERATION_ROOT=O/'evaluation/generation';g.FROZEN_ROOT=O/'submissions/shot0'
 return g
def runner():
 c=L.runner();c.ROOT=O;c.generation_module=generation
 return c
def extra(artifact,out):
 real=subprocess.run
 def amended(cmd,**kw):
  if isinstance(cmd,list) and str(BASE/'extra_adapter.jl') in cmd:
   cmd=['--compile=yes' if x=='--compile=min' else x for x in cmd]
   kw['env']={**kw.get('env',os.environ),'JULIA_DEPOT_PATH':str(O/'runtime_depot')}
  return real(cmd,**kw)
 subprocess.run=amended
 try:L.extra(artifact,out)
 finally:subprocess.run=real
def preflight():
 verify();assert not (O/'preflight').exists(),'Preserve previous preflight; audit before any new attempt'
 out=O/'preflight';out.mkdir()
 extra(BASE/'preflight/empty',out/'extra_missing')
 extra(BASE/'preflight/positive',out/'extra_positive')
 assert json.loads((out/'extra_missing/score_summary.json').read_text())['returned_fields']==0
 assert json.loads((out/'extra_positive/score_summary.json').read_text())['native_pass']==42
 ev=mod('astra62_public_control',S/'balanced_replication_20260901/protocol/run_public_originals.py')
 ev.FROZEN=S/'unified_nshot_10rep_20260903/submissions/selected_final';ev.OUTPUT_ROOT=out/'public_control'
 rid='LT-T-S-SOL-R01';ev.evaluate(dict(run_id=rid,execution_order=0,artifact_manifest_sha256=sha(ev.FROZEN/rid/'artifact_manifest.sha256.csv')))
 assert json.loads((ev.OUTPUT_ROOT/rid/'public_outcome.json').read_text())['public_full_pass']
 g=generation();active=Path(tempfile.mkdtemp(prefix='pcsaft_astra62_access_'))
 row=dict(model_alias='gpt-6.2-astra',reasoning_effort='high')
 rc,seconds=g.invoke(g.codex_base(row)+['-s','read-only','-C',str(active),'-o',str(out/'response.txt'),'--ephemeral','-'],'Reply READY only. Do not use tools.',active,out/'events.jsonl',out/'stderr.txt',180)
 assert rc==0 and (out/'response.txt').read_text().strip()=='READY','Model-access preflight failed; preserve output and audit'
 events=g.parse_events([out/'events.jsonl']);assert not events['tool_attempts']
 dump(out/'PASSED.json',dict(completed_utc=now(),public_control=True,extra_controls=2,model_access=True,model='gpt-6.2-astra',seconds=seconds,events=events,scientific_replicates=0))
 print('Preflight passed',flush=True)
def run():
 verify();assert (O/'preflight/PASSED.json').exists();assert not (O/'campaign_failure.json').exists(),'Audit required'
 lock=(O/'campaign.lock').open('a+b');lock.seek(0)
 if not lock.read(1):lock.write(b'0');lock.flush()
 lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
 try:
  dump(O/'supervisor.json',dict(pid=os.getpid(),started_utc=now(),model='gpt-6.2-astra',total_registered=10))
  c=runner();assert len(c.rows())==10;sys.argv=[str(__file__)];c.main()
  selected=list(csv.DictReader((O/'selected_final_registry.csv').open()));assert len(selected)==10
  priv=mod('astra62_original_private',S/'unified_nshot_10rep_20260903/protocol/run_selected_final_private.py');priv.OUTPUT_ROOT=O/'evaluation/private_original'
  for i,row in enumerate(selected):
   rid=row['run_id'];dump(O/'progress.json',dict(status='running_original_and_extra_private',completed=i,total=10,run_id=rid,updated_utc=now()))
   original={**row,'selected_shot':'0','selected_frozen_path':c.artifact(0,rid).relative_to(R).as_posix(),'selected_manifest_sha256':sha(c.artifact(0,rid)/'artifact_manifest.sha256.csv')}
   priv.evaluate(original)
   saved=c.ROOT
   try:c.ROOT=O/'original_phase_namespace';c.phase(original)
   finally:c.ROOT=saved
   for view,artifact in [('original',c.artifact(0,rid)),('selected',R/row['selected_frozen_path'])]:extra(artifact,O/('evaluation/extra_'+view)/rid)
   print('All evaluations complete: '+rid,flush=True)
  verify();dump(O/'progress.json',dict(status='complete',total=10,public_selected=10,private_original=10,private_selected=10,extra_original=10,extra_selected=10,updated_utc=now()))
  dump(O/'evaluation_complete.json',dict(completed_utc=now(),replicates=10,frozen_inputs_verified=True,private_feedback_to_models=False))
 except BaseException as e:
  dump(O/'campaign_failure.json',dict(error=str(e),traceback=traceback.format_exc(),utc=now()));dump(O/'progress.json',dict(status='blocked_for_audit',error=str(e),updated_utc=now()));raise
 finally:lock.close()
if __name__=='__main__':
 action=sys.argv[1]
 if action=='verify':verify();print('Verified frozen inputs; no model calls')
 elif action=='preflight':preflight()
 elif action=='run':run()
 else:raise ValueError(action)
