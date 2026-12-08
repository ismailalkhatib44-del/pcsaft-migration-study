"""Screen and export reviewer copies. Never execute or alter candidate originals."""
from pathlib import Path
from collections import Counter,defaultdict
import json,csv,re,hashlib,time
R=Path(__file__).resolve().parents[2];O=Path(__file__).parent
Q=R/'outputs/pcsaft_repository_staging_20261104/local_review_only'
G=R/'outputs/pcsaft_repository_staging_20261104/handoff_20261104/github_staging'
D=G/'reviewer_artifacts/20261209';D.mkdir(parents=True,exist_ok=True)
read=lambda p:json.loads(p.read_text(encoding='utf-8-sig'))
sha=lambda b:hashlib.sha256(b).hexdigest()
def dump(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((json.dumps(x,indent=2,ensure_ascii=False)+'\n').encode())
def words(s):return re.findall(r'[a-z0-9_]+',s.lower())
def windows(s,n=18):
 a=words(s);return zip(*(a[i:] for i in range(n)))
def rel(p):return p.relative_to(R).as_posix()
# Compare against all source, documentation, database and paper text supplied in
# the three archived material representations. These inputs themselves are not exported.
legacy=set();exact=set();corpus=[]
for p in sorted((R/'experiment_master/low_touch_oneshot/tool_free_packets').glob('*.materials.md')):
 for name,body in re.findall(r'^===== BEGIN ASSIGNED FILE: (.*?) =====\r?\n(.*?)^===== END ASSIGNED FILE:',p.read_text(encoding='utf-8-sig'),re.M|re.S):
  if not re.search(r'/bundles/frozen/[^/]+/[^/]+/(?:source|docs|papers|DATABASE_PCSAFT)/|/papers/',name,re.I):continue
  legacy.update(windows(body));exact.add(sha(body.strip().encode()));f=R/name
  if f.is_file():exact.add(sha(f.read_bytes()))
  corpus.append({'component':name,'text_sha256':sha(body.encode())})
assert corpus and legacy
secret=re.compile(r'-----BEGIN (?:[A-Z ]+ )?PRIVATE KEY-----.*?-----END (?:[A-Z ]+ )?PRIVATE KEY-----|\b(?:sk-(?:proj-)?[A-Za-z0-9_-]{20,}|gh[pousr]_[A-Za-z0-9]{20,}|AKIA[A-Z0-9]{16})\b|(?i:Bearer)\s+[A-Za-z0-9._~+/-]{16,}=*',re.S)
assignment=re.compile(r'(?i)((?:api[_-]?key|access[_-]?token|client[_-]?secret|password)\s*[:=]\s*[\"\']?)([A-Za-z0-9_./+\-=]{12,})')
personal=re.compile(r'(?i)(?:[a-z]:[\\/]+users[\\/]|/(?:home|Users)/)[^\s/\\\"\'<>:;]+')
email=re.compile(r'(?i)\b[\w.+-]+@[\w.-]+\.[a-z]{2,}\b')
privateip=re.compile(r'\b(?:10\.\d{1,3}|192\.168|172\.(?:1[6-9]|2\d|3[01]))\.\d{1,3}\.\d{1,3}\b')
allowed={'.jl','.md','.txt','.toml','.json','.csv','.tsv','.data','.dat','.log','.placeholder'}
cache={}
def screen(b,suffix):
 key=(sha(b),suffix)
 if key in cache:return cache[key]
 why=[]
 if suffix.lower() not in allowed:why.append('unreviewed_file_type')
 try:s=b.decode('utf-8-sig')
 except UnicodeDecodeError:s='';why.append('non_utf8')
 if '\x00' in s:why.append('binary_content')
 if sha(b) in exact or (s and sha(s.strip().encode()) in exact):why.append('exact_supplied_third_party_component')
 elif s and any(w in legacy for w in windows(s)):why.append('supplied_third_party_text_overlap_18_tokens')
 if '===== BEGIN ASSIGNED FILE:' in s or 'data:image/' in s:why.append('embedded_input_or_image_payload')
 if re.search(r'(?im)^\s*(?:subroutine\s+|program\s+\w+|end\s+subroutine)',s):why.append('embedded_fortran_source')
 cache[key]=(s,why);return s,why
def redact(s):
 counts={}
 for key,pattern,replacement in [('credentials',secret,'[REDACTED_CREDENTIAL]'),('credential_assignments',assignment,r'\1[REDACTED_CREDENTIAL]'),('personal_paths',personal,'<USER_HOME>'),('email_addresses',email,'<EMAIL_REDACTED>'),('private_ip_addresses',privateip,'<PRIVATE_IP>')]:
  s,n=pattern.subn(replacement,s)
  if n:counts[key]=n
 return s,counts
versions=read(Q/'repair_version_index.json')['versions'];assert len(versions)==816
v=[]
for x in versions:
 assert x['status']=='one_content_version';c=x['candidates'][0]
 v.append({'run_id':x['run_id'],'shot':x['shot'],'selected':x['selected'],'project':c['path'],'files':c['files']})
extra_roots=[]
for campaign_name in ['astra62_whole_20261203','astra62_targeted_20261204']:
 base=R/'experiment_master/low_touch_oneshot/revision_20260916'/campaign_name;extra_roots.append(base)
 rows=list(csv.DictReader((base/'selected_final_registry.csv').open(encoding='utf-8-sig')))
 for row in rows:
  last=int(row['selected_shot'])
  for shot in range(last+1):
   p=base/f'submissions/shot{shot}'/row['run_id'];assert p.is_dir(),p
   files={f.relative_to(p).as_posix():sha(f.read_bytes()) for f in p.rglob('*') if f.is_file() and f.name!='artifact_manifest.sha256.csv'}
   v.append({'run_id':row['run_id'],'shot':shot,'selected':shot==last,'project':rel(p),'files':files})
assert len(v)==858 and len({x['run_id'] for x in v})==480
projects=[];file_records=[];decisions=Counter();code_counts=Counter()
for at,x in enumerate(v):
 included=withheld=0;modified=0
 for name,h in x['files'].items():
  src=R/x['project']/name;assert src.resolve().is_relative_to((R/x['project']).resolve())
  b=src.read_bytes();assert sha(b)==h,src
  s,why=screen(b,src.suffix);red,redactions=redact(s)
  # No generated Julia is silently edited. A privacy flag in source code is held.
  if src.suffix=='.jl' and redactions:why=why+['privacy_content_in_julia_source']
  if src.name.lower().startswith(('license','copying')) and redactions:why=why+['attribution_requires_manual_review']
  out=D/'projects'/x['run_id']/f'shot{x["shot"]}'/name
  row={'run_id':x['run_id'],'shot':x['shot'],'file':name,'source':rel(src),'source_sha256':h,'source_bytes':len(b)}
  if why:
   row.update(status='withheld',reasons=why);withheld+=1
  else:
   exported=red.encode('utf-8') if redactions else b
   out.parent.mkdir(parents=True,exist_ok=True);out.write_bytes(exported)
   row.update(status='redacted' if redactions else 'verbatim',export=out.relative_to(D).as_posix(),export_sha256=sha(exported),export_bytes=len(exported),redactions=redactions)
   included+=1;modified+=bool(redactions)
  decisions[row['status']]+=1
  if src.suffix=='.jl':code_counts[row['status']]+=1
  file_records.append(row)
 projects.append({'run_id':x['run_id'],'shot':x['shot'],'selected':x['selected'],'archive_project':x['project'],'included_files':included,'withheld_files':withheld,'redacted_files':modified,'status':'partial_review_copy' if withheld else 'complete_review_copy'})
 if at%100==0:print('Projects screened',at+1,'/',len(v),flush=True)
# Existing discovery index + extension evaluator directories. Keep archive path
# namespaces so multiple evaluations of the same saved submission are not conflated.
locations=read(Q/'artifact_locations.json')['locations'];logdirs=defaultdict(set)
for rid,entries in locations.items():
 for e in entries:
  if e['kind']=='evaluator_log':logdirs[rid].add(R/e['path'])
for base in extra_roots:
 ids={x['run_id'] for x in v if x['project'].startswith(rel(base))}
 for p in (base/'evaluation').glob('*/*'):
  if p.is_dir() and p.name in ids:logdirs[p.name].add(p)
 if (base/'audit_20261204').is_dir():
  for p in (base/'audit_20261204').glob('shot*/*'):
   if p.is_dir() and p.name in ids:logdirs[p.name].add(p)
seen=set();logs=[];logstats=Counter()
for ri,(rid,parents) in enumerate(sorted(logdirs.items())):
 for parent in sorted(parents):
  if not parent.is_dir():continue
  for p in sorted(parent.rglob('*')):
   if not p.is_file() or any(z in ['.git','__pycache__'] or z.startswith('active_pcsaft_') for z in p.parts):continue
   # Raw response/event/request payloads can reproduce entire supplied inputs.
   # They are not repair logs and are outside this screened export.
   name=p.name.lower()
   islog=name.endswith(('.stdout.txt','.stderr.txt','.log','.log.txt')) or name in ['stderr.txt','stdout.txt','public_failure_report.md','public_failure_report.txt','public_outcome.json','public_score_summary.json','public_score_details.csv','repair_generation_outcome.json','generation_outcome.json']
   if not islog:continue
   source=rel(p)
   if source in seen:continue
   seen.add(source);b=p.read_bytes();s,why=screen(b,p.suffix);red,redactions=redact(s)
   row={'run_id':rid,'source':source,'source_sha256':sha(b),'source_bytes':len(b)}
   if why:row.update(status='withheld',reasons=why)
   else:
    # Redaction never changes numerical output, failure classifications, or selection.
    out=D/'logs'/source;out.parent.mkdir(parents=True,exist_ok=True);exported=red.encode() if redactions else b;out.write_bytes(exported)
    row.update(status='redacted' if redactions else 'verbatim',export=out.relative_to(D).as_posix(),export_sha256=sha(exported),export_bytes=len(exported),redactions=redactions)
   logstats[row['status']]+=1;logs.append(row)
 if ri%100==0:print('Replicate log sets screened',ri+1,'/',len(logdirs),flush=True)
withheld=[x for x in file_records+logs if x['status']=='withheld']
summary={'unique_replicates':480,'project_versions':858,'initial_versions':480,'repair_versions':378,'project_file_decisions':dict(decisions),'julia_file_decisions':dict(code_counts),'complete_project_versions':sum(x['status']=='complete_review_copy' for x in projects),'partial_project_versions':sum(x['status']=='partial_review_copy' for x in projects),'replicates_with_projects':len({x['run_id'] for x in projects if x['included_files']}),'log_file_decisions':dict(logstats),'replicates_with_logs':len({x['run_id'] for x in logs if x['status']!='withheld'}),'withheld_files':len(withheld),'corpus_components':len(corpus),'corpus_unique_components':len({x['component'] for x in corpus}),'matching_rule':'Exact supplied-component hashes and shared 18-token sequences; conservative file-level hold, no expression- or equation-equivalence claim','third_party_clearance':'Automated screening against archived supplied text is not legal clearance or proof of global originality. Flagged files remain withheld.','new_model_calls':0,'candidate_executions':0,'originals_modified':False,'repository_visibility_change':False}
dump(D/'PROJECT_INDEX.json',projects);dump(D/'PROJECT_FILES.json',file_records);dump(D/'LOG_INDEX.json',logs);dump(D/'WITHHELD_FILES.json',withheld);dump(D/'SCREENING_SUMMARY.json',summary);dump(D/'SCREENING_CORPUS.json',corpus)
(D/'README.md').write_bytes(('''# Generated projects and repair/evaluator records

This is a screened reviewer export for the 480 unique migration replicates. It includes 858 saved project versions: 480 initial submissions and 378 repairs. Selected submissions are identified in PROJECT_INDEX.json without counting them as new versions. The two actual infrastructure-triggered Astra-6.2 repairs are retained.

## Inspecting a replicate

`projects/<run_id>/shot0/` is the generated initial project; `shot1/` and subsequent folders are its saved public-feedback repairs. Consult PROJECT_INDEX.json for selection and completeness. LOG_INDEX.json maps each evaluator or repair log to the replicate and original archive namespace. A selected private evaluation is not a repair report and was never fed to the model. Multiple archived evaluations are retained as separate records, not new replicates.

## What changed in the review copies

Unflagged files are byte-identical to the originals. Logs or non-Julia metadata containing personal filesystem paths, email addresses, private IP addresses, or credential patterns are redacted and marked individually. No generated Julia source is edited: a source file with a privacy flag is withheld. Scientific values, scores, convergence outcomes, errors, and submission selection are not corrected. No code was run for this export.

Files matching supplied legacy components or 18-token sequences from archived source, documentation, databases, or paper text are withheld in full. This conservative rule can also withhold factual parameter tables. Such projects are explicitly labelled partial review copies and may require privately obtained inputs before execution; no substitute data or stubs were generated. WITHHELD_FILES.json records the reason and original checksum for every omission. No withheld content is copied into this repository. Raw model request/response streams and events are not included because they can reproduce supplied third-party inputs.

## Provenance and limits

PROJECT_FILES.json and LOG_INDEX.json record original and exported hashes and redaction categories. Original files, scores, and logs are preserved unchanged locally. SCREENING_SUMMARY.json reports exact denominators. The screening compares against the archived supplied material, not every possible external source, and does not establish legal clearance or prove originality. These research artifacts carry no new blanket software licence and are not production-certified. The repository remains private for author/reviewer inspection; making it public is a separate author decision.
''').encode())
# Independent post-export scan and byte/hash check, including metadata.
for row in file_records+logs:
 if row['status']=='withheld':continue
 p=D/row['export'];b=p.read_bytes();assert sha(b)==row['export_sha256']
 s=b.decode('utf-8-sig');assert not secret.search(s) and not assignment.search(s) and not personal.search(s) and not email.search(s) and not privateip.search(s),p
 if row['status']=='verbatim':assert row['source_sha256']==row['export_sha256']
dump(O/'local_summary.json',summary)
print(json.dumps(summary,indent=2),flush=True)
