"""Frozen numerical scoring; capability discovery and parity are distinct from correctness."""
import csv,json,sys,math
from pathlib import Path
def score(candidate,reference):
    rr=json.loads(Path(reference).read_text())
    rows=list(csv.DictReader(Path(candidate).open(encoding='utf-8-sig')))
    by={}
    for r in rows:
        k=(r['case_id'],r['field']);assert k not in by,'duplicate candidate field';by[k]=r
    details=[]
    for r in rr:
        c=by.get((r['case_id'],r['field']),{})
        try:v=float(c.get('value',''));finite=math.isfinite(v)
        except ValueError:v=None;finite=False
        conv=c.get('converged','').lower()=='true'
        error=c.get('error','')
        category='returned' if finite and conv else 'omitted' if 'omitted:' in error else 'interface' if not c or 'interface:' in error else 'runtime' if error else 'nonconvergence'
        def matches(k):return finite and conv and abs(v-r[k])<=r['atol']+r['rtol']*abs(r[k]) if r.get(k) is not None else None
        native=matches('native');independent=matches('independent')
        details.append(dict(**r,candidate=v,converged=conv,native_pass=native,independent_pass=independent,manifestation=category,error=error))
    out=dict(fields_total=len(details),returned_fields=sum(d['candidate'] is not None and d['converged'] for d in details),native_pass=sum(d['native_pass'] is True for d in details),native_total=sum(d['native'] is not None for d in details),independent_pass=sum(d['independent_pass'] is True for d in details),independent_total=sum(d['independent'] is not None for d in details),details=details)
    return out
if __name__=='__main__':
    Path(sys.argv[3]).write_text(json.dumps(score(sys.argv[1],sys.argv[2]),indent=2))
