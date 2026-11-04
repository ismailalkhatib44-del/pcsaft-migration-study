#!/usr/bin/env python3
"""Aggregate frozen invalid-input controls."""

import argparse,csv,json
from pathlib import Path

parser=argparse.ArgumentParser();parser.add_argument("--candidate",type=Path,required=True);parser.add_argument("--output",type=Path,required=True)
args=parser.parse_args()
with args.candidate.open(newline="",encoding="utf-8-sig") as handle: rows=list(csv.DictReader(handle))
expected={f"ROB-{i:02d}" for i in range(1,7)};found={r.get("case_id","") for r in rows}
passing=[r for r in rows if r.get("acceptable","").lower()=="true"]
summary={"expected_case_count":6,"candidate_case_count":len(rows),"missing_case_ids":sorted(expected-found),
         "extra_case_ids":sorted(found-expected),"cases_passed":len(passing),"robustness_suite_pass":found==expected and len(passing)==6}
args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
print(json.dumps(summary,indent=2))
