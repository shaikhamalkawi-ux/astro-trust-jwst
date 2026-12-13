"""Verify nine deposited arrays and replay the independent RATE checker on scratch ledgers."""
import argparse, hashlib, json, shutil, sys
from pathlib import Path
R=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument("rates",type=Path);p.add_argument("output",type=Path);p.add_argument("--hash-only",action="store_true");a=p.parse_args()
records=json.loads((R/"RATE_PROVENANCE.json").read_text())["records"]
assert len(records)==9
by={}
for row in records:
 f=a.rates/row["deposit_filename"]
 with f.open("rb") as stream: digest=hashlib.file_digest(stream,"sha256").hexdigest()
 if f.stat().st_size!=row["bytes"] or digest!=row["sha256"]:raise ValueError("RATE integrity failure: "+f.name)
 by.setdefault(row["slot"],{})[row["branch"]]=f
print("9/9 RATE byte hashes verified")
if not a.hash_only:
 sys.path.insert(0,str(R/"transfer"));from verify_transfer import run
 a.output.mkdir(parents=True,exist_ok=False)
 for slot,files in by.items():
  dst=a.output/slot;shutil.copytree(R/"transfer"/"ledgers"/slot,dst)
  result=run([files[b] for b in ("OFF","MEDIAN","AUTOPARAM")],dst)
  expected=json.loads((R/"transfer"/"ledgers"/slot/"INDEPENDENT_QA.json").read_text())
  if result!=expected:raise ValueError("RATE verification mismatch: "+slot)
  print(slot, result["states"])
 print("PASS: three stored-RATE verifier reports reproduced")
