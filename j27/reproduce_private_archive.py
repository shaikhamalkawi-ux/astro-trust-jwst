"""Reproduce in a fresh temporary directory; input archives are preserved."""
from pathlib import Path
from zipfile import ZipFile
import tempfile,subprocess,sys,shutil,hashlib,json
P=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for ln in (P/'SHA256SUMS.txt').read_text().splitlines():
 h,n=ln.split(maxsplit=1);assert sha(P/n)==h,n
with tempfile.TemporaryDirectory(prefix='anas_replay_') as temp:
 w=Path(temp)
 with ZipFile(P/'91ANAS_J26_ExactOuterRegion_Numerical_Evidence_PRIVATE.zip') as z:assert z.testzip() is None;z.extractall(w)
 with ZipFile(w/'91ANAS_J25_Numerical_Evidence_PRIVATE.zip') as z:assert z.testzip() is None;z.extractall(w/'j25')
 with ZipFile(P/'HISTORICAL_REVEAL_SELECTED.zip') as z:assert z.testzip() is None;z.extractall(w/'historical_reveal')
 for n,h in json.loads((P/'SOURCE_PROVENANCE.json').read_text())['selected_member_sha256'].items():assert sha(w/'historical_reveal'/n)==h
 (w/'j27').mkdir()
 for p in (P/'j27').glob('*.py'):shutil.copyfile(p,w/'j27'/p.name)
 for args in [('extract_inputs.py','91ANAS_J25_Numerical_Evidence_PRIVATE.zip','recovered.json'),('solve_outer_regions.py','recovered.json','replayed'),('verify_outer_regions.py','recovered.json','replayed'),('test_small_boxes.py',),('j27/run_reveal_audit.py',),('j27/verify_reveal_audit.py',),('j27/audit_fourth_natural.py',),('j27/audit_guards.py',)]:subprocess.run([sys.executable,'-B',*args],cwd=w,check=True,stdout=subprocess.DEVNULL)
 assert (w/'recovered.json').read_bytes()==(w/'CASE_INPUTS.json').read_bytes()
 for n in ['CERTIFICATES.json','OUTER_REGIONS.csv','SUMMARY.json','VERIFIER_QA.json']:assert (w/'replayed'/n).read_bytes()==(w/'results'/n).read_bytes()
 checked=0
 for f in (P/'j27').iterdir():
  if f.suffix=='.py':continue
  g=w/'j27'/f.name
  if f.name in ['REVEAL_SUMMARY.json','FOURTH_NATURAL_QA.json']:
   a,b=json.loads(f.read_text()),json.loads(g.read_text())
   if 'checks' in a:a['checks'].pop('runtime_seconds',None);b['checks'].pop('runtime_seconds',None)
   else:a.pop('runtime_seconds',None);b.pop('runtime_seconds',None)
   assert a==b,f.name
  else:assert f.read_bytes()==g.read_bytes(),f.name
  checked+=1
 print('PASS: prior exact inputs and 4 outputs,',checked,'new artifacts; wall-clock times excluded.')
