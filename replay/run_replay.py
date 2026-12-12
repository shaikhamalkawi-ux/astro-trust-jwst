#!/usr/bin/env python3
"""Replay locked P4 and J16–J19 ledger-level results from an authorized J20 ZIP.
No network, optimizer search, FITS reprocessing, or new scientific admission.
Only the original script bytes shipped beside this driver are executed.
"""
import argparse, hashlib, io, json, os, subprocess, sys, tempfile, zipfile
from pathlib import Path

ROOT=Path(__file__).resolve().parent
LOCK=json.loads((ROOT/'SOURCE_LOCK.json').read_text())
def sha(b): return hashlib.sha256(b).hexdigest()
def require(ok, message):
    if not ok: raise ValueError(message)
def checked(data, expected=None):
    if expected is not None: require(sha(data)==expected,'Archive SHA-256 mismatch')
    z=zipfile.ZipFile(io.BytesIO(data))
    require(z.testzip() is None,'Archive CRC failure')
    names=z.namelist();require(len(names)==len(set(names)),'Duplicate archive member')
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        h,n=line.split(None,1);require(sha(z.read(n.lstrip('* ')))==h,'Manifest mismatch: '+n)
    return z

def member(z, suffix):
    matches=[n for n in z.namelist() if n.endswith(suffix)]
    require(len(matches)==1,'Ambiguous archive member: '+suffix)
    return z.read(matches[0])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('j20_zip',type=Path,help='Authorized original J20 package (not distributed here)')
    p.add_argument('output',type=Path,help='New directory; existing output is never overwritten')
    p.add_argument('--stage',choices=['all','p4','j16','j17','j18','j19'],default='all',help='Run one stage separately when execution time is limited')
    a=p.parse_args();require(not sys.flags.optimize,'Do not run with Python -O: original assertions are essential')
    source=checked(a.j20_zip.read_bytes(),LOCK['j20_archive_sha256'])
    archives={}
    for version in (19,18,17,16):
        source=checked(member(source,f'J{version}_Protected_Predecessor.zip'))
        tag=f'j{version}';data=member(source,'Reproducibility.zip');archives[tag]=checked(data,LOCK['sources'][tag]['archive_sha256'])
    p4_data=member(archives['j16'],'91ANAS_WS29_P4_ExactJointSupport_Evidence.zip')
    archives['p4']=checked(p4_data,LOCK['sources']['p4']['archive_sha256'])
    for tag,z in archives.items():
        for name,h in LOCK['sources'][tag]['scripts'].items():
            require(sha((ROOT/tag/name).read_bytes())==h==sha(z.read(name)),'Original source mismatch: '+tag+'/'+name)
    output=a.output.resolve();output.mkdir(parents=True,exist_ok=False)
    result={'status':'IN_PROGRESS','scope':'Archived ledger-level arithmetic replay only, not FITS or physical validation','requested_stage':a.stage,'original_scripts_verified':sum(len(x['scripts']) for x in LOCK['sources'].values()),'commands':[],'comparisons':[]}
    def save(): (output/'REPLAY_REPORT.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    save()
    try:
        with tempfile.TemporaryDirectory(prefix='astro-trust-replay-') as tmp:
            work=Path(tmp)
            for tag,z in archives.items():
                d=work/tag;d.mkdir()
                for name in LOCK['sources'][tag]['scripts']:
                    (d/name).write_bytes((ROOT/tag/name).read_bytes())
                for name in z.namelist():
                    if name.startswith('inherited/') and not name.endswith('/'):
                        # These are hash-locked, explicitly selected archived members.
                        dest=d/name;require(dest.resolve().is_relative_to(d.resolve()),'Unsafe path');dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(name))
            p4=work/'p4';z=archives['p4']
            for name in ['91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip','JOINT_SUPPORT.json']:
                (p4/name).write_bytes(z.read(name))
            def run(tag,script,*args):
                label=tag+'/'+script;log=output/(tag+'_'+script+'.log')
                env=os.environ.copy();env.pop('PYTHONOPTIMIZE',None)
                with log.open('w') as f:
                    cp=subprocess.run([sys.executable,'-B',str(work/tag/script),*map(str,args)],cwd=work/tag,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=600)
                result['commands'].append({'script':label,'returncode':cp.returncode,'log':log.name});save();require(cp.returncode==0,'Command failed: '+label+'; see '+log.name);return log
            def compare(tag,produced,expected):
                a=produced.read_bytes();b=archives[tag].read(expected);ok=a==b
                result['comparisons'].append({'stage':tag,'member':expected,'sha256':sha(a),'byte_identical':ok});save();require(ok,'Output mismatch: '+tag+'/'+expected)
            if a.stage in ('all','p4'):
                log=run('p4','verify_joint_exact.py',p4/'91ANAS_WS29_P2_NaturalCompletion_and_ExactSupport_Evidence.zip',p4/'JOINT_SUPPORT.json')
                proof=json.loads(log.read_text());require(proof['witness_cost']==412 and proof['exact_lower_bound']=='412','P4 optimum field mismatch')
                result['p4_proof']=proof;save()
                log=run('p4','test_rejection.py');require('5/5 PASS_REJECTED' in log.read_text(),'P4 tamper checks did not complete')
            for tag in ['j16','j17','j18','j19']:
                if a.stage not in ('all',tag): continue
                d=work/tag;out=output/tag
                if tag=='j16':
                    p4z=d/'inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip';ep1=d/'inherited/91ANAS_J13_EP1_EditorialConcentration_AuthorReview.zip'
                    run(tag,'benchmark.py',p4z,ep1,out)
                    run(tag,'verify_benchmark.py',p4z,ep1,out,output/'j16_check')
                    for n in ['SUMMARY.json','BOUNDS.json','PLANS.json']: compare(tag,out/n,'results/'+n)
                    compare(tag,output/'j16_check/VERIFY.json','results/VERIFY.json')
                elif tag=='j17':
                    p4z=d/'inherited/91ANAS_WS29_P4_ExactJointSupport_Evidence.zip';b=d/'inherited/J16_BOUNDS.json'
                    if a.stage=='all': require(b.read_bytes()==(output/'j16/BOUNDS.json').read_bytes(),'J16→J17 handoff mismatch')
                    run(tag,'stress.py',p4z,b,out);run(tag,'verify_stress.py',p4z,b,out,output/'j17_check')
                    for n in ['SUMMARY.json','RADII.json']: compare(tag,out/n,'results/'+n)
                    compare(tag,output/'j17_check/VERIFY.json','results/VERIFY.json')
                elif tag=='j18':
                    run(tag,'frontier.py',out);run(tag,'verify_frontier.py',out,output/'j18_check')
                    for n in ['SUMMARY.json','FRONTIER.json']: compare(tag,out/n,'results/base/'+n)
                    for n in ['VERIFY.json','SHARPNESS.json']: compare(tag,output/'j18_check'/n,'results/check/'+n)
                else:
                    run(tag,'audit_pixel_bridge.py',out)
                    for n in ['SUMMARY.json','PIXEL_LIMITS.json']: compare(tag,out/n,'results/'+n)
        result['status']='PASS';save();print('PASS:',len(result['commands']),'commands;',len(result['comparisons']),'byte-identical JSON files; requested stage completed')
    except Exception as e:
        result['status']='FAIL';result['error']=str(e);save();raise
if __name__=='__main__':main()
