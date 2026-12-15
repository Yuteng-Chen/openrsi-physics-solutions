"""Run Lean on a fresh copy of the .lean sources. Usage: python3 replay.py [path-to-lean]"""
from pathlib import Path
import tempfile,subprocess,shutil,os,sys,re,datetime,hashlib
src=Path(__file__).resolve().parent
exe=shutil.which(sys.argv[1] if len(sys.argv)>1 else 'lean')
if not exe:raise SystemExit("Lean not found, pass its executable path")
exe=str(Path(exe).absolute())
print('UTC start',datetime.datetime.now(datetime.timezone.utc).isoformat(),flush=True)
print(subprocess.check_output([exe,'--version'],text=True).strip(),flush=True)
order=['Pack','Macaulay','Consequences','Weight20','Weight24','Weight28','Weight30','Main'] if (src/'Pack.lean').exists() else ['Main']
if (src/'LargeP.lean').exists(): order.append('LargeP')
allowed={'propext','Classical.choice','Quot.sound'}
count=0
with tempfile.TemporaryDirectory() as folder:
    env=dict(os.environ,LEAN_PATH='.')
    for name in order:
        fn=name+'.lean'
        path=src/fn
        data=path.read_text()
        shutil.copy2(path,folder)
        if re.search(r'(?m)^\s*(axiom|sorry|admit|unsafe|opaque)\b|\bnative_decide\b',data):
            raise RuntimeError('Review forbidden construct in '+fn)
        print('lean -s65536 -DwarningAsError=true -o',name+'.olean',fn,flush=True)
        print('sha256',hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
        r=subprocess.run([exe,'-s65536','-DwarningAsError=true','-o',name+'.olean',fn],
                         env=env,cwd=folder,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        print(r.stdout,end='',flush=True)
        r.check_returncode()
        reports=re.findall(r"^'[^']+' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)$",r.stdout,re.M)
        if len(reports)!=data.count('#print axioms') or not reports:
            raise RuntimeError('Missing axiom reports for '+fn)
        for axioms in reports:
            if axioms and not set(axioms.split(', '))<=allowed:
                raise RuntimeError('Extra axiom: '+axioms)
        count+=len(reports)
print('PASS:',count,'axiom reports checked in',len(order),'files')
print('UTC end',datetime.datetime.now(datetime.timezone.utc).isoformat())
