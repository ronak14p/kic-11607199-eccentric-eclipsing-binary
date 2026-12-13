"""Run both reductions with Python socket connections blocked, then fail a damaged copy."""
import os,sys,subprocess,tempfile,shutil,hashlib,time
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(root)
guard="""import sys,runpy
def reject(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.sendto'):raise RuntimeError('network forbidden')
sys.addaudithook(reject)
sys.argv=sys.argv[1:]
runpy.run_path(sys.argv[0],run_name='__main__')
"""
with tempfile.TemporaryDirectory(dir=root) as temp:
    clone=Path(temp)
    for f in ('verify_primary.py','verify_independent.py','fetch_public_data.py','EXTERNAL_DATA_SHA256SUMS.txt'):
        shutil.copy(root/f,clone/f)
    (clone/'raw').mkdir()
    for f in (root/'raw').iterdir():
        if f.name=='dr3':(clone/'raw'/f.name).write_bytes(f.read_bytes()[:-1])
        else:(clone/'raw'/f.name).symlink_to(f)
    for i,(prog,saved) in enumerate([('verify_primary.py','primary.json'),('verify_independent.py','independent.json')]):
        for wd in (root,clone):
            start=time.monotonic()
            r=subprocess.run([sys.executable,'-B','-c',guard,prog],cwd=wd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,env=dict(os.environ,HOME=str(root),TMPDIR=temp))
            print(prog,'intact' if wd==root else 'truncated dr3',r.returncode,round(time.monotonic()-start,3),'seconds')
            if wd==root:
                if r.returncode or r.stdout!=(root/saved).read_bytes():raise ValueError(r.stderr)
            elif r.returncode!=1 or r.stderr.splitlines()[-1] != (b'ValueError: dr3' if i==0 else b'RuntimeError: raw/dr3'):raise ValueError(r.stderr)
