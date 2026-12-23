#!/usr/bin/env python3
"""Build an immutable RK4 and GMRES Cylinder20 distribution from a Git commit."""
from pathlib import Path
import hashlib,re,shutil,tarfile,base64,io,sys,json,subprocess as sp
if len(sys.argv)!=3:
    sys.exit('python pack.py INPUT_WITH_PLANE NEW_OUTPUT_PARENT')
repo=Path(__file__).resolve().parents[2]
def git(*args):
    return sp.check_output(['git','-C',str(repo)]+list(args))
rev=git('rev-parse','HEAD').decode().strip()
paths=['src','Makefile','LICENSE','benchmarks/cylinder20']
git('diff','--exit-code',rev,'--',*paths)
s=Path(sys.argv[1]).resolve()
p=Path(sys.argv[2]).resolve()/'Cylinder20_2M'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
digest='cc6ce0bf1aeaec7dc92e045fef174c3fc126bec9dfe2533de0c672cc1b60033a'
if sha(s/'plane.bin')!=digest or json.loads((s/'plane.json').read_text())['plane_sha256']!=digest:
    sys.exit('Wrong Cylinder20 initial plane')
once=p.parent/'C20_2M_once.sh'
if p.with_suffix('.tar.gz').exists() or once.exists():sys.exit('Archive or launcher already exists')
p.mkdir(parents=True,exist_ok=False)
def write(k,t):
    f=p/k;f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(t.encode('utf-8'))
files=['plane.bin','plane.json']
for k in files:shutil.copyfile(s/k,p/k)
if sha(p/'plane.bin')!=digest:sys.exit('Staged plane changed')
with tarfile.open(fileobj=io.BytesIO(git('archive',rev,*paths))) as ar:
    src=sorted(m.name for m in ar if re.fullmatch(r'src/[^/]+\.f90',m.name))
    if len(src)!=35:sys.exit('Review source list')
    for k in src+['Makefile','LICENSE','env.sh','run.sh','usage.sh','resources.sh','report.py','priority.py','triad.f90','plot.py','README.md','launch.sh']:
        path=k if k in src+['Makefile','LICENSE'] else 'benchmarks/cylinder20/'+k
        f=p/k;f.parent.mkdir(parents=True,exist_ok=True)
        f.write_bytes(ar.extractfile(path).read().replace(b'\r\n',b'\n'));files.append(k)
    launcher=ar.extractfile('benchmarks/cylinder20/once.sh.in').read().replace(b'\r\n',b'\n')
    config=ar.extractfile('benchmarks/cylinder20/Config.cfg').read().decode('utf-8-sig').replace('\r\n','\n')
write('VERSION.txt',rev+'\n')
files.append('VERSION.txt')
for k,v in dict(Nx=1201,Ny=401,Nz=200,TotalTimeSteps=20,StepsOutputScreen=5,Select_Kind_Precon_Solver=0).items():
    if f'  {k} = {v},' not in config:sys.exit('Check '+k)
plan=[];groups=[]
def group(key,nodes,x,z,methods=('RK4','GMRES'),mapping='block',rep=1,phase='standard'):
    n=x*z
    assert n%nodes==0 and n//nodes<=64
    trial=key
    if rep%2==0:methods=methods[::-1]
    # Keep memory-heavy single-node steps in separate allocations.
    for high in (False,True):
        subset=[m for m in methods if (nodes==1 and m=='GMRES' and n==64)==high]
        if not subset:continue
        tag=('hm_' if high else '')+key+('_r'+str(rep) if rep>1 else '')
        stage='highmem' if high else phase
        if stage!='paired':groups.append([tag,nodes,n,mapping,','.join(subset),stage])
        for m in subset:
            case=tag+'_'+m
            t=config
            for name,val in [('npx0',x),('npz0',z),('Select_Kind_Solver',{'RK4':1,'GMRES':3}[m])]:
                t,c=re.subn(r'(?m)^  '+name+r' = \d+,',f'  {name} = {val},',t)
                if c!=1:raise ValueError(name)
            k='cases/'+case+'/Config.cfg'
            write(k,t);files.append(k)
            # Empirical small-grid RSS extrapolation. Treat as a planning estimate only.
            slope={'RK4':1350.6,'GMRES':2232.2}[m]
            gib=slope*(1201+6*x)*401*(200+6*z)/2**30/nodes
            plan.append([case,tag,m,nodes,n,n//nodes,x,z,mapping,trial,rep,stage,round(gib,1)])
for m in ['RK4','GMRES']:group('ref_'+m,1,1,1,[m])
for rep,order in enumerate([(1,2,4,8),(4,8,1,2),(8,4,2,1)],1):
    for n in order:group(f'n{n}_16x4',n,16,4,rep=rep)
    group('sock2_16x4',2,16,4,mapping='compact',rep=rep,phase='paired')
    if rep==1:
        for x,z in [(2,2),(4,1),(4,4),(16,1),(8,8),(64,1)]:
            for n in (1,2,4,8):
                if n<=x*z:group(f'n{n}_{x}x{z}',n,x,z)
for n,x,z in [(2,8,2),(4,16,2),(2,16,2),(4,8,2),(2,8,1)]:
    group(f'n{n}_{x}x{z}',n,x,z)
group('n8_16x4_alt',8,16,4,mapping='cyclic')
def tsv(a):return ''.join('\t'.join(map(str,r))+'\n' for r in a)
write('plan.tsv',tsv([['case','group','method','nodes','cores','ppn','x','z','mapping','trial','rep','phase','est_GiB_node']]+plan))
write('groups.tsv',tsv(groups))
files+=['groups.tsv','plan.tsv']
assert len(set(row[0] for row in plan))==len(plan)
std=[r for r in plan if r[-2]!='highmem']
assert {m:sum(r[2]==m for r in std) for m in ('RK4','GMRES')}=={'RK4':44,'GMRES':39}
assert len(plan)==88 and len({(r[2],r[9]) for r in std})==65
assert sorted(r[2] for r in std if r[4]==1)==['GMRES','RK4']
for stage in ['1','2','4','8','highmem']:
    def selected(n,s):return ('highmem' if s=='highmem' else str(n))==stage
    print(stage,sum(selected(g[1],g[-1]) for g in groups),'jobs,',sum(selected(r[3],r[-2]) for r in plan),'cases')
write('SHA256SUMS',''.join(sha(p/k)+'  '+k+'\n' for k in files))
with tarfile.open(str(p)+'.tar.gz','w:gz',compresslevel=6) as ar:
    for k in sorted(files+['SHA256SUMS']):
        ar.add(p/k,arcname=p.name+'/'+k,recursive=False)
archive=p.with_suffix('.tar.gz')
header=launcher.replace(b'@@MANIFEST@@',sha(p/'SHA256SUMS').encode()).replace(b'@@ARCHIVE@@',sha(archive).encode())
assert header.endswith(b'__C20_PAYLOAD__\n')
with once.open('xb') as target,archive.open('rb') as payload:
    target.write(header)
    base64.encode(payload,target)
print(rev,len(plan),'cases,',len(groups),'jobs, archive SHA256',sha(archive))
print(once.name,'SHA256',sha(once))
