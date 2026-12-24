#!/usr/bin/env python3
"""Cylinder20. Standard library only. Jobs and steps have separate directories."""
import csv,sys,math,os,re,time,statistics as st,subprocess as sp,getpass
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(str(root))
out=Path('results')
plan=list(csv.DictReader(open('plan.tsv'),delimiter='\t'))
def require(ok,what):
    if not ok:raise ValueError(what)
def read(p):
    try:return p.read_text(errors='replace').strip()
    except FileNotFoundError:return ''
def num(s):
    t=float(s.replace('D','E'))
    require(math.isfinite(t),'nonfinite value')
    return t
def ranks(d,r):
    n,nn,pp=map(int,[r['cores'],r['nodes'],r['ppn']])
    table={}; hosts=[];used=set();counts={}
    for j in range(n):
        i,h,c,s=read(d/('rank.'+str(j))).split()
        require(int(i)==j and c.isdigit() and s.isdigit() and (h,c) not in used,'bad or duplicate CPU')
        used.add((h,c))
        if h not in hosts:hosts.append(h)
        require(hosts.index(h)==(j//pp if r['mapping']!='cyclic' else j%nn),'rank order')
        socket=counts.setdefault(h,{})
        socket[s]=socket.get(s,0)+1
        table[j]=(h,c,s)
    require(len(hosts)==nn,'wrong host count')
    for h in hosts:require(sorted(counts[h].values())==([pp] if pp==1 or r['mapping']=='compact' else [pp//2]*2),'unbalanced sockets '+h)
    return table
def probe(d,r):
    table=ranks(d,r); data={}
    for f in d.glob('bw.*'):
        lead=int(f.name.split('.')[-1]);h=table[lead][0]
        lines=[line.split() for line in read(f).splitlines()]
        require([a[0] for a in lines]==list('12345') and h not in data,'invalid bandwidth trials')
        rates=[num(v) for t,k,v in lines if k==r['ppn']]
        require(len(rates)==5 and min(rates)>0,'bandwidth data incomplete')
        data[h]=st.median(rates)
    require(len(data)==int(r['nodes']),'missing bandwidth host')
    return table,data
def timings(d):
    status,step,total=read(d/'convergence.txt').split()
    require(status in ('STEP_LIMIT','CONVERGED') and step=='20','incomplete steady run')
    clock,=d.glob('step_timing*.csv')
    with clock.open() as f:
        rows=list(csv.DictReader(f))
    require([int(v['step']) for v in rows]==list(range(1,21)),'missing timing rows')
    tail=num(rows[19]['accumulated_wall_s'])-num(rows[9]['accumulated_wall_s'])
    return step,total,str(tail)
def samples(d):
    return [s.split() for s in read(d/'startup.tmp').splitlines()
        if re.match(r'^\s*(5|10|15|20)\s+',s) and len(s.split())==5]
def validate(d,r):
    actual=ranks(d,r)
    require(actual==ranks(d.parent/'probe',r),'solver and probe placement differ')
    log=read(d/'startup.tmp')
    require('LASTFIT_RK_X=2' in log,'wrong RK option')
    require(re.search(r'MPI layout\s+'+r['x']+r'\s*x\s*'+r['z']+r'\s+physical',log),'wrong grid decomposition')
    require((d/'Config.cfg').read_bytes()==(Path('cases')/r['case']/'Config.cfg').read_bytes(),'config changed')
    step,a,b=timings(d)
    require(step=='20' and num(a)>num(b)>0,'invalid timing')
    res=samples(d)
    require([s[0] for s in res]==['5','10','15','20'],'missing residual')
    vec=[num(v) for s in res for v in s[1:]]
    (d/'residual.dat').write_text(''.join(' '.join(s)+'\n' for s in res))
    return num(a),num(b),vec
def atomic(p,txt):
    tmp=p.with_name(p.name+'.tmp.'+str(os.getpid()))
    tmp.write_text(txt);os.replace(str(tmp),str(p))
def savecsv(path,rows,fields):
    import io
    stream=io.StringIO()
    w=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore',lineterminator='\n')
    w.writeheader();w.writerows(rows)
    atomic(path,stream.getvalue())
def queue():
    try:
        data=sp.check_output(['squeue','-h','-u',getpass.getuser(),'-o','%i|%T'],timeout=8).decode()
        return dict(s.strip().split('|',1) for s in data.splitlines() if '|' in s)
    except (OSError,sp.SubprocessError):return None
def fmt(t):return '{:.2f}'.format(t)
def clock(t):
    return '%02d:%02d:%02d'%(t//3600,t//60%60,t%60)
def collect(live):
    jobs=queue() if live else None
    rows=[];bw=[];known={}
    for r0 in plan:
        r=r0.copy();rows.append(r)
        g=r['group'];m=r['method']
        j=read(out/(g.replace('sock2_', 'n2_')+'.id'));r['job']=j
        run=out/g/j;d=run/m;f=d/'started'
        r.update(state=('HIMEM' if r['phase']=='highmem' else 'DEFER' if int(r['nodes'])>2 else 'READY'),step=0)
        if not j:continue
        if g not in known:
            known[g]={}
            if (run/'probe.ok').exists():
                try:
                    table,rates=probe(run/'probe',r)
                    pp=int(r['ppn']);vs=list(rates.values());avg=st.mean(vs)
                    known[g]=dict(BW_rank=fmt(avg/pp),BW_spread=fmt(100*(max(vs)-min(vs))/avg),
                                  hosts=','.join(sorted(rates)))
                    for h in sorted(rates):
                        bw.append(dict(group=g,job=j,host=h,ppn=pp,GB_s=fmt(rates[h]),GB_s_rank=fmt(rates[h]/pp)))
                except Exception as e:known[g]={'warning':str(e)}
        r.update(known[g])
        if (d/'done').exists():
            try:
                t,a,b=timings(d)
                r.update(T0=num(a),T10=num(b),vec=[num(v) for s in read(d/'residual.dat').splitlines() for v in s.split()[1:]])
                require(t=='20' and r['T0']>r['T10']>0 and len(r['vec'])==16 and 'hosts' in r,'incomplete output')
                r.update(state='DONE',step=20)
            except Exception as e:r.update(state='CHECK',warning=str(e))
            continue
        if f.exists():
            r['step']=max([0]+[int(s[0]) for s in samples(d)])
            r['elapsed']=clock(max(0,int(time.time()-f.stat().st_mtime)))
        if (d/'failed').exists() or (run/'failed').exists() or (run/'finished').exists():
            r.update(state='FAIL',warning=read(d/'failed') or read(run/'failed') or 'incomplete')
        elif jobs is not None and j not in jobs and time.time()-(out/(g.replace('sock2_', 'n2_')+'.id')).stat().st_mtime>30:
            r.update(state='LOST',warning='see sacct and slurm log')
        elif f.exists():r['state']='RUN' if jobs is not None else 'OPEN'
        elif jobs is None:r['state']='OPEN'
        elif (run/'probe'/'started').exists() and not (run/'probe.ok').exists():r['state']='BW'
        else:r['state']='WAIT'
    for m in ('RK4','GMRES'):
        good=[r for r in rows if r['method']==m and r['state']=='DONE']
        if not good:continue
        ref=min(good,key=lambda r:int(r['cores']))
        for r in good:
            errors=[abs(a-b)/(1.e-15+1.e-8*max(abs(a),abs(b))) for a,b in zip(ref['vec'],r['vec'])]
            r.update(compare=ref['case'],max_scaled_error='{:.4g}'.format(max(errors)))
            if max(errors)>1:r.update(state='CHECK',warning='residual differs')
        bases={r['group']:r for r in good if r['state']=='DONE'}
        serial=next((r for r in bases.values() if r['trial']=='ref_'+m),None)
        for r in good:
            if r['state']!='DONE':continue
            t=r['T10'];n=int(r['cores'])
            if n>=4 and 'n2_2x2' in bases:
                r.update(E4=fmt(400*bases['n2_2x2']['T10']/(n*t)))
            if serial:
                speed=serial['T10']/t
                r.update(speedup='{:.5f}'.format(speed),E10=fmt(100*speed/n),E_alloc=fmt(100*speed/(64*int(r['nodes']))))
            key={'n2_8x2':'n2_8x2','n4_16x2':'n2_8x2','n8_16x4':'n2_8x2',
                 'n2_16x2':'n2_16x2','n4_16x4':'n2_16x2'}.get(r['trial'])
            if key in bases:
                anchor=bases[key]
                r.update(anchor=key,E_fixed=fmt(100*anchor['T10']*int(anchor['cores'])/(n*t)))
    savecsv(out/'summary.csv',rows,list(plan[0])+['job','state','step','elapsed','T0','T10','speedup','E10','E4','E_alloc','anchor','E_fixed','BW_rank','BW_spread','hosts','compare','max_scaled_error','warning'])
    savecsv(out/'bandwidth.csv',bw,['group','job','host','ppn','GB_s','GB_s_rank'])
    aggregate(rows)
    return rows

def aggregate(rows):
    buckets={}
    for r in rows:
        buckets.setdefault((r['method'],r['trial']),[]).append(r)
    dest=[]
    for group in buckets.values():
        ok=[r for r in group if r['state']=='DONE']
        if not ok:continue
        times=[r['T10'] for r in ok]
        row=dict(ok[0],count=len(ok),expected=sum(bool(r['job']) for r in group),minT10=min(times),maxT10=max(times))
        for k in ('T10','BW_rank','BW_spread'):
            row[k]=st.median(float(r[k]) for r in ok)
        # Invert the median time, also for an even count of completed repeats.
        for k in ('speedup','E10','E4','E_alloc','E_fixed'):
            if k in row:row[k]=round(float(row[k])*ok[0]['T10']/row['T10'],4)
        dest.append(row)
    savecsv(out/'median.csv',dest,'trial method cores nodes ppn x z mapping count expected T10 minT10 maxT10 BW_rank BW_spread speedup E10 E4 E_fixed E_alloc'.split())

def render(rows,watch=False):
    import shutil
    methods=['RK4','GMRES']
    current=[r for r in rows if r['job']]
    submitted=len(current)
    def count(*states):return sum(r['state'] in states for r in current)
    done=count('DONE')
    failed=count('FAIL','LOST','CHECK')
    stop=done+failed==submitted
    tty=sys.stdout.isatty()
    color=tty and 'NO_COLOR' not in os.environ and os.environ.get('TERM')!='dumb'
    def cell(r):
        if not r:return ' '*32
        t=('%.2f'%r['T10']) if 'T10' in r else r.get('elapsed','-')
        s='%-5s %2d/20 %9s %6s %3s'%(r['state'],r['step'],t,r.get('E10','-'),
                                      '%.0f'%float(r['E4']) if 'E4' in r else '-')
        if not color:return s
        c={'DONE':32,'RUN':36,'BW':36,'WAIT':33,'OPEN':33}.get(r['state'],31)
        return '\033[%dm%s\033[0m'%(c,s)
    groups={}
    for r in current:groups.setdefault(r['group'],{})[r['method']]=r
    keys=list(groups)
    warnings=[r for r in rows if r.get('warning')]
    page=''
    if watch and tty and not stop:
        height=max(6,shutil.get_terminal_size((130,50)).lines-9-min(2,len(warnings)))
        if len(keys)>height:
            pinned=[g for g in keys if g.startswith('ref_') or any(
                r['state'] in ('RUN','BW') for r in groups[g].values())][:height-1]
            other=[g for g in keys if g not in pinned]
            size=height-len(pinned)
            pages=(len(other)+size-1)//size
            i=int(time.time()//10)%pages
            keys=pinned+other[i*size:(i+1)*size]
            page='  page %d/%d'%(i+1,pages)
        warnings=warnings[:2]
    print('Cylinder20  1201 x 401 x 200  discrete GCL    '+time.strftime('%Y-%m-%d %H:%M:%S')+page)
    pending='Standard unsubmitted %d    High-memory deferred %d'%(
        sum(not r['job'] and r['phase']!='highmem' for r in rows),sum(r['state']=='HIMEM' for r in rows))
    if not submitted:
        print('No job IDs recorded. '+pending)
        print('Check the submission output, results/submit.log (if present) and squeue.')
        return True
    print('DONE %d/%d (%.1f%%)    STEPS %d/%d    RUN %d   BW %d   WAIT %d   OPEN %d   CHECK/FAIL %d'%(
        done,submitted,100.*done/max(1,submitted),sum(r['step'] for r in current),20*submitted,
        count('RUN'),count('BW'),count('WAIT'),count('OPEN'),failed))
    totals=['%s %d/%d'%(m,sum(r['method']==m and r['state']=='DONE' for r in current),
                        sum(r['method']==m for r in current)) for m in methods]
    print('    '.join(totals+[pending]))
    print('JOBID    GROUP              N x PPN  GB/s/P delta%   '+'   '.join('%-32s'%m for m in methods))
    print(' '*53+'   '.join(['STATE  STEP   LIVE/T10   E10% E4%']*len(methods)))
    for g in keys:
        part=groups[g];a=next(iter(part.values()))
        print('%-8s %-18s %2sx%-3s   %6s %6s   '%(a['job'],a['group'],a['nodes'],a['ppn'],
              a.get('BW_rank','-'),a.get('BW_spread','-'))+'   '.join(cell(part.get(m)) for m in methods))
    print('N x PPN = nodes x active ranks/node. GB/s/P = triad per rank. LIVE = elapsed, T10 = seconds for steps 11-20.')
    print('E10 uses each solver\'s own 1x1 time. E4 uses 2 nodes, 2x2.  - = pending reference or timing.')
    if watch and not stop:print('Refresh 10s. Ctrl+C detaches. Reconnect with bash C20_2M_once.sh watch in MPI_tests.')
    for r in warnings:print(r['case'],r['warning'])
    return stop
def snapshot(live):
    out.mkdir(exist_ok=True)
    try:import fcntl
    except ImportError:fcntl=None
    with open(str(out/'.report.lock'),'a') as lock:
        if fcntl:fcntl.flock(lock,fcntl.LOCK_EX)
        return collect(live)
if __name__=='__main__':
    action=sys.argv[1]
    if action in ('validate','probe'):
        g,j,m=sys.argv[2:5]
        r=next(r for r in plan if r['group']==g and (m=='probe' or r['method']==m))
        d=out/g/j/m
        if action=='probe':print(probe(d,r)[1])
        else:print(validate(d,r)[:2])
    elif action=='export':snapshot(False)
    elif action in ('status','watch'):
        try:
            while True:
                rows=snapshot(True)
                if action=='watch' and sys.stdout.isatty() and any(r['job'] for r in rows):print('\033[H\033[2J',end='')
                stop=render(rows,action=='watch');sys.stdout.flush()
                if action=='status' or stop:break
                time.sleep(10)
        except KeyboardInterrupt:print('\nDetached.  Run bash C20_2M_once.sh watch in MPI_tests or bash run.sh watch in Cylinder20_2M.')
    else:sys.exit('invalid action')
