#!/usr/bin/env python3
"""Optional priority mode for existing HF50 restarts on q_intel_share only."""
import os,sys,re,signal,shutil,subprocess as sp,time,getpass,hashlib,itertools,tempfile
from pathlib import Path as P
root=P(__file__).resolve().parent
out=root/'results'
dest=out/'hf_resume'
nodes={'G1':2,'G3':5}
part='q_intel_share'
def check(ok,msg):
    if not ok:raise ValueError(msg)
def output(*a,**kw):
    return sp.check_output(a,universal_newlines=True,**kw).strip()
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def queue():
    jobs={}
    for line in output('squeue','-u',getpass.getuser(),'-h','-o','%i|%j|%P|%T|%D|%C|%Z').splitlines():
        job,name,partition,state,n,c,wd=line.split('|',6)
        jobs[job]=(name,partition,state,int(n),int(c),P(wd))
    return jobs
def identify(q,g,j):
    name,p,state,n,c,d=q[j]
    check((name,p,state,n,c)==('HF50_'+g,part,'RUNNING',nodes[g],64*nodes[g]),'Unexpected HF50 allocation '+j)
    check(d.is_absolute() and d.parts[-3:]==('HF3fix','HF50',g) and not d.is_symlink(),'Wrong HF50 directory')
    check((d/'id').read_text().strip()==j and (d/'.running').is_dir(),'HF50 lock/id mismatch')
    check(sum(a[-1]==d for a in q.values())==1,'Conflicting job in '+str(d))
    return d
def choose(idle,used,target,eligible):
    need=max(0,target-idle,(used+target*64-2560+63)//64)
    possible=[k for size in range(len(eligible)+1) for k in itertools.combinations(eligible,size)
              if sum(nodes[g] for g in k)>=need]
    return min(possible,key=lambda k:sum(nodes[g] for g in k)) if possible else ()
def plan(ids):
    q=queue()
    active={}
    for line in (out/'submitted.tsv').read_text().splitlines():
        j,g,n,_,_,lane=line.split()
        if j not in q or lane=='highmem':continue
        a=q[j]
        check(a[0]=='C2_'+g and a[1]==part and a[3]==int(n) and a[-1].samefile(root),'Wrong benchmark job '+j)
        active[j]=a
    target=max([a[3] for a in active.values() if a[2]=='PENDING']+[0])
    if not target or any(a[3]>=target and a[2]=='RUNNING' for a in active.values()):return (),[],{}
    inventory=[x.split() for x in output('sinfo','-N','-h','-p',part,'-o','%N %T %c %f').splitlines()]
    check(inventory and all(len(x)>=4 and x[2]=='64' and 'Intel_8358' in x[3] for x in inventory),'Unexpected Intel inventory')
    idle={x[0] for x in inventory if x[1]=='idle'}
    used=sum(a[4] for j,a in q.items() if j not in active and a[2] in ('RUNNING','COMPLETING','CONFIGURING'))
    available=len(idle)+sum(a[3] for a in active.values() if a[2]=='RUNNING')
    eligible={}
    for g,j in ids.items():
        if j in q and not (dest/g/'released').exists():eligible[g]=identify(q,g,j)
    selected=choose(available,used,target,eligible)
    print('Intel idle + active tests',available,'other allocated CPUs',used,'largest pending',target,
          'HF50 candidates selected',selected,flush=True)
    return selected,list(active),eligible
def checkpoint(d,j):
    log=(d/('out_'+j+'.log')).read_text(errors='replace')
    hits=list(re.finditer(r'(?m)^[ \t]*HF_DEFECT\s+(\d+)[ \t]+(.+)$',log))
    check(hits,'No defect record')
    step=int(hits[-1][1]);saved=step//5000*5000
    check(saved>0 and step-saved<4900 and not re.search(r'nan|inf|\*{4}',hits[-1][2],re.I),'Unsafe checkpoint window')
    mark=next(h for h in reversed(hits) if int(h[1])==saved)
    check(log[mark.end():].count('Saving finished')==2,'Incomplete or ambiguous checkpoint record')
    return saved,step
def stamp(d,n):
    sizes={}
    for line in (d/'sizes').read_text().splitlines():
        size,name=line.split()
        sizes[name]=int(size)
    check(set(sizes)=={'SF_Results%05d.%s'%(i,e) for i in range(n) for e in ('flowsfg','shksfg')},'Invalid manifest')
    a={name:(d/'RESU_STEADY'/name).stat() for name in sizes}
    check(all(a[k].st_size==v and v>0 for k,v in sizes.items()),'Checkpoint size mismatch')
    times=[s.st_mtime for s in a.values()]
    check(max(times)-min(times)<300 and time.time()-max(times)>60,'Mixed or busy checkpoint')
    return {k:(s.st_ino,s.st_size,s.st_mtime_ns) for k,s in a.items()}
def snapshot(d,g,j,temp):
    t=temp/g;t.mkdir()
    saved,step=checkpoint(d,j)
    cfg=(d/'Config.cfg').read_bytes()
    for key,val in dict(IF_Continue_Calculate=1,CFL_Start=10,CFL_End=10,StepsWriteData=5000,
                         StepsOutputScreen=50,Select_Kind_Solver=2,TotalTimeSteps=5000001).items():
        matches=re.findall(rb'(?im)^\s*'+key.encode()+rb'\s*=\s*([^\s,!]+)',cfg)
        check(len(matches)==1 and float(matches[0])==val,key)
    check(saved<5000001,'Already complete')
    cfg=re.sub(rb'(?im)^([ \t]*TotalTimeSteps\s*=\s*)5000001\b',lambda m:m[1]+str(5000001-saved).encode(),cfg)
    check(cfg!=(d/'Config.cfg').read_bytes(),'Cannot adjust remaining steps')
    (t/'Config.cfg').write_bytes(cfg)
    for name in ('submit.sh','sizes'):
        shutil.copy2(str(d/name),str(t/name))
    check('../LastFit1' in (t/'submit.sh').read_text() and os.access(str(d.parent/'LastFit1'),os.X_OK),'Missing HF50 binary')
    binary=t.parent/'LastFit1'
    if not binary.exists():shutil.copy2(str(d.parent/'LastFit1'),str(binary))
    check(sha(binary)==sha(d.parent/'LastFit1'),'HF50 binary mismatch')
    files=stamp(d,64*nodes[g])
    target=t/'RESU_STEADY';target.mkdir()
    digest=[]
    for name in sorted(files):
        source=d/'RESU_STEADY'/name
        shutil.copyfile(str(source),str(target/name))
        h=sha(source);check(sha(target/name)==h,'Checksum failed '+name)
        digest.append(h+'  '+name+'\n')
    (t/'checkpoint.sha256').write_text(''.join(digest))
    (t/'offset.txt').write_text('source=%s\njob=%s\nsaved_step=%d\nlast_seen=%d\n'%(d,j,saved,step))
    print(g,'restart step',saved,'last reported',step,'steps to recompute',step-saved,flush=True)
    return saved,files
def prepare(ids):
    selected,active,paths=plan(ids)
    if not selected:
        print('No useful or necessary HF50 interruption. Leaving all existing jobs alone.')
        return
    check(all(not (dest/g).exists() for g in selected),'Review previous HF50 preparation')
    dest.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(dest)) as tmp:
        tmp=P(tmp)
        info={g:snapshot(paths[g],g,ids[g],tmp) for g in selected}
        if (dest/'LastFit1').exists():check(sha(tmp/'LastFit1')==sha(dest/'LastFit1'),'Different HF50 binary')
        else:(tmp/'LastFit1').rename(dest/'LastFit1')
        if plan(ids)[:2]!=(selected,active):raise ValueError('Queue changed, no interruption. Recheck priority mode.')
        for g in selected:(tmp/g).rename(dest/g)
    held={}
    for g in selected:
        d=dest/g
        # Hold first. The original must also leave the queue before the restart runs.
        dep='afterany:'+':'.join(active+[ids[g]])
        j=output('sbatch','--parsable','--hold','-J','HF50_'+g,'-p',part,'--dependency='+dep,
                 'submit.sh',cwd=str(d)).split(';')[0]
        check(j.isdigit(),'Review held jobs in squeue')
        held[g]=j
        (d/'id').write_text(j+'\n')
        print(g,'held restart',j,'depends on original and all active tests',flush=True)
    q=queue()
    for g,j in held.items():
        check(q[j][:3]==('HF50_'+g,part,'PENDING') and q[j][-1].samefile(dest/g),'Held job mismatch')
        record=output('scontrol','show','job',j,'-o')
        check('Priority=0' in record.split() and 'JobState=PENDING' in record.split(),'Restart is not held')
        check(identify(q,g,ids[g])==paths[g],'HF50 job changed')
        saved,files=info[g]
        check(stamp(paths[g],64*nodes[g])==files and checkpoint(paths[g],ids[g])[0]==saved,'Checkpoint changed')
    if plan(ids)[:2]!=(selected,active):raise ValueError('Queue changed before interruption')
    for g,j in held.items():
        d=identify(queue(),g,ids[g])
        check(d==paths[g] and checkpoint(d,ids[g])[0]==info[g][0] and stamp(d,64*nodes[g])==info[g][1],'Source changed')
        sp.check_call(['scancel',ids[g]])
        for _ in range(60):
            if ids[g] not in queue():break
            time.sleep(2)
        else:raise ValueError('Check original and held job '+j)
        sp.check_call(['scontrol','release',j])
        (dest/g/'released').write_text(j+'\n')
        print(g,'restart queued',j,flush=True)
def main():
    import fcntl
    check(len(sys.argv)==3 and all(i.isdigit() for i in sys.argv[1:]) and sys.argv[1]!=sys.argv[2],'Expected two distinct HF50 IDs')
    ids=dict(zip(('G1','G3'),sys.argv[1:]))
    with open(str(out/'.priority.lock'),'a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        rc=sp.call(['bash','run.sh','all'],env=dict(os.environ,NO_WATCH='1'))
        if rc:
            print('Incomplete submission. Skipping HF50 changes.',file=sys.stderr,flush=True)
            if not (out/'submitted.tsv').exists():sys.exit(rc)
            os.execlp('python3','python3','report.py','watch')
        signal.signal(signal.SIGHUP, signal.SIG_IGN)
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        try:prepare(ids)
        except Exception as e:
            print('Priority check stopped:',e,'Review results/hf_resume and squeue before releasing any held job.',file=sys.stderr,flush=True)
            for f in dest.glob('G?/id'):
                if not (f.parent/'released').exists():print('Inspect held restart',f.read_text().strip(),f.parent,flush=True)
            print('Continuing MPI monitor. No automatic cleanup of held jobs.',flush=True)
        finally:
            signal.signal(signal.SIGHUP, signal.SIG_DFL)
            signal.signal(signal.SIGINT, signal.default_int_handler)
    os.execlp('python3','python3','report.py','watch')
if __name__=='__main__':main()
