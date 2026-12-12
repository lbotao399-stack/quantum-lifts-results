import resource, os, sys, json, time, hashlib, platform
from pathlib import Path
def run(label,*argv):
 before=time.time_ns()
 stack=resource.getrusage(resource.RUSAGE_SELF)
 pin={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in argv if p.endswith(('.cpp','.py')) and Path(p).is_file()}
 log=Path('costs')/(label+'.log')
 path=log.with_suffix('.json')
 assert not log.exists() and not path.exists()
 with log.open('xb') as f:
  pid=os.fork()
  if pid==0:
   os.dup2(f.fileno(),1);os.dup2(f.fileno(),2)
   os.execvp(argv[0],list(argv))
  _,status,u=os.wait4(pid,0)
 parent=resource.getrusage(resource.RUSAGE_SELF)
 # Python stage controllers are single-process and workers have no children.
 # For GNU compiler stages reserve a second complete high-water mark
 # for the driver while one helper process runs at a time.
 m=2 if argv[0] in ('g++','c++','gcc','cc') else 1
 item=dict(label=label,argv=argv,start_ns=before,stop_ns=time.time_ns(),user=u.ru_utime,system=u.ru_stime,
    wait_status=status,cpu_ns_charged=int((u.ru_utime+u.ru_stime)*10**9)+10**9,
    rss_child_KiB=u.ru_maxrss,rss_controller_KiB=parent.ru_maxrss,
    rss_bound_bytes=(m*u.ru_maxrss+parent.ru_maxrss+2048)*1024,
    source_hashes=pin,output_sha256=hashlib.sha256(log.read_bytes()).hexdigest(),affinity=sorted(os.sched_getaffinity(0)))
 assert parent.ru_utime+parent.ru_stime-stack.ru_utime-stack.ru_stime<0.9
 path.write_text(json.dumps(item,indent=1)+'\n')
 print(label,item['cpu_ns_charged']/1e9,item['rss_bound_bytes'],status,flush=True)
 return status
if __name__=='__main__':sys.exit(int(bool(run(*sys.argv[1:]))))
