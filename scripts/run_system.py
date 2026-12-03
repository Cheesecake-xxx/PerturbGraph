"""Portable foreground launcher; only stops the child processes it created."""
from pathlib import Path
import os,sys,time,json,socket,subprocess,shutil
ROOT=Path(__file__).resolve().parents[1]
import httpx
import psutil

def main():
    runtime=ROOT/'.runtime';runtime.mkdir(exist_ok=True)
    out=ROOT/'reports/final';out.mkdir(parents=True,exist_ok=True)
    python=ROOT/'backend/.venv'/('Scripts/python.exe' if os.name=='nt' else 'bin/python')
    node=shutil.which('node')
    if not python.exists() or not node:raise RuntimeError('Configure backend/.venv and Node first; see README')
    for port in [8000,5173]:
        with socket.socket() as s:
            if s.connect_ex(('127.0.0.1',port))==0:raise RuntimeError(f'Port {port} occupied. Stop the previous project service; unrelated processes are never killed.')
    commands=[('backend',[str(python),str(ROOT/'scripts/serve_backend.py')],ROOT,'http://127.0.0.1:8000/health'),('frontend',[node,str(ROOT/'frontend/node_modules/vite/bin/vite.js'),'--host','127.0.0.1','--port','5173'],ROOT/'frontend','http://127.0.0.1:5173')]
    children=[];records=[];logs=[]
    try:
        for name,command,cwd,url in commands:
            log=(runtime/(name+'.log')).open('w',encoding='utf-8');logs.append(log)
            start=time.perf_counter();process=subprocess.Popen(command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0));children.append(process)
            deadline=time.monotonic()+60
            with httpx.Client(timeout=2) as client:
                while True:
                    if process.poll() is not None:raise RuntimeError(f'{name} failed; see .runtime/{name}.log')
                    try:
                        response=client.get(url)
                        if response.status_code==200:break
                    except httpx.TransportError:pass
                    if time.monotonic()>deadline:raise TimeoutError(f'{name} startup timeout')
                    time.sleep(.2)
            records.append({'service':name,'pid':process.pid,'command':command,'working_directory':str(cwd),'ready_seconds':time.perf_counter()-start,'RSS_MiB_at_ready':psutil.Process(process.pid).memory_info().rss/2**20,'health':response.json() if name=='backend' else 'HTTP 200'})
            print(f'{name} ready: {url}',flush=True)
        (runtime/'pids.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
        (out/('startup-check.json' if '--check' in sys.argv else 'startup.json')).write_text(json.dumps({'cold_start_ports_initially_free':True,'records':records,'python_base':str(getattr(sys,'_base_executable',sys.executable)),'launcher_RSS_note':'launcher RSS may refer to the Windows venv shim, not the service; use backend-memory samples'},indent=2),encoding='utf-8')
        print('Open http://127.0.0.1:5173 ; Ctrl+C stops both owned services.',flush=True)
        if '--check' in sys.argv:return
        while all(p.poll() is None for p in children):time.sleep(.5)
    except KeyboardInterrupt:pass
    finally:
        for process in reversed(children):
            try:
                descendants=psutil.Process(process.pid).children(recursive=True)
            except psutil.NoSuchProcess:descendants=[]
            for child in reversed(descendants):
                try:child.terminate()
                except psutil.NoSuchProcess:pass
            if process.poll() is None:
                process.terminate()
                try:process.wait(timeout=8)
                except subprocess.TimeoutExpired:process.kill();process.wait()
        for log in logs:log.close()

if __name__=='__main__':main()
