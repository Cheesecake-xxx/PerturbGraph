"""Local Uvicorn launcher with in-process resource sampling (no API changes)."""
from pathlib import Path
import sys,time,threading,json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'backend'))
import psutil,uvicorn
from app.main import app

def main():
    folder=ROOT/'.runtime';folder.mkdir(exist_ok=True)
    process=psutil.Process();start=time.monotonic();samples=[];stop=threading.Event()
    def sample():
        while not stop.is_set():
            samples.append({'seconds':time.monotonic()-start,'RSS_MiB':process.memory_info().rss/2**20,'models_ready':getattr(app.state,'studio',None) is not None})
            (folder/'backend-memory.json').write_text(json.dumps({'pid':process.pid,'samples':samples}),encoding='utf-8')
            stop.wait(5)
    thread=threading.Thread(target=sample,daemon=True);thread.start()
    try:uvicorn.run(app,host='127.0.0.1',port=8000)
    finally:stop.set();thread.join()

if __name__=='__main__':main()
