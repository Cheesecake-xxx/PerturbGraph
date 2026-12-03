"""Real local HTTP smoke test and resource report; no response labels read."""
from pathlib import Path
import sys,os,time,json,socket,subprocess,xml.etree.ElementTree as ET
from importlib.metadata import version
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'backend'));sys.path.insert(0,str(ROOT/'src'))
import httpx
import psutil
from fastapi.testclient import TestClient
from app.main import create_app
from perturbgraph.training.fit import ResourceMonitor
from perturbgraph.evaluation.holdout import file_sha256,assert_frozen_files,write_json

OUT=ROOT/'reports/stage8'

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    frozen=json.loads((ROOT/'reports/stage6B/freeze.json').read_text(encoding='utf-8'))['frozen_file_sha256']
    frozen.update(json.loads((ROOT/'reports/stage7/artifact-sha256.json').read_text(encoding='utf-8')))
    assert_frozen_files(ROOT,frozen)
    write_json(OUT/'legacy-sha256.json',frozen)
    denied={'target-responses.npz','guide-gemgroup-responses.npz','cells-panel.h5ad','NormanWeissman2019_filtered.h5ad','test-truth.npz'}
    def guard(event,args):
        if event=='open' and isinstance(args[0],str) and Path(args[0]).name in denied:raise AssertionError('Forbidden label/expression access')
    sys.addaudithook(guard)
    with ResourceMonitor() as monitor:
        start=time.perf_counter()
        with TestClient(create_app()) as client:
            startup=time.perf_counter()-start
            elapsed=[]
            for _ in range(5):
                start=time.perf_counter();result=client.post('/api/predict',json={'target_gene':'ARID1A'});elapsed.append(time.perf_counter()-start)
                assert result.status_code==200 and len(result.json()['response'])==2000
            write_json(OUT/'example-real-api-response.json',result.json())
            write_json(OUT/'openapi.json',client.get('/openapi.json').json())
            checked=dict(client.app.state.studio.checked)
    write_json(OUT/'cpu-runtime.json',{'startup_seconds':startup,'five_ensemble_HTTP_roundtrip_seconds':elapsed,
        'resource':monitor.result,'threads':4,'device':'cpu','note':'In-process HTTP timings include validation/serialization. RSS includes Python/runtime. No scientific performance evaluation.'})
    # Separate Uvicorn process proves the documented deployment command works.
    with socket.socket() as sock:sock.bind(('127.0.0.1',0));port=sock.getsockname()[1]
    with (OUT/'uvicorn.log').open('w',encoding='utf-8') as logfile:
        process=subprocess.Popen([sys.executable,'-m','uvicorn','app.main:app','--app-dir','backend','--host','127.0.0.1','--port',str(port)],cwd=ROOT,stdout=logfile,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        try:
            deadline=time.monotonic()+45
            with httpx.Client(base_url=f'http://127.0.0.1:{port}',timeout=5) as http:
                while True:
                    if process.poll() is not None:raise RuntimeError('Uvicorn exited; see uvicorn.log')
                    try:
                        health=http.get('/health')
                        if health.status_code==200:break
                    except httpx.TransportError:pass
                    if time.monotonic()>deadline:raise TimeoutError('Uvicorn startup timeout')
                    time.sleep(.2)
                prediction=http.post('/api/predict',json={'target_gene':'ARID1A'})
                assert prediction.status_code==200 and len(prediction.json()['response'])==2000
                write_json(OUT/'live-http.json',{'health':health.json(),'predict_status':prediction.status_code,'output_genes':len(prediction.json()['response']),'server':'uvicorn','temporary_port':port,'stopped_after_test':True})
        finally:
            process.terminate()
            try:process.wait(timeout=10)
            except subprocess.TimeoutExpired:process.kill();process.wait()
    deps={name:version(name) for name in ['fastapi','uvicorn','pydantic','httpx','starlette','anyio','torch','numpy','scipy','pandas','scikit-learn','psutil']}
    write_json(OUT/'dependency-versions.json',deps)
    suites=list(ET.parse(OUT/'tests.xml').getroot().iter('testsuite'))
    count=sum(int(s.attrib['tests']) for s in suites)
    assert all(int(s.attrib.get('failures',0))==int(s.attrib.get('errors',0))==0 for s in suites)
    assert_frozen_files(ROOT,frozen)
    write_json(OUT/'validation.json',{'status':'passed','tests':count,'live_uvicorn_passed':True,'legacy_files_unchanged':len(frozen),'startup_verified_inputs':checked,'test_labels_read':False,'scientific_test_re_evaluated':False,'frontend_developed':False})
    titles=['backend-architecture','model-loading','API-reference','gene-query-acceptance','network-acceptance','prediction-acceptance','CPU-runtime','automated-tests','known-limitations','stage8-completion']
    texts=[
        'FastAPI lifespan在启动时加载Studio；main.py为HTTP适配，schemas/contracts.py定义Pydantic请求/响应，services/studio.py管理模型、基因、图和解释缓存，core/config.py定位项目和CORS。模块按当前规模集中组织，未添加无必要的框架。同步路由在线程池执行，模型推理由锁串行化。',
        '已核对固定2000节点、19维对照描述和冻结Scaler；不重算SVD/HVG/图。五个artifacts/stage6/full_signed-seed*.pt在启动加载，seed为17/29/43/71/101；eval+inference_mode，CPU线程4。源代码和推理输入SHA核验，训练缓存不作为部署依赖。Mean-response复用旧joblib。',
        '完整API和请求示例见backend/README.md及本目录openapi.json。支持health、genes搜索/详情、network完整图/邻居、predict、models、explanations和reports/performance。提供/docs与/redoc；未知目标404、歧义409、参数422。',
        '验收名称/Ensembl搜索、分页、全零特征、19维字段和统计。搜索范围是正式面板，返回in_panel=true；不伪造面板外基因注释。近似匹配仅用于搜索，预测只接受精确ID或原/标准符号。',
        '完整图2000节点、4596无向边各一次，其中679负边。节点顺序严格对齐panel，边系数正负保留；限量时端点必须存在于返回节点。邻居分别按正/负返回，并按绝对相关排序。没有虚构空间坐标或因果方向。',
        '真实CPU输出2000维，ensemble为五checkpoint向量算术平均，single可指定五种子之一。测试与独立离线前向逐元素对齐，Top20从原始输出计算，严格区分正负。全零目标和孤立目标警告正常。保存一份ARID1A实际HTTP响应到example-real-api-response.json。该集成部署方式未进行新的科研性能评价，不能将五种子宏指标平均称为集成性能。',
        json.dumps(json.loads((OUT/'cpu-runtime.json').read_text(encoding='utf-8')),ensure_ascii=False,indent=2),
        f'{count}项实际自动化测试通过，原始JUnit见tests.xml。包含并发一致性、不重复加载、模型与均值/排名对齐及禁止读取测试/表达归档的审计钩子。另以真实Uvicorn进程进行health和predict检查，见live-http.json。测试工具有Starlette关于httpx后续迁移的弃用提示，不影响当前验收；未修改科研环境依赖。',
        '本地科研演示用途，无认证、数据库历史记录或跨进程调度。Ridge/MLP/其他消融仅展示旧性能，realtime_inference=false；Full与Mean-response提供实时推理。五种子平均不是实测集成性能，分歧也不构成校准置信区间。GNN未超过Mean-response；四个全零特征不可区分。旧测试真值继续禁止访问；本阶段授权的是产品推理，不是重新科研评价。Linux安装方式提供但未实测。接口返回原始浮点值，不自动持久化用户预测；本次验收样例保留完整向量。',
        f'阶段8完成：模型、静态基因/图、已有解释和性能可由真实HTTP API调用。{count}项测试及真实Uvicorn烟雾测试通过；{len(frozen)}个旧文件哈希未变。无训练、参数调整、图修改、前端或测试重评价。服务已在验收后停止，等待用户检查；启动方法见backend/README.md。'
    ]
    for i,(title,text) in enumerate(zip(titles,texts),1):(OUT/f'{i:02d}-{title}.md').write_text('# '+title+'\n\n'+text+'\n',encoding='utf-8')
    (OUT/'README.md').write_text('# 阶段8验收报告\n\n'+'\n'.join(f'- [{i:02d}-{name}.md]({i:02d}-{name}.md)' for i,name in enumerate(titles,1))+'\n\n启动与API用法见../../backend/README.md。复现：后端环境运行pytest backend/tests，再运行backend/verify_runtime.py。',encoding='utf-8')
    paths=[p for p in OUT.rglob('*') if p.is_file() and p.name!='artifact-sha256.json']
    paths += [p for p in (ROOT/'backend').rglob('*.py') if '.venv' not in p.parts]
    paths += [ROOT/'backend/requirements.txt',ROOT/'backend/README.md']
    write_json(OUT/'artifact-sha256.json',{p.relative_to(ROOT).as_posix():file_sha256(p) for p in sorted(paths)})
    print({'status':'passed','tests':count,'legacy_unchanged':len(frozen),'runtime':monitor.result})

if __name__=='__main__':main()
