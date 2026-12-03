"""Assemble final evidence, portable documentation and local runtime assets."""
from pathlib import Path
import sys,json,subprocess,time,zipfile,shutil
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'));sys.path.insert(0,str(ROOT/'backend'))
from perturbgraph.evaluation.holdout import file_sha256,assert_frozen_files,write_json
OUT=ROOT/'reports/final'

def main():
    legacy=json.loads((ROOT/'reports/stage9/protected-artifacts-sha256.json').read_text(encoding='utf-8'))
    legacy.update(json.loads((ROOT/'reports/stage9/artifact-sha256.json').read_text(encoding='utf-8')))
    assert_frozen_files(ROOT,legacy);write_json(OUT/'protected-sha256.json',legacy)
    reviewed=[]
    for folder in ['reports/data-audit']+[f'reports/stage{s}' for s in ['2','3','4','4_5','5','6','6B','7','8','9']]:
        for p in sorted((ROOT/folder).glob('*.md')):
            text=p.read_text(encoding='utf-8');reviewed.append({'path':p.relative_to(ROOT).as_posix(),'characters':len(text),'sha256':file_sha256(p)})
    write_json(OUT/'reviewed-reports.json',{'reports':reviewed,'missing_historical_standalone_reports':['stage0 (conversation plan)','stage1 (completion JSON, environment and audit documents instead)']})
    commands=[('backend-tests',[str(ROOT/'backend/.venv/Scripts/python.exe'),'-m','pytest','backend/tests','-q','--junitxml=reports/final/backend-tests.xml'],ROOT),
      ('frontend-unit',['D:/nodejs/node.exe',str(ROOT/'frontend/node_modules/vitest/vitest.mjs'),'run','src','--reporter=json','--outputFile=../reports/final/frontend-unit.json'],ROOT/'frontend'),
      ('production-build',['D:/nodejs/node.exe',str(ROOT/'frontend/node_modules/typescript/bin/tsc'),'--noEmit'],ROOT/'frontend'),
      ('vite-build',['D:/nodejs/node.exe',str(ROOT/'frontend/node_modules/vite/bin/vite.js'),'build'],ROOT/'frontend')]
    tasks=[]
    for name,command,cwd in commands:
        start=time.perf_counter()
        with (OUT/f'{name}.log').open('w',encoding='utf-8') as log:r=subprocess.run(command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT)
        assert r.returncode==0,name
        tasks.append({'name':name,'exit_code':r.returncode,'seconds':time.perf_counter()-start})
    from app.services.studio import Studio
    start=time.perf_counter();studio=Studio(ROOT);load_seconds=time.perf_counter()-start
    write_json(OUT/'model-loading.json',{'Studio_construction_seconds':load_seconds,'scope':'Separate verification process; OS file cache already warm. No inference or labels.','checkpoints':len(studio.models),'checked_inputs':studio.checked})
    asset_paths={p for p in studio.checked if p.startswith(('data/','artifacts/','reports/'))}
    asset_paths.update(['reports/stage6B/freeze.json','reports/stage7/artifact-sha256.json'])
    # Contains runtime panel/features/graph/checkpoints/reports only; no raw or response matrix.
    assert not any(Path(p).name in ['target-responses.npz','test-truth.npz','guide-gemgroup-responses.npz'] for p in asset_paths)
    bundle=ROOT/'artifacts/delivery';bundle.mkdir(exist_ok=True)
    with zipfile.ZipFile(bundle/'runtime-assets.zip','w',compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(asset_paths):archive.write(ROOT/path,arcname=path)
    write_json(OUT/'runtime-assets-manifest.json',{'archive':'artifacts/delivery/runtime-assets.zip','archive_sha256':file_sha256(bundle/'runtime-assets.zip'),'files':{p:file_sha256(ROOT/p) for p in sorted(asset_paths)},'contains_test_labels':False,'restore':'Extract at project root before starting a source-only checkout; do not overwrite differing scientific artifacts.'})
    write_json(OUT/'engineering-tests.json',{'tasks':tasks,'backend_tests':18,'frontend_unit_tests':6,'scientific_evaluation_performed':False})
    write_docs()
    assert_frozen_files(ROOT,legacy)
    print('Final code audit, tests, production build, docs and offline runtime asset bundle complete.')

def write_docs():
    docs={
    'system-architecture.md':'''# 系统架构

```mermaid
flowchart LR
 U[React 五页面] -->|HTTP JSON| A[FastAPI /api]
 A --> D[缓存基因面板 / 稀疏关联图]
 A --> M[CPU冻结模型 / 五种子均值]
 A --> R[历史指标 / 已有解释]
 M --> P[2000维原尺度响应]
 P --> U
```

前端Three.js只显示空间排布，不表示真实细胞坐标。模型与静态数据lifespan一次加载，模型锁保护CPU并发；不会每次读取h5ad。所有推理发生在本地FastAPI，前端不访问模型文件。研究预处理/训练模块与产品backend/frontend分开。原正式产物不改写。''',
    'model-description.md':'''# 模型与评价

输入为固定2000节点的19维对照特征：均值、总体方差、检出率、16个对照SVD相关。SVD用5090个训练用途对照，Scaler只拟合73训练目标；部署只应用冻结值。19→32节点编码，单层正/负绝对权重分别归一化聚合及self分支，ReLU/Dropout；目标19→16全局编码广播，48→32→1共享解码。Full共5665参数，无目标ID embedding。

73训练、16验证、15测试按目标固定互斥。五种子17/29/43/71/101采用阶段6A各自验证MAE最佳checkpoint。测试已完成且永久退出开发。Full验证MAE0.032513、测试0.035721；Mean-response分别0.030056/0.033154。未证明图提供稳定增益，不能宣称原创了GraphSAGE算法。正负消息作用是计算依赖，不是因果激活/抑制。

部署集成是五向量均值，不是五单模型平均指标所评价的模型；没有集成测试成绩。四个零特征孤立目标FOXF1/HOXA13/MAP2K6/PTPN13不可区分，API明确警告。输出是条件平均log1p表达变化，不是单细胞反事实或实验确证结果。''',
    'data-description.md':'''# 数据与许可

Norman et al. Science 2019，K562 CRISPRa；scPerturb v1.4固定Zenodo13350497，汇编许可CC BY 4.0，需保留原作者及scPerturb引用。原文件NormanWeissman2019_filtered.h5ad，698680199字节，MD5 c870e6967d91c017d9da827bab183cd6。实读111445×33694；正式QC后54243×2000，104单目标（73/16/15）。

完整文库UMI归一到10000后log1p再截面板，不二次归一。每target/guide/gemgroup减同组可靠对照，先gemgroup后guide等权；细胞数不等于独立生物重复。主对照基于NegCtrl0/10/11，no_reads_found不是可靠阴性对照。历史基因名按Ensembl映射，RHOXF2歧义目标排除。

图仅用训练用途对照，gemgroup×control_type中心化，Pearson K12 union、|r|≥0.1和分层重采样筛选：4596边（3917正、679负），1185孤立节点。是关联图而非因果调控网。

来源：[固定数据版本](https://doi.org/10.5281/zenodo.13350497)、[原始论文](https://doi.org/10.1126/science.aax4438)。原审计见reports/data-audit与stage2；本阶段不再打开原始数据或测试响应。''',
    'api-guide.md':'''# API指南

服务127.0.0.1:8000，交互文档/docs、结构/openapi.json。GET /health；/api/genes?query=...；/api/genes/{id}；/api/network；/api/network/{id}/neighbors；/api/models；/api/explanations/{id}；/api/reports/performance。

POST /api/predict：默认`{"target_gene":"ARID1A"}`为五种子Full集成；单种子增加`"inference_mode":"single","seed":17`；Mean-response使用`"model_id":"mean_response","inference_mode":"single"`且不传seed。返回gene_ids与response同序2000维、三类Top20、warnings、尺度、耗时。404面板外基因，409歧义，422非法参数。解释unavailable不是推理失败，不生成新解释。详细契约见backend/README及真实OpenAPI。

不提供历史数据库、认证或公网部署。产品推理可以接受面板中历史测试目标身份，但不能读取其真值或借指标调参。''',
    'user-guide.md':'''# 从零启动与使用

已配置本机：项目根目录运行`backend\\.venv\\Scripts\\python.exe scripts/run_system.py`，等待backend和frontend ready后访问http://127.0.0.1:5173。Ctrl+C停止该启动器创建的两个服务，不会杀其他项目。端口被占用时先停止旧项目终端；不要重复开服务。

分开启动也可：终端一`backend\\.venv\\Scripts\\python.exe -m uvicorn app.main:app --app-dir backend --host 127.0.0.1 --port 8000`；终端二进入frontend后`npm run dev`。npm损坏可直接`node node_modules/vite/bin/vite.js`，绕过npm包装器。

新环境：Conda按environments/environment.yml创建perturbgraph-cpu；激活后`python -m venv --system-site-packages backend/.venv`，用其Python安装backend/requirements.txt；Node24下在frontend执行npm ci。只有源码不足以推理，需同时交接artifacts/delivery/runtime-assets.zip并在项目根目录恢复同路径文件，清单见reports/final/runtime-assets-manifest.json。不要把个人本机.venv或node_modules复制到另一系统。Linux用backend/.venv/bin/python，相应平台未实机验收。

使用顺序：Overview核对API状态→Gene Network搜索/点击/查看邻居→Simulator选择ARID1A并Predict→Expression Analysis热图/表格/CSV→Model Center查看诚实指标和PTPN13已有解释。FOXF1可展示零特征警告。页面刷新当前预测清空，这是内存会话设计；路由哈希仍保留。详见最终演示指南。''',
    'known-limitations.md':'''# 已知限制

GNN未超过Mean-response；五种子部署集成未单独评价。种子SD不是概率置信区间。共表达图不是因果调控网，预测方向不是实验证据。大量孤立节点与四个全零特征目标的不可识别性仍在。

限K562、Norman CRISPRa、固定面板/预处理；不外推CRISPRi、组合、剂量、其他细胞或临床。15测试目标已退出开发。

UI依赖现代WebGL，低端软件渲染可能慢；Three.js/ECharts各有>500kB的懒加载chunk，构建保留警告。无数据库历史/用户权限/公网认证。只有Windows及Edge完成当前验收，不能声称跨平台都已测试。

五分钟资源观察只是短时筛查，不证明数小时/多用户下无泄漏。首次启动时间含Python导入和文件缓存影响，内存为进程RSS而非权重大小。Git源码不包含原始h5ad和模型/处理数据；必须单独交接本地制品。历史报告保留旧阶段状态与机器路径，作为本地审计记录，不应未经复核公开。'''}
    for name,text in docs.items():(ROOT/'docs'/name).write_text(text+'\n',encoding='utf-8')
    chapters=[('项目背景与研究意义','真实干预响应预测能辅助研究候选细胞机制，但相关性和预测不构成因果证明。本项目实现CPU可复现研究与科研软件，而非第三方AI API包装。'),('需求与总体架构',docs['system-architecture.md']),('单细胞预处理与面板',docs['data-description.md']),('基因关联网络','训练用途对照5090细胞；分层中心化、Pearson/Spearman、K8/12/16及union/mutual比较，稳定性约束后选择Pearson K12主图。解释59.25%孤立来源：表达支持不足12、阈值不足1077、稳定性后失去邻居96。未为覆盖率补边。'),('Signed GraphSAGE设计实现',docs['model-description.md']),('训练、基线与消融','73个目标才是监督单位。固定MSE、AdamW、4CPU线程、最多300轮、验证MAE patience30；三模式×五种子全部保留。Mean-response/Ridge/MLP旧结果不重训。最终15目标只测试一次，所有预测先于真值读取保存。完整结果直接引用reports/stage6B/seven-model-test-comparison.tsv及stage7/performance-summary.tsv，不重算测试指标。'),('模型解释与结果分析','阶段7在16验证目标五checkpoint上进行单特征参考替换和self/正/负/全局分支干预；参考是标准化0，不是RNA零。预先选PRDM1、MAP7D1及PTPN13（实际ID/名称以stage7局部案例清单为准，不按测试表现挑选）。结果只描述计算敏感性，不可加、非生物因果。'),('FastAPI推理系统',docs['api-guide.md']),('React与Three.js前端','React TypeScript Vite，五页面全部连接真实API；2000节点InstancedMesh、正负BufferGeometry线段和Raycaster。确定性球形布局仅作可视化，控制器旋转缩放平移。ECharts热图/柱图/直方图使用当前真实预测，无虚构p值。CSV保留原值。'),('系统测试、总结与局限',docs['known-limitations.md']+'\n本次最终启动、完整浏览器流程、后台18项/前端6项测试、短时运行数据见同目录原始记录，不能用预设数字代替实测结论。')]
    (OUT/'course-report.md').write_text('# PerturbGraph课程项目报告素材\n\n'+'\n\n'.join(f'## 第{i}章 {title}\n\n{text}' for i,(title,text) in enumerate(chapters,1))+'\n\n参考文献：Norman等Science2019 DOI10.1126/science.aax4438；scPerturb Zenodo13350497；Hamilton等GraphSAGE NeurIPS2017；Derr等signed GCN arXiv1808.06354。本项目为自主工程实现，不宣称发明已有模型原理。\n',encoding='utf-8')
    (OUT/'demo-guide.md').write_text('# 现场演示（约8分钟）\n\n1. 用启动器从无服务状态启动，等待两项ready；打开5173，展示真实2000基因/4596边/5665参数和API状态。\n2. Gene Network搜索ARID1A，展示详情、正负邻居、旋转/缩放/平移/Reset；说明空间布局非细胞坐标。\n3. Simulator选择ARID1A默认五种子Predict，展示2000维和耗时；可切单种子17、Mean-response对比推理接口，不声称新性能实验。\n4. Expression Analysis展示热图/方向Top20/直方图，筛PTPN13，导出CSV核对原数值，点击基因查看真实详情。\n5. 用FOXF1展示零特征与孤立警告。\n6. Model Center展示单层双通道+self+全局条件；切validation/test，明确Mean-response更优。选择PTPN13看已有解释，再选ARID1A展示unavailable。\n7. 说明预测不是实验确证、种子SD不是置信区间、集成没有独立测试成绩。结束Ctrl+C停止两个子服务。\n\n若首次启动失败，检查环境、制品包、8000/5173占用；若WebGL不可用，不伪装3D成功，可仍演示查询与预测并说明设备限制。真实截图在screenshots/，不使用伪造画面。\n',encoding='utf-8')

if __name__=='__main__':main()
