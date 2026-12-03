"""Frontend acceptance evidence; no model inference, training or test labels."""
from pathlib import Path
import json,subprocess,time,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.evaluation.holdout import file_sha256,assert_frozen_files,write_json
OUT=ROOT/'reports/stage9'
NPM='D:/node-v24.17.0-win-x64/node-v24.17.0-win-x64/node_modules/npm/bin/npm-cli.js'

def main():
    frozen=json.loads((ROOT/'reports/stage8/legacy-sha256.json').read_text(encoding='utf-8'))
    frozen.update(json.loads((ROOT/'reports/stage8/artifact-sha256.json').read_text(encoding='utf-8')))
    assert_frozen_files(ROOT,frozen)
    write_json(OUT/'protected-artifacts-sha256.json',frozen)
    tasks=[('unit',['test','--','--reporter=json','--outputFile=../reports/stage9/unit-results.json']),('build',['run','build'])]
    task_results=[]
    for name,args in tasks:
        start=time.perf_counter()
        with (OUT/f'{name}.log').open('w',encoding='utf-8') as log:
            result=subprocess.run(['D:/nodejs/node.exe',NPM,*args],cwd=ROOT/'frontend',stdout=log,stderr=subprocess.STDOUT)
        assert result.returncode==0,name
        task_results.append({'task':name,'exit_code':result.returncode,'seconds':time.perf_counter()-start})
    unit=json.loads((OUT/'unit-results.json').read_text(encoding='utf-8'))
    browser=json.loads((OUT/'playwright-results.json').read_text(encoding='utf-8'))
    assert unit['numPassedTests']==6 and unit['numFailedTests']==0
    assert browser['stats']['expected']==2 and browser['stats']['unexpected']==0
    runtime=json.loads((OUT/'network-runtime.json').read_text(encoding='utf-8'))
    assert runtime['nodes']==2000 and runtime['drawCalls']<=4
    lock=json.loads((ROOT/'frontend/package-lock.json').read_text(encoding='utf-8'))
    versions={name:lock['packages']['node_modules/'+name]['version'] for name in ['react','react-dom','vite','typescript','three','echarts','vitest','@playwright/test']}
    write_json(OUT/'dependency-versions.json',versions)
    write_json(OUT/'validation.json',{'status':'passed','unit_tests':6,'real_browser_flows':2,'production_build':True,'node_instance_count':runtime['nodes'],'draw_calls':runtime['drawCalls'],'browser_interval_render_frames':runtime['renderedFrames'],'browser_interval_ms':runtime['intervalMs'],'old_files_unchanged':len(frozen),'test_response_evaluation':False,'API_data_fabricated':False,'tasks':task_results})
    titles=['frontend-architecture','UI-design','3D-network','AI-simulator','expression-analysis','model-center','API-integration','acceptance-tests','performance-limitations','stage9-completion']
    texts=[
        'React + TypeScript + Vite。App统一管理导航、静态API数据、目标与当前预测；services/api统一fetch、30秒超时与网络Promise缓存；components含基因搜索/详情、Three.js网络与ECharts封装；pages含分析/模型中心。按实际规模组织，只有前端请求后端，不访问科研文件、权重或h5ad。版本见dependency-versions.json和package-lock.json。',
        '深蓝黑背景、青/紫强调色、固定侧栏、顶部状态、分层卡片；现代科研工作台而非CRUD后台。Overview采用真实统计卡、真实图预览和诚实研究结论。桌面1440、平板950、窄屏390实测无横向页面溢出；移动侧栏可收起，图表和数据表自适应。系统字体无外部字体依赖，支持reduced-motion。截图见overview.png、mobile.png、model-center.png。',
        'GET /api/network只加载一次并在会话缓存。2000节点InstancedMesh，正负边各一组BufferGeometry LineSegments，选中关联高亮额外一组；节点大小来自真实度数。OrbitControls支持旋转缩放平移；Raycaster返回instanceId映射正式基因顺序，真实点击已验收。按绝对相关查询真实邻居，支持正负边显示和reset。确定性Fibonacci球仅作布局，绝非细胞空间或相关强度距离。离页释放几何、材质、观察器、控件和renderer。\n\n运行观测：'+json.dumps(runtime,ensure_ascii=False)+'。无头Edge环境中观测帧数不作为所有设备FPS保证。WebGL失败显示明确错误，仍可搜索/查看邻居。',
        '真实POST /api/predict。默认五种子Full均值；可指定single种子、或Mean-response(single)。请求无自行扩展的扰动类型；目标仅来自真实面板搜索。运行状态和耗时来自HTTP/后端；按钮防重复提交，失败可重试。显示原2000向量及三种Top20、目标/模型/模式、原始警告和表达尺度。零特征FOXF1警告实测；切换目标后旧结果明确标识。没有假预测或科研再评价。',
        '只使用当前实际预测：全2000热图保留面板序；正负Top20柱图、30箱直方图、全量原值表；按绝对/正向/负向排序，可筛选、分页、点击基因详情。CSV保持原始JSON数值，浏览器已检查2001行和首行原值一致。不生成p值或火山图；方向不是实验确证上/下调。未预测时空状态引导真实模拟。刷新页面不持久化预测，不伪造历史记录。',
        'GET /api/models、/api/reports/performance、/api/explanations/{id}。显示七种模型原验证/最终测试指标、参数和训练范围；相关未定义不填零。明确Mean-response优于GNN，五单模型平均成绩不是部署集成实测。架构示意依据19→32、单层self/positive/negative、全局19→16、48→32→1共享解码。解释区区分全局验证敏感性和局部产物；PTPN13已有分支解释、ARID1A unavailable均实际验证，不生成测试解释。',
        '已逐项阅读backend/app/main.py与schemas/contracts.py，字段完全依照实际OpenAPI。默认API基址8000，VITE_API_BASE_URL可覆盖。实际Edge流程访问本地FastAPI，并验证返回2000维及部署模式；后端未修改。30秒超时、HTTP错误详情、首次连接失败、健康轮询断线、数据空状态和模型警告均有界面处理。网络成功后缓存避免重复请求；搜索独立分页/防旧响应覆盖。',
        '6项工具/API单元测试通过，2条真实浏览器长流程通过。覆盖首页真实2000节点、搜索详情、3D点击/旋转缩放/显隐/reset、一次网络获取、FOXF1真实集成、单种子29、Mean-response、全部分析图、原值CSV、模型测试MAE0.033154展示、PTPN13真实解释与ARID1A unavailable、手机/平板布局。另一流程中止API请求验证错误与retry。页面无运行时异常。原始记录unit-results.json、playwright-results.json，构建日志build.log，截图为真实应用。首次浏览器启动被沙箱/临时目录问题阻止，未算通过；隔离项目临时目录并在授权环境启动后完成真实验收。',
        '图和图表按需加载；初始主JS约246kB（构建精确大小见build.log），Three.js与ECharts分别约563/568kB，Vite保留>500kB提示，不隐藏警告。图绘制像素比≤1.5、约30fps节奏；本机headless实测见network-runtime.json，未承诺60fps或所有GPU兼容。后端为同步CPU锁调度，本阶段未改服务性能。只支持现代WebGL浏览器；Linux和Safari未实机验证。没有持久历史/用户认证/跨会话比较，后端也未提供对应API。本阶段未进入阶段10。',
        f'阶段9完成：五页面全部连接真实API，生产构建、6个单元测试和2条浏览器端到端流程通过。已保存UI截图、原始测试结果、版本、3D运行观测及源码/产物哈希。{len(frozen)}个受保护旧文件SHA256未变；没有修改模型、训练代码、正式数据、图或后端，没有重新科研测试。本阶段结束，停止等待检查。启动步骤见frontend/README.md与项目README。'
    ]
    for i,(title,text) in enumerate(zip(titles,texts),1):(OUT/f'{i:02d}-{title}.md').write_text('# '+title+'\n\n'+text+'\n',encoding='utf-8')
    (OUT/'README.md').write_text('# 阶段9报告索引\n\n'+'\n'.join(f'- [{i:02d}-{name}.md]({i:02d}-{name}.md)' for i,name in enumerate(titles,1))+'\n\n界面截图与所有数字均来自真实API；测试记录和生产构建日志在本目录。前后端启动见../../frontend/README.md。',encoding='utf-8')
    assert_frozen_files(ROOT,frozen)
    paths=[p for p in OUT.rglob('*') if p.is_file() and p.name!='artifact-sha256.json']
    paths += [p for p in (ROOT/'frontend').rglob('*') if p.is_file() and not any(part in ['node_modules','.tmp','.browsers','test-results','playwright-report','dist'] for part in p.relative_to(ROOT/'frontend').parts)]
    paths += [Path(__file__)]
    write_json(OUT/'artifact-sha256.json',{p.relative_to(ROOT).as_posix():file_sha256(p) for p in sorted(paths)})
    print({'status':'passed','unit_tests':6,'browser_flows':2,'old_files_unchanged':len(frozen),'reports':10})

if __name__=='__main__':main()
