# PerturbGraph CPU API

在项目根目录运行（Windows；首次创建环境后安装依赖）：

```powershell
& 'D:\anacondause\envs\perturbgraph-cpu\python.exe' -m venv --system-site-packages backend/.venv
& '.\backend\.venv\Scripts\python.exe' -m pip install -r backend/requirements.txt
& '.\backend\.venv\Scripts\python.exe' -m uvicorn app.main:app --app-dir backend --host 127.0.0.1 --port 8000 --reload
```

Linux使用现有CPU科研Python运行`python -m venv --system-site-packages backend/.venv`，后续命令使用`backend/.venv/bin/python`。本次实测Windows；Linux未实机验证。不修改Anaconda base或原科研环境。依赖实际版本见reports/stage8/dependency-versions.json。

requirements-lock.txt记录本次后端环境新增包的精确版本，可替代requirements.txt用于复现；CPU科研依赖仍由原environments/配置管理。启动加载使用FastAPI官方的[Lifespan机制](https://fastapi.tiangolo.com/advanced/events/)。

也可进入backend目录后执行`.venv\Scripts\python -m uvicorn app.main:app --reload`。无需额外设置PYTHONPATH，main.py从自身位置定位项目src和数据。

服务地址：http://127.0.0.1:8000；Swagger文档：http://127.0.0.1:8000/docs；OpenAPI：http://127.0.0.1:8000/openapi.json；ReDoc：http://127.0.0.1:8000/redoc。

启动时校验冻结文件SHA256、加载固定面板、19维特征/Scaler、稀疏图、五个Full checkpoint和Mean-response。缺失或校验失败会终止启动，避免提供部分或伪造推理。所有操作在CPU；模型eval，推理inference_mode，使用锁串行化模型计算，HTTP处理在线程池进行。每进程仅加载一次，建议本地单worker。每次请求输出原尺度浮点预测，不裁剪或再归一。

| 接口 | 作用 |
| --- | --- |
| GET /health | 加载状态与CPU设备 |
| GET /api/genes?query=FOXF1&page=1&page_size=25 | 面板内子串/近似名称、ID搜索与分页 |
| GET /api/genes/{gene_id} | 实际统计、19维原始及标准化特征、正负度数 |
| GET /api/network?node_limit=2000&edge_limit=4596 | 固定顺序节点、无向边各一次；限制时只保留端点都在子集内的边 |
| GET /api/network/{gene_id}/neighbors | 正负邻居，按绝对相关强度排序 |
| POST /api/predict | 默认五种子均值或单种子/Mean-response |
| GET /api/models | 七种模型历史结果、实时能力、参数与架构信息 |
| GET /api/explanations/{gene_id} | 读取阶段7已有结果，无数据时unavailable |
| GET /api/reports/performance | 原有验证和测试汇总，只读展示 |

```json
{"target_gene":"ARID1A"}
```

默认model_id=full_signed，inference_mode=ensemble。单种子请求：

```json
{"target_gene":"ARID1A","model_id":"full_signed","inference_mode":"single","seed":17}
```

Mean-response请求：

```json
{"target_gene":"ARID1A","model_id":"mean_response","inference_mode":"single"}
```

响应的gene_ids和response严格对应2000基因原顺序；top_absolute按绝对变化排序，top_positive严格>0，top_negative严格<0（最负优先），最多各20。种子仅允许17/29/43/71/101；不能根据测试表现切换默认种子。未知基因404，歧义符号409，非法参数422。预测仅支持精确面板ID或原/标准基因名，模糊搜索结果不会自动替换预测目标。

搜索目录仅覆盖正式2000面板，因此每个匹配项in_panel=true，不伪称具有完整基因组检索能力。边保留原signed correlation，邻居不是调控方向，也不提供真实细胞内三维坐标。

本阶段授权产品推理可接受任一正式面板目标，包括历史测试目标身份；这不允许读取测试真值、评价指标回馈调参或重新科研测试。原科研CLI封存限制保持不变。自动化验收使用训练/验证目标，不评价历史测试响应。

五种子集成是部署策略，阶段6B五种子指标均值不是该集成的实测性能；服务不会计算集成测试指标。模型没有超过Mean-response，所有预测返回此警告。FOXF1/HOXA13/MAP2K6/PTPN13返回输入不可区分警告。没有现成局部解释时不生成解释；全局验证特征敏感性不能当作每个目标的局部因果贡献。

CORS默认允许localhost:5173和127.0.0.1:5173，可用环境变量PERTURBGRAPH_CORS覆盖逗号分隔来源。当前只面向本地科研演示，无认证、跨进程队列或公网部署配置。日志记录路径、状态、请求ID、模型/种子、目标ID和耗时，不记录完整响应矩阵。

测试：

```powershell
& '.\backend\.venv\Scripts\python.exe' -m pytest backend/tests -q --junitxml=reports/stage8/tests.xml
```
