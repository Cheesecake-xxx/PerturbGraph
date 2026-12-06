# PerturbGraph · Virtual Cell Studio

**基于真实单细胞CRISPRa数据、带符号共表达图与自主CPU模型的交互式科研软件。** 从数据审计、模型研究到真实FastAPI推理和React三维界面均已完成。GNN没有超过Mean-response，项目保留负结果与全部证据。

![真实应用首页](reports/final/screenshots/overview.png)

## 背景与目标

研究对某一目标基因进行CRISPRa干预后的条件平均表达响应。重点是目标级未见扰动泛化、严谨的数据边界和可运行科研软件；不是第三方AI接口包装，也不把预测称为实验验证或因果证明。

## 核心功能

- Overview：真实2000基因面板、4596边、5665参数、API/CPU状态。
- Gene Network：实例化3D节点、带符号边、搜索/拾取/邻居高亮、旋转缩放平移。
- Simulator：冻结五种子均值、单种子和Mean-response CPU推理，2000维原值与Top20。
- Expression Analysis：热图、方向柱图、分布、筛选排序、原值CSV。
- Model Center：架构、真实验证/测试指标、阶段7已有解释及unavailable状态。

## 技术栈与架构

Python3.12 / PyTorch CPU / AnnData / Scanpy / NumPy / SciPy / sklearn；FastAPI / Pydantic / Uvicorn；React / TypeScript / Vite / Three.js / ECharts。

```mermaid
flowchart LR
 Browser[React / Three.js] -->|HTTP JSON| API[FastAPI]
 API --> Graph[固定基因特征与稀疏图]
 API --> Models[冻结CPU模型]
 API --> Reports[已保存性能与解释]
 Models --> Response[2000维原尺度预测]
 Response --> Browser
```

## AI模型与真实结果

19维对照特征→32维编码→单层Signed GraphSAGE（self/正/负独立加权）→广播16维全局目标条件→共享48→32→1解码。没有目标ID embedding。五个Full checkpoint种子17/29/43/71/101，全部保留。训练单位为73个目标，不是2000个独立节点样本。

| 冻结模型 | 验证MAE | 最终测试MAE |
| --- | ---: | ---: |
| Zero-effect | 0.036408 | 0.037717 |
| Mean-response | 0.030056 | 0.033154 |
| Ridge | 0.030185 | 0.033301 |
| MLP | 0.030426 | 0.033649 |
| Full Signed GraphSAGE | 0.032513 | 0.035721 |
| No-Graph | 0.032647 | 0.035667 |
| Positive-only | 0.032818 | 0.036039 |

图模型为五个单模型指标均值，**不是部署集成的实测性能**。部署策略是五向量均值，没有新增集成测试成绩。完整四指标、种子SD、逐目标预测与误差见[最终科研评估](reports/stage6B/README.md)。测试15目标已永久退出开发，不能据此调参或重选种子。

## 数据来源与许可

[Norman等 Science 2019](https://doi.org/10.1126/science.aax4438)，K562 CRISPRa；[scPerturb v1.4固定记录](https://doi.org/10.5281/zenodo.13350497)，数据汇编CC BY4.0，保留原作者与scPerturb引用。原始111445×33694，正式QC后54243×2000，104单目标按73/16/15固定划分。图只有候选共表达关联，不是已验证调控网络。详见[data-description](docs/data-description.md)。

## 目录

```text
src/perturbgraph/    科研模型、预处理、训练、评价接口
backend/            真实CPU推理服务、请求模型、测试
frontend/           React/Three.js七页面、组件与浏览器验收
configs/            冻结阶段配置
scripts/            复现脚本及完整系统启动器
artifacts/          本地模型及delivery运行制品包（Git忽略）
data/               原始/过程/正式数据（大型内容Git忽略）
reports/stage*/     历史科研及软件验收记录
reports/final/      最终报告、截图、启动/性能证据、清单
docs/               架构、数据、模型、API与用户指南
```

## 环境配置与制品恢复

源码之外必须同时交接本地运行制品。`artifacts/delivery/runtime-assets.zip`包含面板、图、特征、Scaler、五个Full权重、Mean-response和所需元数据，不含原始h5ad或测试真值。按[制品清单](reports/final/runtime-assets-manifest.json)恢复到项目根目录，不覆盖不同版本的正式产物。只有Git源码不能直接完成推理。

```powershell
conda env create -f environments/environment.yml
conda activate perturbgraph-cpu
python -m venv --system-site-packages backend/.venv
./backend/.venv/Scripts/python.exe -m pip install -r backend/requirements.txt
cd frontend
npm ci
cd ..
```

本机环境已配置，无需再次安装。后端虚拟环境继承独立perturbgraph-cpu，不改Anaconda base。Node24实测；各阶段实际锁定依赖与backend requirements-lock、frontend package-lock均保留。Linux命令使用backend/.venv/bin/python，未完成Linux实机验收。

## 完整启动

**一个终端方式（项目根目录）：**

```powershell
./backend/.venv/Scripts/python.exe scripts/run_system.py
```

等待backend/frontend ready后访问 **http://127.0.0.1:5173**。Ctrl+C停止启动器创建的服务；端口8000/5173被占用时明确报错，不会杀其他应用。此方式直接调用本地Vite，避开本机损坏的npm包装脚本。

**两个终端方式：**

```powershell
# 终端一，项目根目录
./backend/.venv/Scripts/python.exe -m uvicorn app.main:app --app-dir backend --host 127.0.0.1 --port 8000
```

```powershell
# 终端二，项目根目录开始
cd frontend
npm run dev
# 若本机npm包装器异常，替换为：node node_modules/vite/bin/vite.js
```

前端API默认8000，VITE_API_BASE_URL可在frontend/.env.local配置；后端CORS默认支持5173。接口文档 http://127.0.0.1:8000/docs 。[详细启动与操作](docs/user-guide.md)。

## 使用与演示

首页确认连接→网络搜索ARID1A→模拟器Predict→查看热图/表格/CSV→点击基因详情→模型中心切验证/测试并查看PTPN13已有解释。FOXF1用于展示零特征警告。刷新会清空未保存的会话；显式保存的预测/比较和集合可从分析工作区恢复，后端仍无需历史接口。[现场演示指南](reports/final/demo-guide.md)。

![真实三维网络](reports/final/screenshots/network.png)
![真实预测分析](reports/final/screenshots/analysis.png)

## 验收与证据

后端18测试、前端6测试、2条真实浏览器完整流程和生产构建的最终记录位于reports/final。资源数据来自真实进程内采样和HTTP，不用启动器RSS冒充服务内存。五分钟连续推理只是短时稳定性筛查，不代表无任何长期泄漏。详见[最终报告索引](reports/final/README.md)。

```powershell
./backend/.venv/Scripts/python.exe -m pytest backend/tests -q
cd frontend
npm test
npm run build
```

科研训练和最终测试脚本保留为历史复现证据，**不要为启动软件运行它们**；尤其不得再次执行最终测试进行模型开发。

## 已知限制

GNN未超均值基线；共表达不等于因果；四个全零特征目标不可区分。仅支持固定K562/CRISPRa/面板，不用于临床。有浏览器IndexedDB本地历史，无身份认证、跨设备同步或公网服务保障。需WebGL，低端设备可较慢，Three/ECharts懒加载chunk仍有体积提示。种子分歧不构成校准置信区间。详见[局限](docs/known-limitations.md)、[模型卡](reports/stage7/07-model-card.md)、[测试退休约束](docs/TEST_SET_RETIRED.md)。

## 文档与历史

[系统架构](docs/system-architecture.md) · [模型](docs/model-description.md) · [数据](docs/data-description.md) · [API](docs/api-guide.md) · [用户指南](docs/user-guide.md) · [课程报告](reports/final/course-report.md)。历史索引保留在reports/stage2、stage3、stage4、stage4_5、stage5、stage6、stage6B、stage7、stage8、stage9；阶段0方案来自会话，阶段1由环境记录和data-audit承接，无伪造缺失报告。

本次只做本地版本控制，不创建远程仓库或公开上传。大型数据、模型、缓存、临时日志不纳入Git；历史正式实验制品仍保留本地。数据许可不自动替代项目源码许可，若未来公开发布，应另行确认源码许可与作者信息。

## 阶段11：交互式科研工作台

保留原五页并增加双目标预测比较与个人分析工作区。网络支持1/2/3跳、BFS最短关联路径、符号/强度/度数过滤；预测响应可着色映射到网络。表达分析支持幅度、方向、搜索、TopK、集合热图与原值CSV。双目标采用相同配置顺序调用真实单基因模型，按正式ID对齐并展示A-B、相关性和TopK重叠；不宣称联合扰动。

IndexedDB保存原始响应、模型信息、筛选设置、备注、选中基因和集合。保存后可搜索/打开/删除并导出JSON/CSV；仅本浏览器/origin有效，无云同步或JSON导入。中英文和通俗帮助继续可用。

[阶段11报告](reports/stage11/README.md) · [完整操作指南](reports/stage11/user-guide.md)。新增功能18项单元测试、4条真实浏览器流程及类型/生产构建验证；原阶段10的验收记录继续保留供追溯。科学结论没有改变。
