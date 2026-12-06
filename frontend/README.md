# PerturbGraph · Virtual Cell Studio

React、TypeScript、Vite、Three.js、ECharts。本模块只访问阶段8 HTTP API，不读取任何本地科研数据或权重。所有页面均无演示预测。版本固定于package.json和package-lock.json。

第一终端，在项目根目录启动真实后端：

```powershell
.\backend\.venv\Scripts\python.exe -m uvicorn app.main:app --app-dir backend --host 127.0.0.1 --port 8000
```

第二终端：

```powershell
cd frontend
npm ci
npm run dev
```

第三步，访问 http://127.0.0.1:5173 。接口文档 http://127.0.0.1:8000/docs 。首次依赖安装后再次启动无需npm ci。Node需满足当前Vite要求，本次Node24.18.0实测。

本机npm.ps1路径配置损坏时，可在frontend目录使用已存在的CLI替代，不修改系统配置：

```powershell
node 'D:\node-v24.17.0-win-x64\node-v24.17.0-win-x64\node_modules\npm\bin\npm-cli.js' ci
node 'D:\node-v24.17.0-win-x64\node-v24.17.0-win-x64\node_modules\npm\bin\npm-cli.js' run dev
```

其他正常npm环境直接使用标准命令。默认API为http://127.0.0.1:8000；可复制.env.example为.env.local并设置VITE_API_BASE_URL，重启Vite生效。API基址应包含协议、不带/api后缀。生产构建`npm run build`产物在dist；生产环境仍需部署真实后端，并配置相应CORS来源，不应开放本地科研服务到公网。

模块：App.tsx管理导航及共享API数据；state/Workspace.tsx管理跨页面预测、比较、网络/表达筛选和活动集合；services/api.ts统一30秒超时、错误与网络缓存；components/genes提供搜索/详情；components/network使用2000实例化节点、正负批量线段、拾取及OrbitControls；pages提供表达分析和模型中心；utils/results.ts维护原值CSV和确定性布局。图表/3D按需加载，避免初始主包包含完整可视化库。

网络坐标是确定性Fibonacci球布局，未假设距离代表关联强度或细胞内空间；真实关系仅由API边表达。旋转：左拖，平移：右拖，缩放：滚轮；搜索/节点点击高亮邻居，可分别隐藏正/负边。WebGL不可用时显示错误并保留基因和邻居查询，不伪装为3D已加载。

预测支持后端现有Full五种子均值、单种子和Mean-response。2000维原始响应保持不变；表格、热图、直方图和CSV仅作展示，既不计算差异表达p值，也不重新评估模型。页面内存只保留最近一次当前预测，刷新即清空；后端不提供历史接口；当前由显式保存的IndexedDB分析记录提供真实本地历史。新选择目标后，旧结果清楚标记为上一目标结果。

模型中心如实展示Mean-response更优。五单模型指标均值不等于部署集成的实测指标。解释只读取阶段7产物，global feature effects不作为当前目标的局部归因，unavailable不生成替代数据。四个全零特征目标的原始警告直接显示。

测试：

```powershell
npm test
npm run build
# 两个服务都已启动时，使用本机Edge进行真实API验收：
npm run e2e
```

端到端测试需要Edge；使用隔离临时配置，不访问个人浏览器资料。在受限Codex环境下浏览器可能需要额外启动权限；普通终端可直接运行。可在frontend内先设置临时目录：`$env:TEMP="$PWD\.tmp"; $env:TMP=$env:TEMP; New-Item -ItemType Directory -Force .tmp`。单元测试中的合成小向量只用于工具函数测试，不会进入产品页面；浏览器流程直接访问真实FastAPI，仅断网用例拦截并中止请求。

已知限制：Three.js与ECharts各有一个大于500kB的压缩前懒加载chunk；首次加载和低端/软件WebGL仍可能较慢。已限像素比1.5和约30帧绘制节奏，释放离开页面的场景资源。支持现代桌面与窄屏，未承诺无WebGL设备支持。没有前端身份认证或云同步；阶段11使用IndexedDB本地历史，未改造后端部署。

## 中英文切换

页面右上角的“语言 / Language”可切换 English 和中文，覆盖五个页面的导航、操作提示、图表标题和模型警告。偏好保存在当前浏览器的 localStorage，刷新后恢复；切换本身不清空当前预测或触发新推理。刷新页面仍遵循原有行为，会清空仅保存在内存中的预测。

基因名称、Ensembl ID、模型名称、指标缩写、原始特征字段和 CSV 数值保持不变。英文文案作为翻译键；中文词典位于 `src/i18n/zh.json`，缺失翻译时显示原文，不对 API 原始结果做改写。未新增运行依赖。

专项浏览器验收（需前后端运行）：`npx playwright test --config playwright.language.config.ts`。包含真实推理后切换、图节点选择保留、CSV 一致性、偏好持久化、窄屏及断网提示检查。

## 模块与结果的通俗帮助

`src/components/help/Help.tsx` 为统一问号提示组件，54 类双语说明集中在 `help-copy.json`。涵盖五页主要卡片、统计数字、图例、预测变化、热图、指标、架构各步骤、基线/消融模型和已有解释。悬停/聚焦打开，点击固定，Esc/外部点击关闭；浮层通过 portal 显示并限制在视口内，避免被卡片或表格裁切。支持触屏，不改变 API、预测数值和模型。

`npm test` 包含帮助组件交互测试；`npx playwright test --config playwright.language.config.ts` 包含帮助交互与真实双语流程回归。

## 阶段11工作台

新增网络路径/过滤/响应映射、双目标比较、表达筛选与集合、IndexedDB历史，详见[阶段11指南](../reports/stage11/user-guide.md)。`playwright.stage11.config.ts`和`playwright.stage11-regression.config.ts`只把验收结果写入reports/stage11。
