# 从零启动与使用

已配置本机：项目根目录运行`backend\.venv\Scripts\python.exe scripts/run_system.py`，等待backend和frontend ready后访问http://127.0.0.1:5173。Ctrl+C停止该启动器创建的两个服务，不会杀其他项目。端口被占用时先停止旧项目终端；不要重复开服务。

分开启动也可：终端一`backend\.venv\Scripts\python.exe -m uvicorn app.main:app --app-dir backend --host 127.0.0.1 --port 8000`；终端二进入frontend后`npm run dev`。npm损坏可直接`node node_modules/vite/bin/vite.js`，绕过npm包装器。

新环境：Conda按environments/environment.yml创建perturbgraph-cpu；激活后`python -m venv --system-site-packages backend/.venv`，用其Python安装backend/requirements.txt；Node24下在frontend执行npm ci。只有源码不足以推理，需同时交接artifacts/delivery/runtime-assets.zip并在项目根目录恢复同路径文件，清单见reports/final/runtime-assets-manifest.json。不要把个人本机.venv或node_modules复制到另一系统。Linux用backend/.venv/bin/python，相应平台未实机验收。

使用顺序：Overview核对API状态→Gene Network搜索/点击/查看邻居→Simulator选择ARID1A并Predict→Expression Analysis热图/表格/CSV→Model Center查看诚实指标和PTPN13已有解释。FOXF1可展示零特征警告。页面刷新当前预测清空，这是内存会话设计；路由哈希仍保留。详见最终演示指南。

## 界面语言

右上角“语言 / Language”选择 English 或中文，立即应用于所有页面并记住偏好。切换保留当前预测；刷新页面保留语言，但当前预测仍按原有会话规则清空。基因标识、科研数值和 CSV 原始数据保持不变。

## 看不懂数字或模块时

标题、数据卡和指标旁的问号提供通俗解释：鼠标悬停或用 Tab 聚焦即可阅读，点击可固定，按 Esc 或点击其他地方关闭。触屏可直接点击。说明跟随中英文切换。

例如：面板基因解释当前 2000 个基因的范围；热图解释每格和颜色；MAE/RMSE 解释误差大小及“越小越好”；相关系数解释趋势/排序；模型卡说明基线、完整模型及消融的区别。预测值不是百分比，解释也不代表实验验证或生物学因果。

## 阶段11交互式工作台

网络路径、响应映射、双目标比较、集合与本地保存的完整步骤见[新版操作指南](../reports/stage11/user-guide.md)。当前共七个页面。未保存的会话刷新会清空；显式保存的记录在分析工作区恢复。
