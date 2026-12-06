# 中英文切换功能验收

增加 React Context 全局语言状态与本地中文词典，无新增运行依赖；默认保持英文，右上角可选择中文，语言偏好保存到 localStorage。document.lang 和页面标题同步更新，翻译缺失时显示原文。

已覆盖总览、基因网络、扰动模拟器、表达分析、模型中心及共用查询组件。后端模型、图、特征、响应数值与 CSV 格式均不修改。切换语言保留当前会话结果、已选目标与网络场景；不触发新的预测请求。

实际验收：9 项前端单元测试通过（含原有 6 项、语言专项 3 项），2 条双语浏览器流程通过；TypeScript 检查与生产构建通过。浏览器使用真实本地 API 和 FOXF1 五种子预测，检查 2000 维输出、警告翻译、切换前后结果保留、中文 CSV 与 API 原始值一致、16/15 目标已有指标仅展示、PTPN13 已保存解释、刷新后语言恢复、390px 窄屏和断网错误提示。未重新评价测试集。

截图：chinese-analysis.png。浏览器命令：在 frontend 运行 `npx playwright test --config playwright.language.config.ts`；单元测试：`npm test`；生产检查：`npm run build`。大体积 Three.js/ECharts 懒加载块警告沿用现状，不阻塞构建。
