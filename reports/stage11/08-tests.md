# 自动化测试

18项前端单元测试覆盖旧功能、双语/帮助，以及新增BFS、k-hop、符号/阈值过滤、ID对齐、差值、TopK集合、方向和邻域交并比、Pearson/Spearman并列/常数/非法值、表达过滤原值。合成数据仅在独立.test文件中。

真实浏览器主流程使用正式API：读取2000节点/4596边；验证真实2-hop集合、真实一条边路径、筛选前后canvas对象相同；以ARID1A执行真实单目标推理；筛选12基因并保存集合/单目标分析；刷新载入结果而不推理；顺序执行ARID1A与FOXF1比较；核验2000基因CSV原值和A-B；保存与恢复比较；响应来源B、响应阈值不增加推理请求；网络到表达行定位；删除测试记录/集合；390px比较页无水平溢出。三个既有浏览器回归检查双语、帮助、CSV和断网提示。

运行：frontend中执行 `npm test`、`npm run build`；两个服务启动后执行 `npx playwright test --config playwright.stage11.config.ts` 和 `npx playwright test --config playwright.stage11-regression.config.ts`。结果分别保存在当前目录frontend-unit.json、browser-results.json、regression-results.json，不用新结果覆盖阶段0～10正式报告。首次真实流程失败原因为多搜索框测试点错结果，修正为容器内定位后通过；没有通过删功能绕过问题。
