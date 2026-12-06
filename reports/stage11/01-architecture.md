# 阶段11 总体架构与设计

在原 React/TypeScript/Three.js/ECharts 栈上增加两个工作区，保留原五页、中英文与通俗帮助。阶段11.1 图算法和可视化→11.2 共享结果与网络联动→11.3 双目标比较→11.4 表达筛选和响应着色→11.5 IndexedDB→11.6 验收，按顺序落地。各阶段运行类型检查或单元测试，再以真实 API 完成跨模块验证。

`state/Workspace.tsx` 使用 React Context 共享单目标响应、比较响应对、比较K、当前目标/选中基因、表达筛选、网络筛选、活动集合。没有引入新运行依赖。`App.tsx` 保留哈希路由；新页面按需加载。`api.ts` 沿用网络 Promise 缓存、超时及原有API。`services/workspace-store.ts` 提供仅本机 IndexedDB 事务。

后端代码、接口、冻结模型、特征、面板和正式图均未修改。406个既有受保护科研文件的哈希一致，见 protected-artifacts.json。此增强没有模型训练或科研评估。源码基于本地提交 a6b8de9 并包含此前双语/帮助及本阶段工作区改动；当前文件哈希见 artifact-sha256.json。
