# 系统架构

```mermaid
flowchart LR
 U[React 五页面] -->|HTTP JSON| A[FastAPI /api]
 A --> D[缓存基因面板 / 稀疏关联图]
 A --> M[CPU冻结模型 / 五种子均值]
 A --> R[历史指标 / 已有解释]
 M --> P[2000维原尺度响应]
 P --> U
```

前端Three.js只显示空间排布，不表示真实细胞坐标。模型与静态数据lifespan一次加载，模型锁保护CPU并发；不会每次读取h5ad。所有推理发生在本地FastAPI，前端不访问模型文件。研究预处理/训练模块与产品backend/frontend分开。原正式产物不改写。
