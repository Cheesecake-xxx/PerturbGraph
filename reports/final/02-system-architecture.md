# system-architecture

见docs/system-architecture.md及源码目录。客户端仅HTTP访问API；FastAPI启动缓存模型/数据并串行化CPU推理；前端InstancedMesh、正负线段、图表与当前预测共用真实数据。科研模块不参与服务启动训练。
