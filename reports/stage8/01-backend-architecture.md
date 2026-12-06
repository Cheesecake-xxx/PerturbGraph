# backend-architecture

FastAPI lifespan在启动时加载Studio；main.py为HTTP适配，schemas/contracts.py定义Pydantic请求/响应，services/studio.py管理模型、基因、图和解释缓存，core/config.py定位项目和CORS。模块按当前规模集中组织，未添加无必要的框架。同步路由在线程池执行，模型推理由锁串行化。
