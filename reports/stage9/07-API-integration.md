# API-integration

已逐项阅读backend/app/main.py与schemas/contracts.py，字段完全依照实际OpenAPI。默认API基址8000，VITE_API_BASE_URL可覆盖。实际Edge流程访问本地FastAPI，并验证返回2000维及部署模式；后端未修改。30秒超时、HTTP错误详情、首次连接失败、健康轮询断线、数据空状态和模型警告均有界面处理。网络成功后缓存避免重复请求；搜索独立分页/防旧响应覆盖。
