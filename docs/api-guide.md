# API指南

服务127.0.0.1:8000，交互文档/docs、结构/openapi.json。GET /health；/api/genes?query=...；/api/genes/{id}；/api/network；/api/network/{id}/neighbors；/api/models；/api/explanations/{id}；/api/reports/performance。

POST /api/predict：默认`{"target_gene":"ARID1A"}`为五种子Full集成；单种子增加`"inference_mode":"single","seed":17`；Mean-response使用`"model_id":"mean_response","inference_mode":"single"`且不传seed。返回gene_ids与response同序2000维、三类Top20、warnings、尺度、耗时。404面板外基因，409歧义，422非法参数。解释unavailable不是推理失败，不生成新解释。详细契约见backend/README及真实OpenAPI。

不提供历史数据库、认证或公网部署。产品推理可以接受面板中历史测试目标身份，但不能读取其真值或借指标调参。
