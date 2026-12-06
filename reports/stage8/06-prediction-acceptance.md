# prediction-acceptance

真实CPU输出2000维，ensemble为五checkpoint向量算术平均，single可指定五种子之一。测试与独立离线前向逐元素对齐，Top20从原始输出计算，严格区分正负。全零目标和孤立目标警告正常。保存一份ARID1A实际HTTP响应到example-real-api-response.json。该集成部署方式未进行新的科研性能评价，不能将五种子宏指标平均称为集成性能。
