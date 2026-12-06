# model-center

GET /api/models、/api/reports/performance、/api/explanations/{id}。显示七种模型原验证/最终测试指标、参数和训练范围；相关未定义不填零。明确Mean-response优于GNN，五单模型平均成绩不是部署集成实测。架构示意依据19→32、单层self/positive/negative、全局19→16、48→32→1共享解码。解释区区分全局验证敏感性和局部产物；PTPN13已有分支解释、ARID1A unavailable均实际验证，不生成测试解释。
