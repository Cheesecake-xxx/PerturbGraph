# 阶段5完成报告

本阶段模型为随机初始化，未用任何真实扰动响应训练、调参或评价。仅一次真实输入前向；训练和数值梯度检查只使用合成数据。旧阶段产物保持不变。

已自主实现Perturbation-conditioned Signed GraphSAGE：19→32节点编码、单层正负加权聚合与独立self分支、19→16全局目标编码、共享48→32→1解码器。实际5665个可训练参数。

一次真实输入CPU前向得到[1,2000]有限输出；行为/梯度/异常输入检查的实际通过数以tests.xml为准，本次20项全部通过。未读真实响应，无训练/验证选参/测试评价；164个旧文件SHA256不变，正式数据和图未修改。

代码位于src/perturbgraph/models/layers/、models/gnn/与training/gnn_inputs.py；配置configs/stage5.json；测试tests/test_signed_graphsage.py；运行检查scripts/check_stage5.py。只保存明确标记为未训练的初始化权重。

报告索引见README.md，参数、CPU资源、数据访问和完整性证据均在本目录。当前主要限制仍是多数目标孤立以及四个条件特征不可区分；没有任何生物预测性能结论。

阶段5已完成，停止等待检查，不开始正式模型训练或其他开发。
