# 实际参数量

以下数据由model.named_parameters()与各子模块parameters()实际统计，不用预算数字填充：

| component | parameters |
| --- | --- |
| node_encoder | 640 |
| graph_layer | 3104 |
| graph_dropout | 0 |
| condition_encoder | 320 |
| response_decoder | 1601 |

总可训练参数 **5665**；float32权重共22660字节。逐张量名称、形状和字节见parameters.tsv。

相对阶段4.5的假设结构，首版仅19维节点输入、没有额外4维结构信息或局部标记，解码器也没有标记项，因此参数略少。不存在与2000节点数或104目标数成比例的嵌入表。归一化图是外部固定稀疏张量，不计可训练参数。
