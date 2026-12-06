# 最终模型卡

模型族：Zero、Mean-response、Ridge、MLP及Full/No-Graph/Positive-only GraphSAGE。所有版本和权重路径/SHA在artifact-inventory.json；不覆盖或重新选择任何模型。图模型19→32，单层正负归一化与self分支，19→16全局条件，48→32→1共享解码，分配5665参数；禁用分支有效训练参数3617/4641。

训练73目标，验证16，最终测试15。MAE/RMSE逐目标等权；相关在可定义目标上平均并保留有效数量。图模型报告全部五种子，不择优。Mean-response验证MAE0.030056、测试0.033154；Full分别0.032513、0.035721，不能包装GNN优势。

输入：冻结Scaler变换后的19维特征、固定基因顺序、正负稀疏通道；输出[B,2000]平均log表达差。没有目标ID embedding。载入时必须根据checkpoint provenance.graph_mode调用graph_ablation选择原图视图，并校验gene_ids和input_sha256；基线使用原float64标准化路径。现有接口与源码在artifact-inventory.json登记。用途仅课程/研究；输出未校准，不作生物因果或临床判断。
