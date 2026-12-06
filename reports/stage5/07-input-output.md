# 模型输入输出与数据边界

输入node_features:[2000,19] float32 CPU；graph:正、负归一化稀疏通道，来自正式Pearson K12 union稳定图；target_features:[B,19]或[19]，与节点使用同一冻结标准化器。输出:[B,2000]，不因B=1而隐式丢掉批次维。

19维严格复用阶段3：训练用途对照log1p表达的均值、总体方差、检出率、与16个TruncatedSVD细胞分数的中心化Pearson相关。SVD拟合于5090个training-use对照，原有零方差相关特征用约定值0。StandardScaler仅由73个训练目标的描述拟合，当前只transform，读取后额外核对训练统计；不重新计算SVD、面板或相关图。

基因顺序以阶段2 gene-panel.tsv稳定Ensembl ID为准；特征归档、节点表必须逐项一致，目标划分继续73/16/15。模型本体不存基因ID参数；输入读取器和checkpoint元数据绑定基因顺序与SHA256。改变顺序必须同步置换图与节点特征。

输出单位沿用阶段2：每细胞按完整文库归一化至10000再log1p，条件组均值减同gemgroup对照，先等权gemgroup、再等权guide汇总。不是原始UMI差或log2 fold change，也不是单细胞配对反事实。

data-access-audit.json枚举实际解析的输入；本阶段不读取任一split的真实响应数组，包括训练响应。旧响应归档仅作为不透明字节流计算完整性哈希。checkpoint为artifacts/stage5/untrained-initialization.pt，trained=False；不包含图、Scaler或响应数组，加载时需提供并校验外部输入来源。
