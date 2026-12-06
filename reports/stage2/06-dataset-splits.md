本报告来自固定 Norman v1.4 本地文件及真实处理产物；本阶段未训练模型或构图。

# 目标级训练/验证/测试划分

随机种子42，排序稳定Ensembl ID后用NumPy Generator置换；训练70%、验证15%、测试剩余。104个目标实际划分：{'test': 15, 'train': 73, 'validation': 16}。
同一基因全部guide和细胞均在一个集合；划分清单完整保存在target-splits.tsv，没有随机拆分单个扰动细胞。
对照并无扰动目标，另按control_type×gemgroup分配70/15/15用途；同一对照细胞不跨集合。拟合HVG仅用训练用途对照，验证/测试响应使用相应独立用途对照，避免共享同一批参考细胞。
组合干预不进入本版训练数据，RHOXF2歧义目标排除。未来引入组合时，包含留出目标的组合也不得进入训练。
cell-split-manifest.tsv.gz提供正式细胞级标签；data/interim/stage2/all-cell-decisions.tsv.gz保留所有原始细胞的QC与角色决定。validation.json已验证目标互斥和HVG拟合来源。
