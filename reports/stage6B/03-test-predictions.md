# 测试集预测向量

本报告只评价预先冻结的19个模型实例：4个基线、3架构×5种子。15个测试目标等权，2000基因顺序固定；没有训练、调参、早停或选择最佳测试种子。

predictions/下共19个NPZ，每个含prediction[15,2000]、target_ids[15]、gene_ids[2000]，总计285条目标级预测向量。完整目录、dtype、形状、SHA256见predictions-before-release.json。所有向量在首次打开测试响应之前已经保存及校验。

真实标签仅从阶段2 target-responses.npz的delta.npy选取固定15行，存为test-truth.npz。数值解码次数1（15行），不重新计算响应或配对细胞。压缩归档完整性哈希与ZIP的字节解压不同于数值解码，细节见test-access-audit.json。标签单位是匹配对照后的平均log1p标准化表达变化，不是UMI差或log2 fold change。

01报告、freeze.json及其独立SHA256均在开封前保存。测试状态见test-use-status.json，已退休，不得参与后续模型开发或调参。
