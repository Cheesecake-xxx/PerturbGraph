# Signed GraphSAGE 消息传递

固定图的邻接系数r_vu，行v接收列u。正通道使用r>0，负通道使用r<0：

```
m_pos[v] = sum(abs(r[v,u]) * h[u], r[v,u]>0) / sum(abs(r[v,u]), r[v,u]>0)
m_neg[v] = sum(abs(r[v,u]) * h[u], r[v,u]<0) / sum(abs(r[v,u]), r[v,u]<0)
h_next[v] = ReLU(W_self*h[v] + W_pos*m_pos[v] + W_neg*m_neg[v] + b)
```

每通道独立行归一化；分母不使用正负权重的代数和。非空通道系数和为1，空行无存储项、乘积精确为0，保留W_self分支；不添加边或自环。使用完整邻居，不做随机采样。负边绝对值仅作为负通道内的幅度，符号类别由不同通道及不同参数保留，不能视为负边被当作正边。

归一化仅产生运行时稀疏COO视图，不修改正式NPZ/TSV；输入需已包含双向存储，不自动补反向边。零系数、重复有向边、自环、越界、NaN、Inf均被拒绝。边是固定先验，不对其求训练梯度。层支持节点输入与共享参数的反向传播。

使用[PyTorch sparse.mm](https://docs.pytorch.org/docs/2.15/generated/torch.sparse.mm.html)进行稀疏邻接与小型稠密节点表示的乘法。单元测试用已知加权均值检验输入消息；将一条边翻号后，其消息转入另一通道，输出随独立变换改变。

[Signed GCN原论文](https://arxiv.org/abs/1808.06354)说明有符号关系需专门处理；本项目未复现其社会网络平衡理论。负共表达不能被称为已验证的抑制调控。
