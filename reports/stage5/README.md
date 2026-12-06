# 阶段5：模型实现与CPU计算验收

- [01-model-architecture.md](01-model-architecture.md)
- [02-signed-message-passing.md](02-signed-message-passing.md)
- [03-global-conditioning.md](03-global-conditioning.md)
- [04-parameter-count.md](04-parameter-count.md)
- [05-cpu-runtime.md](05-cpu-runtime.md)
- [06-automated-tests.md](06-automated-tests.md)
- [07-input-output.md](07-input-output.md)
- [08-known-limitations.md](08-known-limitations.md)
- [09-stage5-completion.md](09-stage5-completion.md)

复现（项目根目录、独立CPU环境）：

```powershell
& 'D:\anacondause\envs\perturbgraph-cpu\python.exe' -m pytest tests/test_signed_graphsage.py -q --junitxml=reports/stage5/tests.xml
& 'D:\anacondause\envs\perturbgraph-cpu\python.exe' scripts/check_stage5.py
```

第一条仅在合成数据上优化；第二条只做一次真实输入前向，不打开任何真实扰动响应。不要调用旧阶段构图/训练脚本来复现本阶段。阶段0硬件与CPU约束来自会话原始方案，本地未找到独立阶段0报告；阶段1历史文档、阶段2～4.5报告与实现已核对。
