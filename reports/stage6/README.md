# 阶段6A：真实训练、验证与消融

- [01-data-interface.md](01-data-interface.md)
- [02-training-configuration.md](02-training-configuration.md)
- [03-seed-training-records.md](03-seed-training-records.md)
- [04-learning-curves.md](04-learning-curves.md)
- [05-validation-per-target.md](05-validation-per-target.md)
- [06-model-comparison.md](06-model-comparison.md)
- [07-ablation-results.md](07-ablation-results.md)
- [08-isolated-targets.md](08-isolated-targets.md)
- [09-CPU-resources.md](09-CPU-resources.md)
- [10-stage6A-completion.md](10-stage6A-completion.md)

复现（独立CPU环境，项目根目录）：先pytest tests/test_stage6_training.py -q --junitxml=reports/stage6/training-tests.xml，再scripts/train_stage6.py → scripts/validate_stage6.py → scripts/report_stage6.py。训练器遇到已完成结果会拒绝覆盖；不要为复现删除当前真实记录或重训旧基线，可在独立项目副本复现。

机器可读主表：model-macro-comparison.tsv、seed-macro-metrics.tsv、validation-per-target.tsv、paired-ablation-deltas.tsv、target-wins-vs-mean-response.tsv、isolation-summary.tsv、CPU-resources.tsv。完整性和数据访问证据：validation.json、data-access-audit.json、legacy-before/after.json；代码快照和15个权重位于artifacts/stage6。
