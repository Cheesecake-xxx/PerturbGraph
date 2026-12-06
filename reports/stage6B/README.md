# 阶段6B：冻结模型的最终测试

- [01-pretest-freeze.md](01-pretest-freeze.md)
- [02-model-versions.md](02-model-versions.md)
- [03-test-predictions.md](03-test-predictions.md)
- [04-test-per-target.md](04-test-per-target.md)
- [05-seven-model-comparison.md](05-seven-model-comparison.md)
- [06-five-seed-results.md](06-five-seed-results.md)
- [07-isolated-targets.md](07-isolated-targets.md)
- [08-validation-test-differences.md](08-validation-test-differences.md)
- [09-test-resources.md](09-test-resources.md)
- [10-stage6B-completion.md](10-stage6B-completion.md)

冻结证据：freeze.json、freeze.json.sha256、frozen-model-versions.tsv。所有19份预测在开封前保存，见predictions-before-release.json；最终标签一次选行解码，见test-access-audit.json。test-use-status.json表示测试集已退出开发。

不得再次运行evaluate_stage6B.py。只读复核执行python scripts/verify_stage6B.py；该脚本使用已保存的真值/预测，不打开原始响应归档、不重新预测或选择模型。报告可从冻结结果重新生成，不能将其用于下一轮开发。
