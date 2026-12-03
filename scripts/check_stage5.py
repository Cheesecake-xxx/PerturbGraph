"""One untrained real-input forward pass; no real response archive is decoded."""
from pathlib import Path
import hashlib
import json
import platform
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
import pandas as pd
import psutil
import torch

from perturbgraph.models.gnn import GraphSAGEConfig, PerturbationConditionedSignedGraphSAGE
from perturbgraph.models.gnn.checkpoint import load_checkpoint, save_checkpoint
from perturbgraph.training.fit import ResourceMonitor
from perturbgraph.training.gnn_inputs import load_graphsage_inputs

OUT = ROOT / "reports/stage5"
ARTIFACTS = ROOT / "artifacts/stage5"


def sha(path):
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def save(name, value):
    (OUT / name).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def table(frame):
    def fmt(value):
        return f"{value:.6f}" if isinstance(value, (float, np.floating)) else str(value)
    return "\n".join(["| " + " | ".join(map(str, frame.columns)) + " |", "| " + " | ".join(["---"] * len(frame.columns)) + " |"] +
                     ["| " + " | ".join(fmt(v) for v in row) + " |" for row in frame.itertuples(index=False, name=None)])


def legacy_snapshot():
    paths = set()
    for stage in ["2", "3", "4", "4_5"]:
        folder = ROOT / f"reports/stage{stage}"
        paths.update(p for p in folder.rglob("*") if p.is_file())
        manifest = json.loads((folder / "artifact-sha256.json").read_text(encoding="utf-8"))
        for relative, expected in manifest.items():
            path = ROOT / relative
            if sha(path) != expected:
                raise ValueError(f"Existing artifact hash mismatch: {relative}")
            paths.add(path)
    for folder in [ROOT / "data/processed/norman2019-v1", ROOT / "artifacts/stage3"]:
        paths.update(p for p in folder.rglob("*") if p.is_file())
    paths.add(ROOT / "data/raw/NormanWeissman2019_filtered.h5ad")
    return {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(paths)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    before = legacy_snapshot()
    save("legacy-sha256-before.json", before)
    cfg = json.loads((ROOT / "configs/stage5.json").read_text(encoding="utf-8"))
    assert cfg["training"] is False and cfg["real_response_access"] == "forbidden for all splits"
    assert torch.version.cuda is None
    torch.manual_seed(cfg["seed"])
    torch.set_num_threads(cfg["CPU_threads"])
    torch.use_deterministic_algorithms(True)
    with ResourceMonitor() as complete_resource:
        inputs = load_graphsage_inputs(ROOT)
        model = PerturbationConditionedSignedGraphSAGE(GraphSAGEConfig(**cfg["model"])).eval()
        state_before = {name: p.detach().clone() for name, p in model.state_dict().items()}
        # Pick a training target by existing table order; never choose by a response.
        target = inputs.targets.loc[inputs.targets.split.eq("train")].iloc[0]
        with ResourceMonitor() as forward_resource:
            with torch.inference_mode():
                prediction = model(inputs.node_features, inputs.graph, inputs.target_features(target.ensembl_id))
        assert prediction.shape == (1, 2000) and torch.isfinite(prediction).all()
        assert all(p.device.type == "cpu" and p.grad is None for p in model.parameters())
        assert all(torch.equal(value, model.state_dict()[name]) for name, value in state_before.items())
    assert complete_resource.result["sampled_peak_RSS_MiB"] < 2048

    input_files = ["data/processed/norman2019-v1/gene-panel.tsv", "data/processed/norman2019-v1/target-splits.tsv",
                   "data/processed/norman2019-v1/graphs/gene_nodes.tsv", "data/processed/norman2019-v1/graphs/graph_metadata.json",
                   cfg["graph"], cfg["features"], cfg["scaler"], "reports/stage3/features.json", "reports/stage3/data-access-audit.json"]
    provenance = {path: sha(ROOT / path) for path in input_files}
    save_checkpoint(ARTIFACTS / "untrained-initialization.pt", model, inputs.gene_ids, provenance, trained=False)
    loaded, checkpoint_metadata = load_checkpoint(ARTIFACTS / "untrained-initialization.pt", expected_gene_ids=inputs.gene_ids, expected_provenance=provenance)
    assert checkpoint_metadata["trained"] is False
    assert all(torch.equal(value, loaded.state_dict()[name]) for name, value in model.state_dict().items())
    # No second real-input pass: numerical checkpoint output equivalence is tested synthetically.
    params = pd.DataFrame([{"name": name, "shape": str(list(parameter.shape)), "parameters": parameter.numel(),
                            "bytes": parameter.numel() * parameter.element_size()} for name, parameter in model.named_parameters()])
    params.to_csv(OUT / "parameters.tsv", sep="\t", index=False)
    groups = pd.DataFrame([{"component": name, "parameters": sum(p.numel() for p in module.parameters())}
                           for name, module in model.named_children()])
    groups.to_csv(OUT / "parameter-groups.tsv", sep="\t", index=False)
    assert int(params.parameters.sum()) == model.parameter_count < 10000
    save("parameter-summary.json", {"trainable_parameters": model.parameter_count, "parameter_bytes": int(params.bytes.sum()),
                                     "parameter_groups": groups.to_dict(orient="records"),
                                     "rationale": "Strict 19-D features, no extra four structural features or local marker from phase 4.5's hypothetical budget"})
    channels = inputs.graph
    channel_bytes = sum(t.indices().numel() * t.indices().element_size() + t.values().numel() * t.values().element_size() for t in [channels.positive, channels.negative])
    focus = inputs.targets.loc[inputs.targets.target_standard.isin(["FOXF1", "HOXA13", "MAP2K6", "PTPN13"])].copy()
    focus_positions = [inputs.gene_ids.index(gene) for gene in focus.ensembl_id]
    focus["raw_19_features_all_zero"] = (inputs.raw_features[focus_positions] == 0).all(axis=1)
    focus["same_standardized_features"] = [torch.equal(inputs.node_features[p], inputs.node_features[focus_positions[0]]) for p in focus_positions]
    assert len(focus) == 4 and focus.raw_19_features_all_zero.all() and focus.same_standardized_features.all()
    focus.to_csv(OUT / "indistinguishable-targets.tsv", sep="\t", index=False)
    resources = {"input_load_model_and_forward": complete_resource.result, "single_cold_forward": forward_resource.result,
                 "node_feature_bytes": inputs.node_features.numel() * inputs.node_features.element_size(),
                 "normalized_sparse_channel_bytes": channel_bytes, "parameter_bytes": int(params.bytes.sum()),
                 "process_peak_working_set_MiB": psutil.Process().memory_info()._asdict().get("peak_wset", 0) / 2**20,
                 "sampling_interval_seconds": .01, "CPU_threads": torch.get_num_threads(),
                 "torch": str(torch.__version__), "numpy": np.__version__, "python": platform.python_version(),
                 "CPU_only_build": torch.version.cuda is None, "real_forward_calls": 1, "real_backward_calls": 0,
                 "real_optimizer_steps": 0, "note": "One cold call including inference context and RSS-monitor exit, not a warmed-up throughput benchmark; process RSS includes shared Python/library runtime."}
    save("cpu-runtime.json", resources)
    save("real-forward-check.json", {"trained": False, "target_gene_id": target.ensembl_id, "target_symbol": target.target_standard,
                                      "target_split": "train", "output_shape": list(prediction.shape), "output_finite": True,
                                      "weights_unchanged": True, "biological_performance_evaluated": False,
                                      "output_interpretation": "random initialization computational check only"})
    save("data-access-audit.json", {"parsed_real_inputs": input_files, "input_sha256": provenance,
                                    "real_expression_matrices_opened": False, "real_response_archives_decoded": [],
                                    "real_response_arrays_used": 0, "test_evaluated": False, "validation_tuning": False,
                                    "integrity_hashing": "Legacy files, including raw data and response archives, are read as opaque byte streams only."})

    xml = ET.parse(OUT / "tests.xml")
    suites = list(xml.getroot().iter("testsuite"))
    tests = {key: sum(int(s.attrib.get(key, 0)) for s in suites) for key in ["tests", "failures", "errors", "skipped"]}
    tests["elapsed_seconds"] = sum(float(s.attrib.get("time", 0)) for s in suites)
    tests["cases"] = [case.attrib["name"] for case in xml.getroot().iter("testcase")]
    assert tests["tests"] >= 13 and tests["failures"] == tests["errors"] == tests["skipped"] == 0
    save("automated-tests.json", tests)
    after = legacy_snapshot()
    assert before == after, "A protected legacy artifact changed"
    save("legacy-sha256-after.json", after)
    save("validation.json", {"status": "passed", "model_parameters": model.parameter_count, "CPU_only": True,
                             "real_forward_output_shape": [1, 2000], "real_training_performed": False,
                             "real_response_arrays_decoded": 0, "legacy_files_unchanged": len(before),
                             "checkpoint_state_exact_match": True, "tests": tests["tests"]})
    render_reports(cfg, groups, resources, tests, len(before), model.parameter_count)
    new_paths = [p for p in OUT.rglob("*") if p.is_file() and p.name not in ["artifact-sha256.json", "failure.json"]]
    new_paths += [ROOT / "configs/stage5.json", ROOT / "scripts/check_stage5.py", ROOT / "tests/test_signed_graphsage.py",
                  ROOT / "src/perturbgraph/training/gnn_inputs.py", ARTIFACTS / "untrained-initialization.pt"]
    for folder in [ROOT / "src/perturbgraph/models/layers", ROOT / "src/perturbgraph/models/gnn"]:
        new_paths.extend(folder.glob("*.py"))
    save("artifact-sha256.json", {p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(new_paths)})
    print(json.dumps({"status": "passed", "parameters": model.parameter_count, "tests": tests["tests"],
                      "output_shape": list(prediction.shape), "cpu": resources, "unchanged_legacy_files": len(before)}, ensure_ascii=False, indent=2))


def render_reports(cfg, groups, resources, tests, n_old, n_params):
    boundary = "本阶段模型为随机初始化，未用任何真实扰动响应训练、调参或评价。仅一次真实输入前向；训练和数值梯度检查只使用合成数据。旧阶段产物保持不变。\n\n"
    reports = {
        "01-model-architecture.md": f'''# 模型架构

{boundary}正式配置见configs/stage5.json，19维输入、隐藏32、单层、条件16、解码隐藏32、ReLU、Dropout={cfg['model']['dropout']}，全部PyTorch CPU原生实现。

```mermaid
flowchart LR
 F["2000 × 19 对照特征"] --> E["共享节点编码 19→32"]
 E --> S["Signed GraphSAGE：self / positive / negative"]
 G["固定 Pearson K12 稳定关联图"] --> S
 T["B × 19 目标对照特征"] --> C["共享条件编码 19→16"]
 S --> D["每节点拼接 32+16，共享解码 48→32→1"]
 C --> D
 D --> O["B × 2000 平均表达变化"]
```

模型三个职责独立：GraphSAGE构建静态节点图上下文；目标编码广播条件；解码器将两者转为每节点响应。图编码没有输入目标标记，不把局部传播当作唯一条件路径。每个目标仍为一个监督条件，2000个输出基因不是2000个独立训练样本。

没有目标ID embedding、每节点可训练向量或2000维自由输出层。严格沿用19维描述，不添加阶段4.5预算中的四个结构描述和局部标记；因此实测参数为{n_params}，不是要求凑满5857。当前未读取训练均值响应，也未添加响应残差基线。

此模型是自主实现的带符号GraphSAGE式条件预测模型；[GraphSAGE原论文](https://proceedings.neurips.cc/paper/2017/file/5dd9db5e033da9c6fb5ba83c7a7ebea9-Paper.pdf)提供共享自身/邻居聚合的依据，不声称本项目已证明因果传播或算法原创性。
''',
        "02-signed-message-passing.md": '''# Signed GraphSAGE 消息传递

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
''',
        "03-global-conditioning.md": '''# 全局目标条件编码

目标输入是已标准化的19维对照描述，通过共享Linear(19,16)+ReLU得到c_t，广播给全部输出节点。每节点图表示h_v与c_t拼接，用共享48→32→1解码器输出响应。所有节点均接收目标条件，独立于目标是否孤立、是否与输出同组件。

模型forward接口直接接受目标特征，没有目标ID或训练目标词表；外部ID仅用于查找冻结特征行。新的同面板目标无需增加模型参数，合成测试在训练后使用未见条件向量完成推理。这验证接口能力，不证明真实未见扰动预测准确。

FOXF1、HOXA13、MAP2K6、PTPN13的原始19维特征全零；同一冻结Scaler变换后通常不为零，但四者仍完全相同。当前架构无ID、无局部标记，对这四个相同条件在eval模式输出相同响应，无法推断其基因特异性效应。详见indistinguishable-targets.tsv。不能把Dropout造成的训练期随机差异当作目标识别能力。

这四个基因作为输出节点时也有同样的限制：自身特征相同且都没有邻居，因此对任意给定条件，它们的节点表示和预测值相同。相同输入的共享模型不能分别表达四个输出基因的不同生物响应；测试同时检查了条件和输出两端的不可区分性。

条件作用由空图测试隔离验证：保持全部节点上下文不变，仅修改目标特征，所有输出节点改变；目标条件梯度非零。这种全局路径提供条件信息，并不是沿共表达图证明了扰动因果传播。
''',
        "04-parameter-count.md": f'''# 实际参数量

以下数据由model.named_parameters()与各子模块parameters()实际统计，不用预算数字填充：

{table(groups)}

总可训练参数 **{n_params}**；float32权重共{resources['parameter_bytes']}字节。逐张量名称、形状和字节见parameters.tsv。

相对阶段4.5的假设结构，首版仅19维节点输入、没有额外4维结构信息或局部标记，解码器也没有标记项，因此参数略少。不存在与2000节点数或104目标数成比例的嵌入表。归一化图是外部固定稀疏张量，不计可训练参数。
''',
        "05-cpu-runtime.md": f'''# CPU运行检查

{boundary}实际环境Python {resources['python']}、PyTorch {resources['torch']}、NumPy {resources['numpy']}，CPU线程{resources['CPU_threads']}。验证CPU-only构建且所有模型参数位于CPU，没有CUDA操作或额外GNN框架。

一次真实调用输出[1,2000]，全部有限；真实反向次数0、优化器步数0，权重前后逐张量完全一致。

输入读取/模型创建/前向全过程：{json.dumps(resources['input_load_model_and_forward'], ensure_ascii=False)}

单次冷前向计时：{json.dumps(resources['single_cold_forward'], ensure_ascii=False)}

这是一次运行检查，包含首次算子与监测上下文开销，不是预热后的吞吐基准，不是训练耗时。RSS按10ms采样，包含解释器及科学计算库；短暂峰值可能漏采。整个进程的系统peak working set另见cpu-runtime.json，包含导入等阶段，不能等同于模型独占内存。

可精确计数的张量：节点特征{resources['node_feature_bytes']}字节，双通道COO索引及系数{resources['normalized_sparse_channel_bytes']}字节，权重{resources['parameter_bytes']}字节。没有稠密化完整单细胞表达矩阵，也没有加载细胞表达矩阵。
''',
        "06-automated-tests.md": f'''# 自动化测试结果

实际执行tests/test_signed_graphsage.py：**{tests['tests']} passed**，JUnit汇总用时{tests['elapsed_seconds']:.3f}秒；0失败、0错误、0跳过。原始记录tests.xml，完整用例名称见automated-tests.json。

- CPU前向和反向；批量输出[2,2000]，梯度与输出有限，参数预算低于1万。
- 正负通道加权均值的解析答案与独立参数梯度；翻号确实改变通道消息。
- 空图、孤立节点、自特征分支、全零特征与非有限输入拒绝。
- 全局条件在空图中作用于全部输出节点；相同全零目标不能被ID区分。
- 同时置换节点特征与图索引，输出按相同顺序置换（eval或Dropout=0，浮点容差）。
- 双精度中心差分gradcheck通过，避开ReLU零点。
- 仅合成条件进行40步训练，验证损失可下降；随后接受未见特征向量。该损失不作为生物模型指标。
- 同种子复现、CPU保存/加载输出精确一致、错位基因顺序/错误输入来源拒绝。
- 真实19维特征、冻结73目标Scaler、2000节点顺序与正式正负边数对齐；禁止响应NPZ进入输入读取路径。

节点置换一致性验证共享计算不依赖行号；训练状态中的随机Dropout掩码不要求单次抽样也置换等同。没有运行阶段2/3的重建或训练入口。所有旧产物另以{n_old}个文件SHA256前后核对。
''',
        "07-input-output.md": '''# 模型输入输出与数据边界

输入node_features:[2000,19] float32 CPU；graph:正、负归一化稀疏通道，来自正式Pearson K12 union稳定图；target_features:[B,19]或[19]，与节点使用同一冻结标准化器。输出:[B,2000]，不因B=1而隐式丢掉批次维。

19维严格复用阶段3：训练用途对照log1p表达的均值、总体方差、检出率、与16个TruncatedSVD细胞分数的中心化Pearson相关。SVD拟合于5090个training-use对照，原有零方差相关特征用约定值0。StandardScaler仅由73个训练目标的描述拟合，当前只transform，读取后额外核对训练统计；不重新计算SVD、面板或相关图。

基因顺序以阶段2 gene-panel.tsv稳定Ensembl ID为准；特征归档、节点表必须逐项一致，目标划分继续73/16/15。模型本体不存基因ID参数；输入读取器和checkpoint元数据绑定基因顺序与SHA256。改变顺序必须同步置换图与节点特征。

输出单位沿用阶段2：每细胞按完整文库归一化至10000再log1p，条件组均值减同gemgroup对照，先等权gemgroup、再等权guide汇总。不是原始UMI差或log2 fold change，也不是单细胞配对反事实。

data-access-audit.json枚举实际解析的输入；本阶段不读取任一split的真实响应数组，包括训练响应。旧响应归档仅作为不透明字节流计算完整性哈希。checkpoint为artifacts/stage5/untrained-initialization.pt，trained=False；不包含图、Scaler或响应数组，加载时需提供并校验外部输入来源。
''',
        "08-known-limitations.md": '''# 已知限制

1. 随机初始化只证明计算可行；没有真实训练、预测性能或优于Mean-response的结论。阶段3均值基线仍是后续重要参照。
2. 104个目标中74个孤立，训练21/73、验证4/16、测试5/15目标有邻居。全局条件使输出有定义，不能补足缺失生物信息。四个全零条件不可区分；四个相同特征的孤立输出节点，在任何同一条件下也必然预测同值。
3. 图来自对照共表达，含技术噪声、低检出、细胞状态和归一化影响；稳定采样也不构成因果证据。负边不是抑制调控。无向图不表示真实调控方向。
4. 单层图编码只提供一跳静态上下文，目标信息通过全局条件注入。当前实现未研究目标局部标记、逐元素交互、多层或可学习边权，不声称复现某个完整已有模型。
5. 仅73个训练扰动条件，输出基因高度相关；2000输出不是2000独立样本，guide或细胞数量也不是独立生物重复。
6. Dropout=0.2只是预先固定的配置，没有验证调参。未来正式训练与消融需要独立阶段批准，测试响应继续封存。
7. 模型可接受未见条件描述，但不自动外推面板外基因：新增节点仍需可靠注释、同定义特征与图节点映射。此接口能力不等同于已验证的泛化准确率。
8. 本次实测Windows CPU环境，Linux未实际执行；使用原生PyTorch/NumPy/SciPy接口，没有自定义编译扩展或CUDA依赖。保存的初始化不是可供科研使用的训练模型。
''',
        "09-stage5-completion.md": f'''# 阶段5完成报告

{boundary}已自主实现Perturbation-conditioned Signed GraphSAGE：19→32节点编码、单层正负加权聚合与独立self分支、19→16全局目标编码、共享48→32→1解码器。实际{n_params}个可训练参数。

一次真实输入CPU前向得到[1,2000]有限输出；行为/梯度/异常输入检查的实际通过数以tests.xml为准，本次{tests['tests']}项全部通过。未读真实响应，无训练/验证选参/测试评价；{n_old}个旧文件SHA256不变，正式数据和图未修改。

代码位于src/perturbgraph/models/layers/、models/gnn/与training/gnn_inputs.py；配置configs/stage5.json；测试tests/test_signed_graphsage.py；运行检查scripts/check_stage5.py。只保存明确标记为未训练的初始化权重。

报告索引见README.md，参数、CPU资源、数据访问和完整性证据均在本目录。当前主要限制仍是多数目标孤立以及四个条件特征不可区分；没有任何生物预测性能结论。

阶段5已完成，停止等待检查，不开始正式模型训练或其他开发。
''',
    }
    for filename, content in reports.items():
        (OUT / filename).write_text(content, encoding="utf-8")
    index = "# 阶段5：模型实现与CPU计算验收\n\n" + "\n".join(f"- [{name}]({name})" for name in reports)
    index += "\n\n复现（项目根目录、独立CPU环境）：\n\n```powershell\n& 'D:\\anacondause\\envs\\perturbgraph-cpu\\python.exe' -m pytest tests/test_signed_graphsage.py -q --junitxml=reports/stage5/tests.xml\n& 'D:\\anacondause\\envs\\perturbgraph-cpu\\python.exe' scripts/check_stage5.py\n```\n\n第一条仅在合成数据上优化；第二条只做一次真实输入前向，不打开任何真实扰动响应。不要调用旧阶段构图/训练脚本来复现本阶段。阶段0硬件与CPU约束来自会话原始方案，本地未找到独立阶段0报告；阶段1历史文档、阶段2～4.5报告与实现已核对。\n"
    (OUT / "README.md").write_text(index, encoding="utf-8")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        OUT.mkdir(parents=True, exist_ok=True)
        save("failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise
