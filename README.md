# SICBC｜HSV-1 DNA 聚合酶双构象虚拟筛选

本项目从分子编号和 SMILES 出发，针对 HSV-1 DNA 聚合酶的开放态（8V1Q）与闭合态（8V1R）筛选候选分子。PSICHIC 负责初筛，AutoDock Vina 和 PLIP 分别检查对接得分与指定残基接触，PBCNet 2.0 对入围分子进行相对亲和力排序。

提交包包含推理源码、预训练权重、靶点文件和 10,000 条示例记录。完整分子库需单独下载。所有预测与排名均由运行生成。

**路径约定**　以下命令从项目根目录运行。配置中的文件和目录、结果表中的 `pose`、`pose_*` 和 `sdf_*` 均以项目根目录为基准。移动项目时请一并保留工作目录及其内部结构。若从上级目录启动，只需调整 `run.sh` 的位置，例如 `bash ./项目目录/run.sh all --config config/example.json`，配置路径仍相对于项目根目录。

## 1. 选择复现方式

| 目的 | 配置文件 | 数据范围 | 运行终点 |
|---|---|---|---|
| 快速验证全部阶段 | [example.json](config/example.json) | 示例表前 4 条 | 最终排名 |
| 查看示例库分数分布 | [pipeline.json](config/pipeline.json) | 示例表全部 10,000 条 | 生成分布图，设置阈值后继续 |
| 筛选完整分子库 | [full_library.json](config/full_library.json) | 下载目录中全部匹配记录 | 生成分布图，设置阈值后继续 |

建议评审先运行 4 条样例，检查各阶段状态和最终输出。样例前几条经过挑选，初筛阈值设为 0.0，仅用于验证流程。样例通过率不用于估计全库命中率。

## 2. 环境准备

在 Linux x86-64 上安装 Conda，进入项目根目录。默认配置使用可见的第一张 CUDA 设备。已创建下列环境时可跳过安装。

```bash
conda env create -f envs/chem.yml
conda env create -f envs/psichic.yml
conda env create -f envs/pbcnet.yml
conda run -n sicbc-pbcnet python -m pip install PyYAML
```

ZIP 解压后检查 Vina 权限及模型依赖。使用 Conda 版 DGL 2.2.1 时需显式安装上面的 PyYAML。

```bash
chmod u+x vendor/AutoDock-Vina/bin/vina
vendor/AutoDock-Vina/bin/vina --version
conda run -n sicbc-chem python -c "import rdkit, meeko, openbabel"
conda run -n sicbc-psichic python -c "import torch, torch_geometric, torch_scatter, torch_sparse"
conda run -n sicbc-pbcnet python -c "import torch, dgl, yaml"
```

[run.sh](run.sh) 调用 [pipeline.py](pipeline.py) 自动切换环境。指定 GPU 时可在运行命令前设置 `CUDA_VISIBLE_DEVICES`。使用 CPU 时，将所选配置中的 `psichic.device` 和 `pbcnet.device` 均设为 `cpu`。

## 3. 快速复现与验收

```bash
bash run.sh all --config config/example.json --dry-run
bash run.sh all --config config/example.json
```

第一条命令仅列出执行计划。第二条命令读取 [data/examples.csv](data/examples.csv)，在 `work_example/` 保存中间表，在 `results_example/` 保存结果。

| 检查项 | 本次 GPU 样例实测 | 核对文件 |
|---|---:|---|
| 质控后唯一分子 | 4 | `work_example/qc_summary.json` |
| PSICHIC 分子与构象配对 | 8 | `work_example/psichic/summary.json` |
| 双构象对接 | 8 次成功，4 个分子通过 | `work_example/vina_results.csv` |
| PLIP 分析 | 8 次成功，2 个分子通过过滤 | `results_example/mutation_filter_audit.csv` |
| PBCNet 2.0 排序 | 2 个分子完成打分 | `results_example/final_ranked.csv` |

复核时先检查记录数、各阶段的 `status` 和最终的 `pbcnet_status`。独立 GPU 运行的分数存在小幅差异。上述数字来自 4 条样例的单次运行，程序未固定入围数量。

## 4. 完整分子库下载

[下载脚本](scripts/download_library.py) 从 [全量配置](config/full_library.json) 读取[分子库 ZIP 地址](https://imgcdn.yicai.com/ibiws/files/2026/06/639183240490380000.zip)。压缩包约 417 MiB，归档目录中有 10 个 CSV 文件，解压内容合计约 1.18 GiB。运行时还需为数据库、分数表和对接文件预留空间。

```bash
bash run.sh download --config config/full_library.json
```

- 下载完成后保存为 `downloads/library.zip`，解压至 `downloads/raw/`。已存在的 ZIP 会直接复用。
- 脚本依据归档大小和修改时间检查 `downloads/raw/.extracted.json`，相同归档会跳过重复解压。
- 全量配置递归读取 `downloads/raw/**/*.csv`，`library.limit` 为 `null`。每批读取 100,000 行，不限制总行数。
- `all` 默认从 `prepare` 开始。首次运行完整分子库前，请先执行上面的 `download`。

**网络中断时**，脚本重试会从头下载。若最终 ZIP 尚未生成，可用以下命令续传同一个临时文件，校验通过后再解压。

```bash
mkdir -p downloads
curl -fL --retry 3 -C - -o downloads/library.zip.part \
  'https://imgcdn.yicai.com/ibiws/files/2026/06/639183240490380000.zip' &&
unzip -tq downloads/library.zip.part &&
mv -n downloads/library.zip.part downloads/library.zip &&
bash run.sh download --config config/full_library.json
```

## 5. 分阶段运行

在下列两条赋值语句中选择一种。后续命令应在同一个终端执行。

```bash
cfg=config/pipeline.json          # 10,000 条示例记录
# cfg=config/full_library.json    # 完整分子库，先完成下载
bash run.sh all --config "$cfg"
```

当 `selection.score_threshold` 为 `null` 时，程序在生成分数分布后正常暂停。示例库查看 `results/`，完整库查看 `results_full/`。根据 `psichic_distribution.png` 和 `score_summary.json`，在选定的 JSON 配置中把该字段改为数值，再执行：

```bash
bash run.sh all --from-stage select --config "$cfg"
```

建议阈值以约 6,300 个初筛候选为目标，同分记录会一起保留。若只修改阈值，可从 `select` 继续。若修改聚合方式，请先重新运行 `analyze`。更换分子库、靶点或重新执行全流程时，请指定新的 `work_dir` 和 `results_dir`，避免复用旧结果。

## 6. 筛选规则与输出解释

| 阶段 | 规则 | 主要输出 |
|---|---|---|
| prepare | RDKit 校验、保留最大片段、生成规范异构 SMILES 并全库去重 | `library.sqlite`、`qc_rejected.csv` |
| psichic / analyze | 对两个构象分别预测，默认取较低分，仅对构象齐全的分子计算共识分 | `psichic/screening_chunk_*.csv`、`score_summary.json` |
| select | 共识分大于或等于配置阈值 | `primary_hits.csv` |
| dock | 两个构象均成功且各自得分严格低于 −9 kcal/mol | `docking_hits.csv` |
| plip / filter | 两个构象均须分析成功，任一构象接触 A 链 W781、N815 或 Y941 即排除 | `plip_interactions.csv`、`mutation_filter_audit.csv` |
| 入围 | 保留全部通过者，按 Vina 均分升序选取前 100 个，同分依次比较最差对接分、PSICHIC 共识分和分子编号 | `mutation_free_candidates.csv`、`top_candidates.csv` |
| pbcnet | 以参考配体为基准，默认按两构象相对得分均值降序排列，未完整打分的记录保留在末尾 | `final_ranked.csv`、`ranking_summary.json` |

最终表中，`mol_id` 对应分子编号，`pbcnet_score` 用于相对排序。该分数未经绝对 pIC50 标定。指定残基接触过滤是计算筛选条件，耐药性与生物活性仍需实验验证。

若对接或 PLIP 任务全部失败，流程会中止。查看工作目录中 `vina_results.csv` 或 `plip_summary.csv` 的 `error` 列。若任务执行成功但零命中，请核对筛选阈值和过滤记录。

## 7. 项目结构与第三方组件

- `config/` 保存三套运行配置，`scripts/` 实现数据处理、阶段衔接和结果汇总。
- `targets/` 提供两个构象的结构、受体、口袋和参考配体，`weights/` 保存预训练权重及特征缓存。
- `vendor/` 收录第三方模型和工具的推理组件。各组件的来源、版权和许可见 [THIRD_PARTY.md](THIRD_PARTY.md)。

## 8. 模型源码、致谢与参考文献

感谢 Huan Yee Koh 及其合作者公开 PSICHIC 的模型代码和预训练权重，也感谢 Jie Yu、Xia Sheng 及其合作者公开 PBCNet 2.0 的实现和预训练权重。这些工作使我们能够在同一套筛选流程中完成分子初筛与候选重排序。

本项目沿用两个团队发布的预训练模型，负责数据处理、模型推理衔接、双构象筛选和结果汇总。仓库仅收录推理所需的组件，完整实现与训练说明请参阅原作者仓库。

| 模型 | 原作者代码仓库 | 本项目中的用途 |
|---|---|---|
| PSICHIC [1] | [huankoh/PSICHIC](https://github.com/huankoh/PSICHIC) | [根据蛋白质序列与分子 SMILES 预测亲和力，用于初筛](scripts/screen_psichic.py) |
| PBCNet 2.0 [2] | [YuJie-0202/PBCNet2.0](https://github.com/YuJie-0202/PBCNet2.0) | [比较候选分子与参考配体的相对结合亲和力，用于重排序](scripts/rescore_pbcnet.py) |

### 参考文献

[1] Koh, H. Y., Nguyen, A. T. N., Pan, S., May, L. T. & Webb, G. I. [Physicochemical graph neural network for learning protein–ligand interaction fingerprints from sequence data](https://doi.org/10.1038/s42256-024-00847-1). *Nature Machine Intelligence* **6**, 673–687 (2024).

[2] Yu, J., Sheng, X., Fan, Z. et al. [Atomic-level protein–ligand recognition with PBCNet2.0 for probe discovery](https://doi.org/10.1038/s41589-026-02241-x). *Nature Chemical Biology* **22**, 1299–1310 (2026).
