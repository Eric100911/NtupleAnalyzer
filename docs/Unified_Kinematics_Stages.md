# 合并、sPlot、加权运动学与系统误差

从仓库根目录运行。选择 [JJP](../configs/analysis/jjp_kinematics.example.yaml)
或 [JYP](../configs/analysis/jyp_kinematics.example.yaml) 示例，替换输入路径，设置独立的
`run_dir`。相对路径从配置文件所在目录解析。先用 `plan` 确认将读取的输入和阶段。

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109a/x86_64-el9-gcc13-opt/setup.sh
cfg=configs/analysis/jjp_kinematics.example.yaml
make CONFIG="$cfg" TARGET=kinematics plan
make CONFIG="$cfg" kinematics
python3 -m ntuple_analyzer --config "$cfg" status
make CONFIG="$cfg" TARGET=systematics plan
make CONFIG="$cfg" systematics
```

## 如何选择起点

| 已有输入 | 配置 | 运行 `kinematics` 时执行的阶段 |
|---|---|---|
| 原始 ROOT 文件或目录 | `inputs.raw_data` | merge → splot → kinematics |
| 固定的原始文件清单 | `inputs.merge_manifest` | merge → splot → kinematics |
| 已选候选树 | `inputs.selected_data` | splot → kinematics |
| 已带 sWeight 的树 | `inputs.weighted_data` | kinematics |

下游显式输入优先。要从原始文件重新生成全链，移除配置中的两个下游输入。
原始文件和清单二选一。清单接受 JSON 字符串数组或 `{"files": [...]}`，其中本地相对路径
以清单的位置为基准。远端 URL 作为固定引用，内容变化时更新清单或更换运行目录。
同批文件需要相同的树布局和分支定义。合并会识别 `X_data` 和 `mkcands/X_data`，
保留新样本中指向 RecoKaonTrack 的索引。后续阶段读取名为 `selected` 的树。

| Make 目标 | 主要产物，路径相对 `run_dir/stages/` |
|---|---|
| `merge` | `merge/selected.root`，保留原始分支和选中候选的标量 |
| `splot` | `splot/weighted.root`、`splot/weighted_fit_result.root`、`splot/fit/` 下的投影 |
| `kinematics` | `kinematics/plots/` 下的加权分布、Δy 和 Δφ 对比及关联图 |
| `systematics` | `systematics/variations/` 中每个变体的结果与清单，`systematics/evaluated/` 中每个来源的汇总 |

`splot` 检查拟合状态为 0、协方差质量至少为 2、EDM 和最小 NLL 有限。
这些检查用于识别数值失败。仍需检查投影及背景模型。分类器的 `select`、`fit`、`plots`
使用各自独立的输入和产物。JJP 质量与寿命拟合见[专用指南](jjp_ctau/README.md)。

## 通道和执行方式

- JJP、JYP 可分析数据和 MC。JJY 数据支持合并，JJY MC 也支持 sPlot、加权绘图。
  MC 必须设置 `dataset: mc` 和通道对应的 `sample`，例如 `DPS_1`。数据不填 sample。
- `merge.jobs` 设置 RDataFrame 线程数，`splot.jobs` 设置 RooFit CPU 数。
  `JOBS` 控制图内 Make 并行度。调试时可设置 `merge.max_events`，
  或在目录模式设置 `merge.max_files`。清单模式直接缩短文件列表。
- [多通道配置](../configs/analysis/kinematics_channels.example.yaml) 顺序执行相同目标。
  每份子配置使用自己的输入、通道和互不重叠的输出目录。首个失败会停止余下任务。
- 已完成的阶段由 Make 复用。配置、文件状态和上游产物参与检查。
  修改 `kinematics.weight_branch` 只需重画图。若改动拟合设置，则重新拟合并重画图。

## 两种效率权重用法

JJP 数据要复用原来的效率加权拟合，可在 `splot` 下添加以下设置。阶段先生成
`corrected.root`，再用 `effcorr_weight` 拟合。若已有合并目录，
可将 `efficiency_map` 直接指向样本的 `efficiency_maps.parquet`。

```yaml
splot:
  correction:
    efficiency_map: /replace/JJP_DPS1/efficiency_maps.parquet
    efficiency_step: Pri_assocPVPass
    on_missing: error
```

若已选树含修正分支，可以保留无权拟合，用 `splot.effcorr_weight_branch: effcorr_weight`
生成 `signal_effcorr_sw`，同时指定 `kinematics.weight_branch: signal_effcorr_sw`。
这与 `splot.fit_weight_branch`、自动修正配置互斥。计算整体效率修正产额使用
[效率流程](Unified_Efficiency_Stages.md) 的 `correction`。

## JJP 系统误差

`systematics.config` 可指向变体 YAML、目录或 YAML 路径列表。可用
`systematics.sources` 选择已启用的来源。变体运行与汇总在同一阶段完成。
缺失或失败的变体会阻止发布。检查每个来源的变体和数值诊断后再解释结果。

- 拟合模型变体读取 `inputs.selected_data` 或依赖 `merge`，独立重拟合。
  `systematics.fit_weight_branch` 和 `systematics.weighted_error_mode` 控制其权重约定。
  默认沿用 sPlot 的拟合权重分支及误差约定。若启用自动效率修正，拟合变体依赖
  `splot` 生成的 `corrected.root` 和 `effcorr_weight`。
- 效率选择变体另需 `inputs.input_file_manifest`，使用 `inputs.efficiency_products`
  或上游 `maps` 提供标称产品。样本名、`correction_mode` 和阈值在 `systematics` 中设置。
- MC 统计变体要在来源 YAML 中启用。解析模式设置 `systematics.mc_stat_mode: analytic`
  和 `inputs.nominal_yield`，JSON 必须含 `nominal_corrected_yield`、`mc_stat_unc`。
  toy 模式读取选中数据和效率图。单个已汇总的 MC 变体直接保留其统计误差。

## 批处理迁移

本地数据链使用以上 Make 目标。需要单独运行工具时，仍可使用
`python3 -m scripts.kinematics.merge_apply_cuts` 等模块命令。
Condor 通过 `run_wrapper.sh merge` 调用通用合并模块。分片 worker 和合并交付任务
保留在 `scripts/launchers/`。重新生成提交文件、DAG 和运行包，避免混用不同版本。
CERN 效率 DAG 在验证合并后交付样本，下游通过 `make CONFIG=... maps` 构建图。
分片清理是独立操作。
