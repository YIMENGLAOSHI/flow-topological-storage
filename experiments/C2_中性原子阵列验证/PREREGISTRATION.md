# C-2 外协预注册 · G1/G2/G3（FTS-PROTO-0.3）

> 状态：`EXTERNAL_NOT_RUN`（本仓库无实验室；本文是协议，不是实测结果）
> 修订：2026-12-23 · **v2** —— 按 `docs/决策备忘录.md` §4 的 Go/No-Go 判据重写（P0 动作）。
> **勘误头（append-only）**：v1（2026-12-22）待检验项是「6 原子 MOM K=2 在丢 2 原子后 ≥50%」，
> 其 E4 参考值 96.79% 已被 C-7 证伪（k-means 退化），1 比特天花板又被 C-9c 校正。
> v1 不再有效，原文移入 git 历史；本 v2 阈值与决策备忘录一致，**不得事后修改**。

## 1. 待检验假设（v2）

| 编号 | 假设 | 来源 |
|---|---|---|
| **G1** | 真实平台 7 原子单元、2 比特符号（λ₂/Fiedler 平衡码本），单点丢失（≤14%）后保持率 ≥0.50 且净增益 ≥0.05 且 CI 下界 > 多数基线 且 effective_K≥2 | C-9c：0.6300（E4） |
| **G2** | 给定目标 λ₂ 分位，可控写入命中率显著高于随机（≥3× 随机基线 且 p<0.01） | 从未演示，决定性缺口 |
| **G3** | 1 比特模式（K=2），双点丢失（≤33%）后保持率 ≥0.60 | C-9c：0.7314（E4） |

**已证伪、不再检验**：精确谱指纹抗抽取（C-1）、旧口径「1 比特 96.79%」（C-7）、
2 比特在 29% 丢失下成立（C-9c：0.4856 失败）。不得写回待检验项。

## 2. 主指标与阈值（固定，与 analyze_c2.py 一致）

| 指标 | 定义 | 通过 | 失败 |
|---|---|---|---|
| 读出门禁 | baseline 符号正确率 | ≥ 0.95 | < 0.95 → `FAIL_READOUT` |
| **G1** | one_loss 保持率 | ≥ 0.50 **且** net_gain ≥ 0.05 **且** Wilson CI 下界 > majority_baseline **且** effective_K ≥ 2 | 任一不满足 → G1 FAIL |
| **G2** | write_target 命中率 | ≥ 3× (1/n_targets) **且** 二项近似 p < 0.01 | 否则 G2 FAIL |
| **G3** | two_loss 保持率 | ≥ 0.60 | < 0.60 → G3 FAIL |
| 样本量 | baseline/one_loss/two_loss 各 ≥ 100；write_target ≥ 50 | — | 不足 → `INSUFFICIENT_DATA` |
| 可区分度 | sigma_separation 中位数 | ≥ 3σ | < 3σ 记警告（不单独否决） |

码本健康度（C-009 强制回执字段）：`effective_K` / `majority_baseline` / `net_gain` / `wilson_ci_low`。

## 3. 数据模型

CSV 列：`run_id, condition, symbol_written, symbol_read, readout_confidence,
sigma_separation, atom_count, timestamp, notes`

`condition` 允许 `baseline` / `one_loss` / `two_loss` / `write_target`；其它值忽略。
原始 CSV 必须原样归档，不得清洗后覆盖。

## 4. 步骤

1. 7 个光镊位点构成目标连接图（从码本 λ₂/Fiedler 平衡分位代表类反查边集）。
2. **G2 写入**：按目标 λ₂ 分位制备态，重复 ≥50 次（write_target）。
3. **基线**：无扰动读出 ≥100 次。
4. **G1**：随机移除 1 个原子（保留空位点），≥100 次读出。
5. **G3**：随机移除 2 个原子，≥100 次读出。
6. 运行 `python3 analyze_c2.py --data <csv> --out receipt.json`。

## 5. 判定与止损

- 样本不足 → `INSUFFICIENT_DATA`，不解读任何指标；
- 读出门禁失败 → `FAIL_READOUT`，先排查；
- **Go** = G1 与 G2 同时 PASS（G3 为加分项）；**No-Go** = 任一 FAIL → 路线 C 降级为图编码公共品；
- 数据模糊时只允许在预注册最大样本内补测，**不得换不变量重开实验救结论**；
- 机时超出 `BUDGET.md` 上限须重新评审。

## 6. 平台最低要求

中性碱金属（Rb87/Cs）光镊阵列；可重构几何 **≥7 位点**（含 1 个可保留空位）；
Rydberg 阻塞半径可调以定义边；支持受控单点丢失；荧光/图像读出；经典版本不要求长 T₂。

## 7. 纪律

- 无真实 CSV 之前，所有结果字段只能是 `EXTERNAL_NOT_RUN`。
- 不得把目标值写成实测值；回执必须带 `scope` 与码本健康度四字段。
- 本 v2 阈值改动依据决策备忘录（台账已记），属**版本升级**而非事后挪阈值。
