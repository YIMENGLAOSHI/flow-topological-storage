# 复现指南（REPRODUCE）

本仓库所有实验均可从源码完整复现，无隐藏数据、无手工步骤。
固定随机种子 `SEED = 20261222`，同一环境下输出逐字节可比。

## 环境

- Python ≥ 3.10（实测 3.13.12 / Windows）
- 依赖锁定在 [`requirements.txt`](requirements.txt)：

```bash
pip install -r requirements.txt
```

**必须用 networkx==3.7**：WL 哈希在 networkx 3.5 因上游 bugfix 改变了输出，
旧版本复现不出仓库中的哈希碰撞数据。

## 一键复现

```bash
python run_all.py
```

依次运行 13 个实验脚本（C-1/C-1b/C-3/C-4~C-8/C-9a~C-9c），
每个脚本在自己目录写出机器可读的 `results*.json`。总耗时约 12–15 分钟。
退出码 0 表示全部脚本正常跑完；**科学判定（SUPPORTED/REFUTED）写在 JSON 里，
不由 run_all.py 决定**。

## 单独复现某个实验

```bash
cd experiments/C9_标准方法极限
python c9a_uniqueness.py        # 唯一性普查 -> results_c9a.json
python c9b_robustness.py        # 扰动识别 -> results_c9b.json
python c9c_invariant_ablation.py # 标准不变量消融 -> results_c9c.json
```

C-4~C-8（零依赖版）：

```bash
cd experiments/C4_极限压力测试
python fts_lab.py               # 库自检
python c7_balanced.py --out c7.json
python c8_stress_balanced.py --out c8.json
```

## 数据源

| 实验 | 数据 | 来源 |
|---|---|---|
| C-1/C-3/C-4~C-8 | n=6 全部 156 个非同构图（及 n=7/8 扩展族） | 自写确定性枚举，与 OEIS A000088 对账 |
| C-9a~c | n≤7 全部非同构图（1044@n=7） | `networkx.graph_atlas_g()`（Read-Corneil atlas） |

全部是**穷举**，没有抽样，没有外部数据文件。

## 期望输出（校验点）

`results_c9c.json` 的 headline（n=7）应复现如下数量级（±浮点末位）：

| 扰动 | K2 最佳保持率 | K4 最佳保持率 | 2 比特判定 |
|---|---|---|---|
| del_v1 删 1 顶点 | ≈0.82 | ≈0.63 | SUPPORTED（FIEDLER） |
| del_v2 删 2 顶点 | ≈0.73 | ≈0.49 | REFUTED |
| del_e1 删 1 边 | ≈0.88 | ≈0.71 | SUPPORTED（SPECTRAL_RADIUS） |
| del_e2 删 2 边 | ≈0.79 | ≈0.49 | REFUTED |

`results_c9a.json` 应显示：WL 哈希碰撞率 ≈4.8%、谱+度 ≈6.1%、
TDA ≈98.8%、融合 ≈3.9%（全部 REFUTED 唯一标识，1241 图口径）。

若数值对不上：先确认 networkx 版本，再确认 Python 浮点为 IEEE-754 双精度。

## 与预注册的关系

每个实验的 `METHOD.md` 是预注册（判定阈值写在跑之前）。
执行中若需澄清，一律以 **append-only 的「执行澄清」小节**追加，
不改写原文阈值。历史结果文件保留原文 + 勘误头，不删不改。

## 范围声明

所有数字都是**经典图模型**下的统计量。真实原子平台（C-2）状态
`EXTERNAL_NOT_RUN`，本仓库任何脚本都不模拟、不预测物理平台读数。
