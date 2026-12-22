# 流动拓扑存储 · Flow Topological Storage

> `research-os` 流水线的第一个项目 · 编号 18 · 2026-12-22
> 状态：`CORRECTED` —— S0–S9 走通后追加零硬件极限压力测试（C-4~C-8），
> **核心「1 比特鲁棒」声明已被证伪并修正**；见 `experiments/C4_极限压力测试/RESULTS.md`
> 总览：[`docs/走通报告.md`](docs/走通报告.md)

## 一句话

把信息写进**原子连接图的全局不变量**。极限压测后的诚实定位：
**唯一图标识成立**（n≤6 谱+度序列 100% 区分）；「抗原子丢失的鲁棒存储」被证伪；
仅**单条边删除**下有弱的 2 比特信号（0.5385，基线 0.25，原理验证级）。

## 田忌赛马定位

不跟硬盘比容量，不跟 DNA 比密度，不跟量子存储器比保真。
原设想比「抗抽取」，但 C-4~C-8 已证伪该优势；目前唯一站得住的是**可随载体流动的唯一图指纹**，
以及在「连接关系受扰」而非「原子丢失」场景下的弱信号。

详见 [`docs/田忌赛马定位.md`](docs/田忌赛马定位.md)。

## 当前判定（关键）

| 项 | 结果 |
|---|---|
| 谱指纹唯一性 | ✅ SUPPORTED：叠加度序列后 n≤6 完全区分 156 个非同构图 |
| 抗 30% 抽取 | ❌ REFUTED：精确匹配率仅 1.45% |
| 原「1 比特 96.79%」 | ❌ **REFUTED（C-7）**：k-means 退化（簇 [155,1]，净增益 −0.0256） |
| 平衡码本 1 比特抗顶点丢失 | ❌ REFUTED：0.3152 < 0.5 基线 |
| 2 比特抗单条边删除 | ⚠️ SUPPORTED（原理验证）：0.5385，CI [0.46,0.61]，基线 0.25 |
| 加权突破 2 比特 | ❌ PARTIALLY_REFUTED（C-6b 消融：信号来自固定权重标签） |
| L0/L1 交付 | ✅ [`FTS-PROTO-0.2`](docs/协议规范.md) + [`tools/fts.py`](tools/README.md)，自检 PASS 且明确报退化 |

完整数据见 [`experiments/C4_极限压力测试/RESULTS.md`](experiments/C4_极限压力测试/RESULTS.md)（当前权威）。

**产品定义已在 0.2 修正**：从「1 鲁棒比特/单元」降级为「流动拓扑唯一指纹 + 连接扰动下的弱鲁棒编码」。

## 目录

| 路径 | 内容 |
|---|---|
| `docs/立项说明书.md` | 按四门评审写法的主立项书 |
| `docs/田忌赛马定位.md` | 不比什么、比什么、凭什么赢 |
| `docs/TOE推导与猜想.md` | 理论机制链、关系标记、C-001 猜想卡 |
| `docs/产品定义.md` | L0/L1 产品、付费方、边界声明 |
| `docs/协议规范.md` | FTS-PROTO-0.2 开放协议、码本健康度、回执格式 |
| `docs/走通报告.md` | S0–S9 全闭环报告与上线清单 |
| `docs/不立专利说明.md` | 统一纪律：不申请、不持有权益 |
| `experiments/C1_谱唯一码本/` | 零硬件实验：代码 + 预注册 + 结果（可复跑） |
| `experiments/C3_不变量筛选/` | 不变量交叉验证 + 0.1 遗留码本 `codebook.json`（已判退化，仅供复现失败史） |
| `experiments/C4_极限压力测试/` | **极限压测 C-4~C-8：修正核心声明的权威证据** |
| `experiments/C2_中性原子阵列验证/` | 外协五件套（预注册/数据模板/分析脚本/预算/协议），`EXTERNAL_NOT_RUN` |
| `tools/fts.py` | L1 参考实现：encode / verify / selftest |
| `ledger/decisions.md` | append-only 决策记录 |

## 复跑

```bash
cd experiments/C1_谱唯一码本
python3 c1_codebook.py --out results.json
python3 c1b_degenerate.py

cd ../C3_不变量筛选
python3 c3_invariants.py --out results_c3.json

cd ../C4_极限压力测试
python3 fts_lab.py
python3 c7_balanced.py --out c7.json
python3 c8_stress_balanced.py --out c8.json

cd ../../tools
python3 fts.py selftest
python3 fts.py verify --invariant MOM --K 2 --removed 2
```

零依赖，Python 3 标准库即可。

## 边界

- TOE 的理论与本项目的关系是 `STRUCTURAL_ANALOGY`，不是数学推导。
- `α⁻¹ = 137` 是 TOE 的占位定义，**不是本项目前提**。
- 当前实验结果是经典数值，不代表真实原子平台已验证。
- 本项目无企业客户；潜在付费方是研究机构与政府计划。
- **0.2 修正**：不得再引用「96.79% 1 比特」作为能力声明；引用时必须附带 C-7 证伪结论。
