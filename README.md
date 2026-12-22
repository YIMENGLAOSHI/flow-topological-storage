# 流动拓扑存储 · Flow Topological Storage

> `research-os` 流水线的第一个项目 · 编号 18 · 2026-12-22
> 状态：`VERDICTED` —— S0–S9 全部走通；S7 外协包已就绪但 `EXTERNAL_NOT_RUN`
> 总览：[`docs/走通报告.md`](docs/走通报告.md)

## 一句话

把信息写进**原子连接图的全局不变量**，让载体可以流动、局域抽取难以破坏、读出必然扰动——做固态硬盘原理上做不到的事。

## 田忌赛马定位

不跟硬盘比容量，不跟 DNA 比密度，不跟量子存储器比保真。比的是：**不可克隆 + 抗抽取 + 可随载体运输**。

详见 [`docs/田忌赛马定位.md`](docs/田忌赛马定位.md)。

## 当前判定（关键）

| 项 | 结果 |
|---|---|
| 谱指纹唯一性 | ✅ 通过：叠加度序列后 n≤6 完全区分 156 个非同构图 |
| 抗 30% 抽取 | ❌ **证伪**：精确匹配率仅 1.45%（阈值 50%） |
| 修正路线 | ✅ 简并码本：1 bit / 6 原子单元，2 顶点丢失保持率 **96.79%** |
| 1 比特上限 | ✅ C-3 六种不变量交叉验证，2 比特全部失败（最佳 34.66% < 50%） |
| L0/L1 交付 | ✅ [`FTS-PROTO-0.1`](docs/协议规范.md) + [`tools/fts.py`](tools/README.md) 自检通过 |

完整数据见 [`experiments/C1_谱唯一码本/RESULTS.md`](experiments/C1_谱唯一码本/RESULTS.md)
和 [`experiments/C3_不变量筛选/RESULTS.md`](experiments/C3_不变量筛选/RESULTS.md)。

**因此产品定义已修改**：从「7 bit/单元的抗抽取存储」改为「1 个鲁棒比特/单元 + 阵列寻址 + 不可克隆标识」。

## 目录

| 路径 | 内容 |
|---|---|
| `docs/立项说明书.md` | 按四门评审写法的主立项书 |
| `docs/田忌赛马定位.md` | 不比什么、比什么、凭什么赢 |
| `docs/TOE推导与猜想.md` | 理论机制链、关系标记、C-001 猜想卡 |
| `docs/产品定义.md` | L0/L1 产品、付费方、边界声明 |
| `docs/协议规范.md` | FTS-PROTO-0.1 开放协议、码本哈希、回执格式 |
| `docs/走通报告.md` | S0–S9 全闭环报告与上线清单 |
| `docs/不立专利说明.md` | 统一纪律：不申请、不持有权益 |
| `experiments/C1_谱唯一码本/` | 零硬件实验：代码 + 预注册 + 结果（可复跑） |
| `experiments/C3_不变量筛选/` | 不变量交叉验证 + 机器可读码本 `codebook.json` |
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

cd ../../tools
python3 fts.py selftest
python3 fts.py verify --invariant MOM --K 2 --removed 2
```

零依赖，Python 3 标准库即可，全套约 40 秒。

## 边界

- TOE 的理论与本项目的关系是 `STRUCTURAL_ANALOGY`，不是数学推导。
- `α⁻¹ = 137` 是 TOE 的占位定义，**不是本项目前提**。
- 当前实验结果是经典数值，不代表真实原子平台已验证。
- 本项目无企业客户；潜在付费方是研究机构与政府计划。
