# 流动拓扑存储 · Flow Topological Storage

> 🏠 [账户主页](https://github.com/YIMENGLAOSHI) ｜ 🗂 [全目录 garden-index](https://github.com/YIMENGLAOSHI/garden-index) ｜ 📜 [运营登记 garden-registry](https://github.com/YIMENGLAOSHI/garden-registry)

> `research-os` 流水线的第一个项目 · 编号 18 · 2026-12-22
> 状态：`CORRECTED -> RE-VERIFIED` —— C-4~C-8 证伪「1 比特」后，
> C-9 标准方法极限实验**推翻「1 比特天花板」**：λ₂/聚类系数平衡码本下
> **2 比特抗单顶点丢失成立（0.63）**；见 `experiments/C9_标准方法极限/RESULTS.md`
> 总览：[`docs/走通报告.md`](docs/走通报告.md)

## 一句话

把信息写进**原子连接图的全局不变量**。极限压测后的诚实定位：
**唯一图标识成立**（n≤6 谱+度序列 100% 区分）；「抗原子丢失的鲁棒存储」被证伪；
仅**单条边删除**下有弱的 2 比特信号（0.5385，基线 0.25，原理验证级）。

## 田忌赛马定位

不跟硬盘比容量，不跟 DNA 比密度，不跟量子存储器比保真。
不比检索身份（已证伪），比**符号级抗丢失**：≤14% 丢失存 2 比特，≤33% 丢失存 1 比特。
载体不变量为 λ₂（主）+ 聚类系数（备），均为教科书标准量。

详见 [`docs/田忌赛马定位.md`](docs/田忌赛马定位.md)。

## 当前判定（关键）

| 项 | 结果 |
|---|---|
| 谱指纹唯一性 | ✅ SUPPORTED（n≤6）：标准库复现 0 碰撞；n=7 起 38 图碰撞 |
| 检索级抗抽取 | ❌ REFUTED（C-9b）：20,698 次删除查询 top-1 ≈ 随机（0.01–0.17%） |
| 原「1 比特 96.79%」 | ❌ REFUTED（C-7）：k-means 退化（簇 [155,1]） |
| 「1 比特天花板」 | ❌ **REFUTED（C-9c）**：λ₂ 标准码本下 2 比特抗单顶点丢失 **0.6300** ✅ |
| 2 比特 / 14% 丢失 | ✅ SUPPORTED：FIEDLER 0.6300、TRANSITIVITY 0.5913（n=7，穷举） |
| 2 比特 / 29% 丢失 | ❌ REFUTED：最佳 0.4856 < 0.50 |
| 1 比特 / 29% 丢失 | ✅ SUPPORTED：0.7314（净增益 +0.23） |
| 加权突破 2 比特 | ❌ PARTIALLY_REFUTED（C-6b 消融：信号来自固定权重标签） |
| L0/L1 交付 | ✅ [`FTS-PROTO-0.3`](docs/协议规范.md) + [`tools/fts.py`](tools/README.md) + 一键复现 [`run_all.py`](REPRODUCE.md) |

权威数据见 [`experiments/C9_标准方法极限/RESULTS.md`](experiments/C9_标准方法极限/RESULTS.md)
（C-4~C-8 结果保留为不变量消融的对照组）。

**产品定义 0.3**：「2 比特/单元（≤14% 原子丢失）+ 降级 1 比特/单元（≤33%）」，主载体不变量 λ₂。

**总判定：HOLD（暂缓）**——仿真层部分成立、产品层不可行，等 C-2 真实平台按预注册判据出数后判 Go/No-Go。详见 [`docs/决策备忘录.md`](docs/决策备忘录.md)。

## 目录

| 路径 | 内容 |
|---|---|
| `docs/立项说明书.md` | 按四门评审写法的主立项书 |
| `docs/田忌赛马定位.md` | 不比什么、比什么、凭什么赢 |
| `docs/TOE推导与猜想.md` | 理论机制链、关系标记、C-001 猜想卡 |
| `docs/产品定义.md` | L0/L1 产品、付费方、边界声明 |
| `docs/协议规范.md` | FTS-PROTO-0.2 开放协议、码本健康度、回执格式 |
| `docs/走通报告.md` | S0–S9 全闭环报告与上线清单 |
| `docs/决策备忘录.md` | **Go/No-Go 判定书（HOLD）：判据阈值 + 分支动作** |
| `docs/不立专利说明.md` | 统一纪律：不申请、不持有权益 |
| `experiments/C1_谱唯一码本/` | 零硬件实验：代码 + 预注册 + 结果（可复跑） |
| `experiments/C3_不变量筛选/` | 不变量交叉验证 + 0.1 遗留码本 `codebook.json`（已判退化，仅供复现失败史） |
| `experiments/C4_极限压力测试/` | 极限压测 C-4~C-8（不变量消融对照组） |
| `experiments/C9_标准方法极限/` | **标准方法权威实验 C-9a/b/c：WL/谱/TDA/sklearn 全穷举** |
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
