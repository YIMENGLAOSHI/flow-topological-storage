# C9 — 标准方法极限实验（METHOD）

> 预注册日期：2026-12-22 · 状态：`EXECUTED`
> 目的：用**文献标准方法与成熟库**重做"唯一性 / 鲁棒性 / 容量上限"三件事，
> 不再手搓不变量。验证 C-4~C-8 的修正结论是本质限制，还是自造方法的伪影。

## 0. 方法来源（不独立探索）

| 方法 | 文献 | 实现 |
|---|---|---|
| WL 图哈希/子树核 | Weisfeiler & Lehman 1968；Shervashidze et al. 2011 | `networkx.weisfeiler_lehman_graph_hash` |
| 拉普拉斯谱 | Fiedler 1973；Chung 1997《Spectral Graph Theory》 | `scipy.linalg.eigvalsh` + `networkx.laplacian_matrix` |
| 持续同调指纹 | Edelsbrunner & Harer 2008（TDA 综述）；稳定性定理 | `gudhi.RipsComplex`（最短路度量 Vietoris-Rips） |
| 平衡码本聚类 | Arthur & Vassilvitskii 2007（k-means++） | `sklearn.cluster.KMeans(n_init=20)` + 质心最近邻解码 |
| 全部非同构图 | Read & Corneil 1977（graph atlas） | `networkx.graph_atlas_g()`（n≤7，1044@n=7） |

## 1. 数据集

`networkx.graph_atlas_g()` 全部非同构图：
- n=6：156 个（含空边图）/ 155 非空
- n=7：1043 个（含空边图）
- 合计 1231 非空（c9b）/ 1241（c9a 含 n=4）

比 C-1~C-8 的 156@n=6 扩大约 **8 倍**，且是穷举而非抽样。

## 2. 三个实验

### C9a 唯一性普查
四种指纹（WL 哈希 / 谱+度 / TDA / 融合）对全部图的碰撞率。
判定：collision_rate=0 → SUPPORTED；≤1% → WEAK；>1% → REFUTED。

### C9b 扰动识别
穷举全部单顶点删除（8396）+ 单边删除（12302），测：
1. WL 哈希精确匹配率（预期 ≈0：哈希是离散量，文献已知性质）
2. 最近邻检索 top-1（谱+度 / TDA 特征空间，与 1231 类随机基线比较）
3. 平衡符号解码 K=2/4（Fiedler 值秩分位码本，最近质心；强制报多数基线与净增益）

### C9c 标准不变量消融（判定 C-006「1 比特天花板」）
七个文献标准标量（FIEDLER / SPECTRAL_RADIUS / MEAN_DEGREE / MOM / EDGES /
DIAMETER / TRANSITIVITY）× K=2/4 平衡码本 × 四种扰动（删 1/2 顶点、删 1/2 边），
n=6 与 n=7 分开报告。

**判定阈值沿用 C-3/C-7 原文一字不改**：保持率 ≥ 0.50 且净增益 ≥ 0.05 且
CI 下界 > 多数基线 → SUPPORTED。

若任一标准不变量在 K=4 且删 2 顶点下 SUPPORTED → C-006「天花板」被推翻；
若全部 REFUTED → 天花板在标准方法下依然成立（排除自造方法伪影）。

## 3. 执行澄清（append-only）

1. `gudhi.SimplexTree` 的 API 名是 `persistence_intervals_in_dimension`
   （脚本初稿误写 `persistence_intervals_in_dim`），已修正后全量重跑。
2. atlas 计数：含/不含空边图的口径差异在脚本注释与结果 JSON 中标注；
   c9a 用非空 1241（含 n=4），c9b 用非空 1231（n=5..7），c9c 含空边图按 n 分层。
3. 网络环境：`networkx` 3.7 WL 哈希与 3.5 前版本不兼容（官方注明 bugfix），
   requirements.txt 已锁版本，复现者必须用 networkx==3.7。

## 4. 边界

- atlas 只到 n=7；n≥8 无穷举图库，结论不外推。
- WL 哈希的"碰撞"指 1-WL 不可区分（如正则图），不是实现 bug。
- TDA 指纹为最短路 VR + H0/H1 持续条码统计（4+5 维），不是完整持久图。
- 所有保持率都是经典图模型下的统计量，不是物理平台测量。
