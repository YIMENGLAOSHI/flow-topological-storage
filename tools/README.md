# L1 参考工具 · fts.py

零依赖、确定性、可复跑的 1 比特流动拓扑符号编解码器，实现 [`docs/协议规范.md`](../docs/协议规范.md)。

## 依赖

Python 3.8+，仅标准库。无 numpy / networkx / yaml。

## 命令

```bash
# 自检：校验码本、156 类图集、2-顶点保持率 ≥ 0.90
python3 fts.py selftest

# 编码：把连接图映射为符号
python3 fts.py encode --edges "0-1,1-2,2-3,3-4,4-5"

# 从 JSON 边集编码
python3 fts.py encode --graph-json edges.json --invariant COMB --K 2

# 抗抽取验证（枚举 156 类 × 15 种 2 顶点丢失 = 2340 次）
python3 fts.py verify --invariant MOM --K 2 --removed 2 --out verify_demo.json
```

`--codebook` 可覆盖默认码本路径。所有命令输出机器可读 JSON。

## 实测自检结果（2026-12-22）

- `selftest`：`PASS`，156 类，`MOM`@K=2 的 2 顶点保持率 0.9679
- `verify`：`PASS`，2340 次试验，0.9679，随机基线 0.5
- 用时：约 15 秒（含图枚举）

## 边界

`verify` 测的是经典图模型，不是物理平台。回执中的 `scope` 字段不可省略。
K=4/8 码本虽已随 C-3 导出以供研究，但**不得**用于容量声明。
