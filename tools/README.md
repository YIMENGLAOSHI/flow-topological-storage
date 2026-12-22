# L1 参考工具 · fts.py（FTS-PROTO-0.2）

零依赖、确定性、可复跑的流动拓扑图指纹工具，实现 [`docs/协议规范.md`](../docs/协议规范.md)。

> 0.2 修正：0.1 曾把退化码本的 0.9679 报成「1 比特鲁棒」。
> 现在所有回执都带 `effective_K / majority_baseline / net_gain`，
> 退化码本会被明确标记为 `DEGENERATE_CODEBOOK` / `FAIL`。

## 依赖

Python 3.8+，仅标准库。无 numpy / networkx / yaml。

## 命令

```bash
# 自检：校验码本、156 类图集，并输出 0.2 修正诊断
python3 fts.py selftest

# 编码：把连接图映射为符号（唯一标识用途）
python3 fts.py encode --edges "0-1,1-2,2-3,3-4,4-5"

# 从 JSON 边集编码
python3 fts.py encode --graph-json edges.json --invariant COMB --K 2

# 抗抽取验证（会输出净增益与退化诊断）
python3 fts.py verify --invariant MOM --K 2 --removed 2 --out verify_demo.json
```

`--codebook` 可覆盖默认码本路径。所有命令输出机器可读 JSON。

## 实测自检结果（2026-12-22，0.2 口径）

- `selftest`：`PASS`，156 类；明确诊断「0.1 码本退化，高保持率是恒定猜基线」
- `verify`（MOM/K=2/2 顶点）：`preservation=0.9679`，
  但 `majority_baseline=0.9936`、`net_gain=-0.0256`、`verdict=DEGENERATE/FAIL`
- 用时：约 15 秒（含图枚举）

## 边界

- `verify` 测的是经典图模型，不是物理平台；`scope` 字段不可省略。
- 0.1 遗留码本（C-3 生成）仅供复现失败史，**不得**用于容量声明。
- 当前唯一站得住的能力：唯一图标识（n≤6）与单条边删除下的弱 2 比特信号；
  后者见 `experiments/C4_极限压力测试/RESULTS.md`，不在本 CLI 中作为产品能力输出。
