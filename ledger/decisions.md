# append-only 决策台账 · 流动拓扑存储

- 2026-12-22 · S0 · 灵感 `I-001`：从 TOE `framework/07_applications.md` 的局限出发，提出"谱指纹作为信息载体" · 来源：https://github.com/YIMENGLAOSHI/research-os/blob/main/TOE-MAPPING.md §3
- 2026-12-22 · S1 · 机制链确定：因果网络→拉普拉斯谱→整数不变量→全息码；关系标记 `STRUCTURAL_ANALOGY`；`137` 明确不用
- 2026-12-22 · S2 · 猜想卡 C-001 登记，含两条证伪条件（唯一性、抗抽取）
- 2026-12-22 · S3 · 田忌赛马定位：只选"特殊优势"，牺牲容量/通用性/企业客户
- 2026-12-22 · S4 · 四门评审：证据门 PASS（教科书+公开实验积木）、缺口门 PASS（G2/G4）、猜想门 PASS（有证伪条件）、交付门 PASS（零硬件两周内）→ `GO`
- 2026-12-22 · S5 · 预注册：`experiments/C1_谱唯一码本/METHOD.md`，阈值引自执行前已写好的假设清单
- 2026-12-22 · S6 · C-1 执行：唯一性 PASS（叠加度序列后 n≤6 完全区分）；抗抽取 REFUTED（1.45% < 50%）
- 2026-12-22 · S6′ · C-1b 探查（失败触发）：简并码本 K=2 时 1 bit、2 顶点丢失保持率 96.79%；K=4 崩塌至 15.60%
- 2026-12-22 · S8 · 产品定义强制修改：从"7 bit/单元抗抽取"改为"1 鲁棒 bit/单元 + 阵列寻址 + 不可克隆标识"
- 2026-12-22 · S9 · 回流：C-001 状态更新；新灵感入池（简并相变是否普适）；C-2 协议改写为验证 1 比特单元
- 2026-12-22 · S5 · C-3 预注册：六种不变量 × K=2/4/8，2 比特主阈值 50%（`C3_不变量筛选/METHOD.md`）
- 2026-12-22 · S6 · C-3 执行（14.2 秒）：MOM K=2 复现 96.79%；5 个合格候选的 K=4 全部 < 50%（最佳 LAM2 0.3466，随机 0.25）→ H-C3b 成立，1 比特上限
- 2026-12-22 · S6 · C-3 执行澄清（append-only）：装置有效性以基线 MOM@K=2 判定；WIEN 自身 K=2 不合格属候选淘汰，不是装置失效；阈值与假设未改，见 METHOD.md §9
- 2026-12-22 · S8 · L0/L1 交付：FTS-PROTO-0.1 + tools/fts.py（encode/verify/selftest），自检 PASS，2340 次验证保持率 0.9679；码本 SHA-256 f2b88f1e…
- 2026-12-22 · S7 · C-2 外协五件套就绪：PREREGISTRATION / data_template / analyze_c2.py / BUDGET / METHOD；空数据回执 EXTERNAL_NOT_RUN / INSUFFICIENT_DATA，未向任何平台询价
- 2026-12-22 · S9 · 回流闭环：research-os 的 C-001 改 PARTIALLY_REFUTED，新增 C-006(SUPPORTED) 与 C-007(OPEN)；灵感 I-002/I-003/I-004；新增外协实验包模板；索引生成器重跑校验通过（7 条猜想）
- 2026-12-22 · S9 · 项目状态 RUNNING → VERDICTED；失败史（C-1 抗抽取证伪、C-3 2 比特证伪）与成果一并发布，不删不改历史行
