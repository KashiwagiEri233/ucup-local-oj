# UC26WC1 校准黑盒本地 OJ 评测套件 (`local_oj`)

独立、自包含的 UC26WC1 16-QAM LDPC 译码器本地黑盒评测工具，已针对真实线上 OJ（`#01..#12`）完成分布、拓扑、SNR 与单线程耗时校准，用于防过拟合、防虚高刷分与合规划定。

---

## 目录结构

| 文件 | 说明 |
|---|---|
| `local_oj.py` | 5 门控黑盒评测主脚本（默认从自身所在目录加载生成器与基线库） |
| `oj_gen.cpp` / `oj_gen.exe` | 16-QAM Log-MAP AWGN + `H=[P\|I_M]` 校准数据生成器（`rw=7`，精确匹配线上 `c4` 分布） |
| `oj_baselines.json` | 历史已校准基线数据（含 `v23_s50_par`、`v24_s50_du`、`v25_s50_tri`、`v26_s50_ising2b`） |
| `README.md` | 本说明文档 |

> **可选官方数据集**：`OFF19_RW7`（20 个官方 `rw=7` 文件）与 `--ood`（`All36`）需要 `publish.in`、`publish.ans` 与 `publish_20261125/`。脚本会自动探测**当前目录**或**上级目录**是否存在上述文件，也可通过 `--data-dir <路径>` 手动指定；若目录不存在则自动跳过官方文件评测，不影响合成套件运行。

---

## 快速开始

### 1. 标准评测（默认 4 组 `REAL` + `LO/HI` SNR 压力 + 官方 `rw=7`）
```powershell
python local_oj.py ..\solution.cpp --vs v24_s50_du
```

### 2. 完整 5 门控释放验收（推荐提交前必跑）
```powershell
python local_oj.py ..\solution.cpp --vs v26_s50_ising2b --full --time --sse2 --edge --ood
```

### 3. 保存新基线
```powershell
python local_oj.py ..\solution.cpp --vs v26_s50_ising2b --save-baseline my_cand --full --time --ood
```

### 4. 查看本地 vs 线上 OJ 校准对齐报告
```powershell
python local_oj.py --calibration-report
```

---

## 常用参数

| 参数 | 默认值 | 说明 |
|---|---|---|
| `source` | — | 待测 C++ 源码路径（使用 `g++ -O2 -std=c++17 -Wall -Wextra -Werror` 编译为黑盒二进制并通过 stdin/stdout 评测） |
| `--vs <name>` | `v24_s50_du` | 与 `oj_baselines.json` 中哪条基线做配对统计检验（如 `v24_s50_du`、`v26_s50_ising2b`） |
| `--save-baseline <name>` | 无 | 将本次完整结果写入 `oj_baselines.json` |
| `--full` | 关闭 | 追加跨拓扑评测：`G6_S6`（`c4=0` Girth-6）与 `STD_S7`（`c4≈160`） |
| `--ood` | 关闭 | 追加隔离的 `All36` 护栏（包含非 OJ 机制 `R2/R3/R5/R6`，**不计入** `OJ-12` 权重） |
| `--sse2` | 关闭 | 额外以 `-DFORCE_SSE2` 编译并在 `REAL_S0` 上校验 AVX2 与 SSE2 数值一致性 |
| `--edge` | 关闭 | 运行 5 项结构与批独立性测试（题面样例1、零叶图、高密度、孤立点、`B={1,2,3,5,7,9}` 逐码字独立性） |
| `--time` | 关闭 | 单线程无竞争运行 `B=500` 12 档，预测线上 OJ 单点耗时（对比 `120s` 上限） |
| `--workers <N>` | `6` | 并发评测进程数 |
| `--data-dir <dir>` | 自动探测 | 指定包含 `publish.in`、`publish.ans`、`publish_20261125/` 的目录 |
| `--calibration-report` | 关闭 | 打印历史实测提交（`v23` / `v24` / `v25`）的本地与线上逐点对齐表 |

---

## 测试集与 5 道晋级门控（Promotion Gates）

### 评测分布（精确对齐线上 `#01..#12`）
- 码长与码率：`N ∈ {648, 1296, 1944, 3888}` × 码率 `{1/2, 2/3, 3/4}`，行重 `rw=7`（对应 `R4 / R1 / R0`），结构 `H=[P|I_M]`，每档 `B=500`。
- 4 组独立主套件 `REAL_S0..S3`（共 `24,000` 个码字）+ 2 组 SNR 带宽压力套件 `LO_S4 (-0.20 dB)`、`HI_S5 (+0.35 dB)` + 20 个官方真实 `rw=7` 文件（`publish.in` + `publish_20261125` 中 19 个 `rw=7` 文件）。

### `PROMOTE` 判定标准（必须全部通过）
1. **`G1_REAL`（主线真实显著增益）**：`REAL_S0..3` 均值 `dK >= +3,000`、配对 `t >= +2.50`、`4/4` 套全胜、最差单套 `>= +1,000`、且保守单次线上提交胜率 `P(Live > 0) >= 85%`。
2. **`G2_SNRBAND`（全 SNR 带宽泛化）**：`LO_S4` 与 `HI_S5` 均不可低于 `-500`，两者之和 `> 0`，且任意 `R4` 单点在 `LO/HI` 下不得出现 `< -2,000` 的过拟合跌落。
3. **`G3_OFF19_RW7`（官方真实图护栏）**：19 个官方 `rw=7` 文件总分变化 `>= -1,000`，`publish.in` 变化 `>= -300`。
4. **`G4_COLLATERAL`（未改动机制无连带损伤）**：`R1` 或 `R0` 不可出现 `d < -150` 且 `t <= -2.0` 的显著退化。
5. **`G5_COMPLIANCE`（静态合规检查）**：源码大小 `< 512 KiB`、零违禁词正则命中（`atanh`、`pam4`、`bitflip`、`minsum`、`v2c`/`c2v`、`#pragma omp` 等）、保留 `(void)snr;`、`STEPS = 50`、`cur_ntraj = 6`。

---

## 环境依赖
- **Python**: 3.10+（仅使用标准库，无需 `numpy`）
- **C++ 编译器**: `g++`（支持 `-std=c++17`、`AVX2+FMA` 与 `SSE2`）
- 若 `oj_gen.exe` 缺失或 `oj_gen.cpp` 更新，`local_oj.py` 会自动调用 `g++ -O2 -std=c++17` 重新编译生成器。
