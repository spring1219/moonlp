# `moonlp` v1.2.3 — 面向 `moonopt` 线性模型的纯 MoonBit 混合整数锥与二次优化扩展库

[![MoonBit CI](https://github.com/spring1219/moonlp/actions/workflows/ci.yml/badge.svg)](https://github.com/spring1219/moonlp/actions/workflows/ci.yml)
![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)
![Backends: wasm-gc | js | native](https://img.shields.io/badge/targets-wasm--gc%20%7C%20js%20%7C%20native-brightgreen.svg)

> **零外部依赖、全后端（`wasm-gc` / `js` / `native`）通用的纯 MoonBit 二阶锥规划（SOCP / 旋转二阶锥）、混合整数二阶锥规划（MISOCP）、凸二次约束规划（QCQP）与混合整数二次规划（MIQP）求解及强对偶证明扩展库**（可复用 `Freon793/moonopt@0.6.0` 线性模型并原地扩展，同时兼容 `.mps` / `.qps` / `.lp` 工业格式）。

---

## 首次使用

本地成品包含核心包 `spring1219-moonlp-1.2.3.zip` 和互通包 `spring1219-moonlp_interop-0.1.4.zip`。LP、QP、SOCP 和混合整数模型由核心包求解。需要导入 `moonopt` 线性模型或交接 MPS 文件时，再加入互通包。

安装 MoonBit 和 Node.js 后，在源码检出目录运行以下命令。使用交付包时，可先从其中的 Git bundle 克隆源码。

```bash
moon update
moon run src/examples --target js -- --case disk
```

正常结果是一行 JSON，`status` 为 `Optimal`，圆心约为 `(2, 1.178571)`，半径约为 `2.321429`。需要把 ZIP 接到其他工程时，参见[分发包与库外消费](#分发包与库外消费)。[数值容差与证书适用范围](#数值容差与证书)说明了如何解释残差及乘子。

## 实时示例与独立验证

运行 `moon run src/risk_demo --target js -- 5` 可观察允许超限概率为 5% 时的三项产量、利润、产能残差和对偶间隙。参数也支持 1 和 10。运行 `python verify/verify_live_risk.py` 会重新调用演示并与 SciPy 独立解比较。使用 `solve_socp_with_duals()` 可取得原模型各锥的乘子，再用 `verify_socp_certificate(solution, duals)` 单独验证。

运行 `moon run src/examples --target js -- --case disk` 会求解最小包围圆。成功时输出一行 JSON，`status` 为 `Optimal`，`cx` 和 `cy` 为圆心坐标，`radius` 为半径。运行 `python verify/verify_socp_misocp.py` 会实时求解该算例，核对解析圆心、半径及全部六个点的覆盖情况。无参运行 `moon run src/examples` 会展示完整算例。

运行 `moon run src/examples --target js -- --case robust-portfolio` 会求解稳健投资组合，风险厌恶系数为 `1.5`，单资产权重上限为 `0.5`。成功时输出一行 JSON，其中 `status` 为 `Optimal`，`weights` 依次对应 `US_Eq`、`Intl_Eq`、`Corp_Bond`、`Gov_Bond`、`REIT`、`Gold`，`risk` 和 `objective` 均为小数。验证脚本会实时核对权重约束、重算风险和目标，并与 SciPy 的独立最优值比较。

`moon run src/examples --target js -- --case <算例>` 还可运行以下十一项算例。成功时输出一行 JSON，含 `status`、`objective` 及下表中的决策向量。投资组合沿用上述六资产顺序。`selected`、`on`、`burn` 和 `fire` 保留求解器原始数值，Python 在解释二元决策前先检查整数性。

| 算例 | 决策向量 | 独立检查 |
| --- | --- | --- |
| `markowitz-qp` | `weights` | 权重界限、预算、收益下限和方差目标 |
| `cardinality-miqp` | `weights`、`selected` | 组合约束、选中与权重联动、基数和方差目标 |
| `vol-capped-misocp` | `weights`、`selected` | 组合约束、波动率上限、基数及收益目标 |
| `unit-commitment` | `dispatch`、`on` | 出力联动、负荷、备用和含固定项的二次成本 |
| `sparse-ridge` | `beta`、`selected` | 稀疏联动、基数、残差和岭惩罚 |
| `chance-constrained` | `x[3]` | 生产量非负、工时、95% 机会约束和利润 |
| `rocket-socp` | `ux[4]`、`uy[4]` | 状态转移、圆推力、速度界限和跟踪代价 |
| `rocket-misocp` | `ux[4]`、`uy[4]`、`burn[4]` | 圆推力与开关联动、最多两次点火和含点火项的代价 |
| `linear-mpc` | `u[8]` | 状态转移、控制与速度界限、跟踪代价 |
| `svm-dual` | `alpha[8]` | 乘子界限、标签平衡和对偶目标 |
| `hybrid-mpc` | `u[5]`、`fire[5]` | 状态转移、推力死区、最多三次点火和跟踪代价 |

机组向量顺序为 `Coal_Base`、`CCGT_Mid`、`Gas_Flex`、`Peaker_1`、`Peaker_2`，回归向量按设计矩阵第 0 至第 4 列排列。控制和开关向量按时间从第 0 步起排列，步长为 0.5。初速度均为零，线性和混杂 MPC 的初始位置为 2，两个圆推力算例的初始位置为 (2, 1.5)。`alpha` 按 SVM 模型中的样本顺序排列，前四个为正类，后四个为负类。Python 验证脚本重算可行性与目标，并用解析解、SciPy 或穷举检查最优值。

## 数值容差与证书

`solve_scaled()` 为连续 LP 应用 Ruiz 缩放，并将结果换回原单位。整数、二次及锥模型会调用各自的求解器，缩放报告为零轮。`solve_presolved()` 会将连续 LP 和凸 QP 的乘子按原始约束顺序及单位返回。使用 `to_mps_string_checked()` 时，约束可以命名为 `OBJ`，显式重名的约束会返回错误。

线性行先合并重复变量。QP、SOCP 与离线证书使用合并后系数的最大绝对值归一化。LP 单纯形使用二进制尺度来保留输入中的系数比，并用 Ruiz 平衡处理行内尺度差。全零系数行以右端绝对值为尺度，恒等行的尺度为 1。`Solution.dual` 按原行单位返回。所有离线证书的线性原始残差和乘子符号按归一化行报告，变量界限沿用变量单位，驻点和锥检验各用相应尺度。预处理收紧单变量界限后会恢复对应用户行的乘子，界限重合时乘子可以不唯一。SOCP 单变量等式的乘子按消元逆序恢复，由多个界限联合固定的变量可能缺少单独的原始行乘子。

`certify_lp_solution` 验证连续 LP。`certify_qp_solution` 验证连续凸 QP 或 LP。`verify_socp_certificate` 接收连续锥模型及对应的锥乘子，在线性或二次连续模型上可以传空的锥乘子数组。把整数模型交给这些接口会返回未认证结果。分支定界内部单独使用连续松弛判断界限，最终整数解的可行性可用 `verify_solution` 检查。

可导入的转换器位于 `spring1219/moonlp_interop/adapter`。检出本仓库后可通过 MoonBit 工作区依赖使用。MPS 交接请调用 `@adapter.write_mps_checked(model)`。上游 0.6.0 的写出器会略去绝对值达到 `1e29` 的外侧界限，受检入口对仍属有限的此类界限返回 `Err`，内存适配可保留这些界限。凸 QCP 的 LP 导出会检查回读能否保留各二次方向。对于 `(x+7y)^2 <= 1`，导出使用等价的二进制缩放，使读取器准确恢复该方向。其余严格共线的输入可允许有限相对舍入，在约 `1e12` 等大坐标且二次方向接近相消时，舍入可能改变临界点的可行性判定。独立方向会丢失或系数超出支持精度时，导出返回 `Err`。

### 规模基准

LP 和 QP 各用每行两个非零元的环形模型，规模为线性约束数。SOCP 由独立二维单位圆盘组成，规模为锥数。每次求解都核对解析最优值。以下为 Ubuntu 24.04.5 x86-64、Intel Core i5-1135G7、MoonBit 0.1.20261126、Node 22.23.2 的 JS release 实测。每档运行三个独立进程，耗时与峰值 RSS 分别取中位数，RSS 包含 Node 运行时。

| 模型 | 规模 | 变量数 | 每进程求解次数 | 总耗时（ms） | 峰值 RSS（KiB） |
| --- | ---: | ---: | ---: | ---: | ---: |
| LP | 32 | 32 | 20 | 36 | 56428 |
| LP | 64 | 64 | 20 | 35 | 59244 |
| LP | 128 | 128 | 20 | 70 | 64832 |
| QP | 32 | 32 | 5 | 49 | 61364 |
| QP | 64 | 64 | 5 | 138 | 86812 |
| QP | 128 | 128 | 5 | 337 | 111792 |
| SOCP | 16 | 32 | 5 | 55 | 59612 |
| SOCP | 32 | 64 | 5 | 126 | 98136 |
| SOCP | 64 | 128 | 5 | 395 | 149544 |

```bash
moon run src/scale_bench --release --target js -- 64
moon run src/scale_bench --release --target js -- --mode qp 64
moon run src/scale_bench --release --target js -- --mode socp 32
```

测量内存时先执行 `moon build --release --target js`，再运行 `/usr/bin/time -f 'RSS=%M KiB' node _build/js/release/build/spring1219/moonlp/scale_bench/scale_bench.js --mode qp 64`。将脚本后的参数换成上方对应的模型和规模，即可复现其他档位。

## 与 `Freon793/moonopt` 的真实代码级互通与原地扩展（`interop_moonopt/`）

本项目通过 MoonBit Workspace（[`moon.work`](moon.work)）在独立伴随模块 [`interop_moonopt/`](interop_moonopt/) 中**直接引入 `Freon793/moonopt@0.6.0`**（核心库 `spring1219/moonlp` 本身仍保持零外部依赖），提供内存转换器 `from_moonopt(@mopt_model.Model) -> @moonlp.Model` 和带界限检查的 MPS 交接（`write_mps_checked`）。以下三组端到端实验均直接对 `from_moonopt()` 转换所得的同一模型原地追加非线性/锥/离散约束，并随 CI 三后端自动执行 `moon run interop_moonopt`：

| 实测场景 | `Freon793/moonopt@0.6.0` 线性基线实测 | `spring1219/moonlp` v1.2.3 原地扩展后新增可用结果 |
| :--- | :--- | :--- |
| **1. 生产规划 → 95% 高斯机会约束 SOCP（主决策案例）** | 确定性 LP = `2333.33`（MPS 交接同解 `2333.33`；在模型高斯假设下产能超限概率 **`50%`**） | 经 `from_moonopt()` 原地追加 95% 机会约束 Lorentz 锥 → 安全最优 **`2046.98`**，超限概率严格降至 **`5.00%`**（Conic KKT=`true`，`gap≈2.26e-8`） |
| **2. 投资组合 → 波动率上限基数约束 MISOCP** | 线性最大收益 = `10.50%`（波动率 `18.4%`；`parse_mps(.qps QUADOBJ)` 直接报错拒绝） | 经 `from_moonopt()` 原地追加波动率锥 $\|\Sigma^{1/2}w\|_2\le 10.5\%$ 与限选 3 资产约束 → 全局最优 **`8.1105%`**（11 节点，`mip_gap=0`） |
| **3. 电力机组组合 → 二次煤耗成本精确核算 MIQP** | 线性化 MILP 成本 = `3220.00`（选中 3 机组出力 `80 / 55 / 5 MW`，忽略 $a_g p_g^2$） | 经 `from_moonopt()` 原地追加二次热耗曲线 → 精确核算总成本 **`3308.30`**（补全 `+88.30` 二次热耗，`mip_gap=0`） |

---

## 与 MoonBit 生态已有优化库（截至 2026-11-26）的边界对比

详细全生态排重对比见 [docs/comparison_with_moonopt.md](docs/comparison_with_moonopt.md)：

| 能力维度 | `Freon793/moonopt@0.6.0`（线性稀疏 LP/MILP） | `yujieMamba/moonqp`（连续 ADMM QP） | **`spring1219/moonlp` v1.2.3（本项目）** |
| :--- | :---: | :---: | :---: |
| **二阶锥规划（SOCP）** $\|A_k x+b_k\|_2 \le c_k^T x+d_k$ | 不支持 | 不支持 | **原生支持**（Nesterov-Todd 自缩放 Mehrotra 原始-对偶锥内点法 `solve_socp`） |
| **凸二次约束规划（QCQP）** $\frac{1}{2}x^T P x + q^T x \le r$ | 不支持 | 不支持 | **原生支持**（`add_quad_constraint` 主元 Cholesky 自动二阶锥提升） |
| **混合整数二阶锥（MISOCP / MIQCQP）** | 不支持 | **明确不支持** | **原生支持**（`solve_misocp`：B&B + 节点 SOCP 松弛 + 活动界传播） |
| **混合整数二次规划（MIQP）** | 不支持 | **明确不支持** | **原生支持**（`solve_miqp`：B&B + 节点凸 QP 松弛 + 固定整数修复） |
| **锥不可行 / 验证射线无界 / 非凸诊断** | 仅 LP | **不支持** | **原生支持**（Conic Farkas `Infeasible` / 验证锥衰退射线 `Unbounded` / 非凸 `NonConvex`；证据不足时不误判无界） |
| **独立锥 KKT & Wolfe 强对偶证明** | 仅线性 | 无强对偶证明 | **原生支持** `solve_socp_certified` & `certify_qp_solution` |
| **`.qps` (`QUADOBJ`) & CPLEX 二次/QCP `.lp`** | 仅线性 MPS/LP | **不支持** | **支持 LP/MILP/QP/MIQP 及凸 QCP/常右端球约束格式往返（限可表示的模型）**；一般仿射右端二阶锥经 `to_lp_string_checked` / `to_mps_string_checked` 显式报错而非静默丢失 |
| **大规模稀疏纯线性 LP/MILP** | **强项（推荐）** | 不支持 | 兼容支持（大规模纯线性稀疏问题推荐优先使用 `moonopt`） |

---

## 核心具体模型与客观对拍结果（13 个模型经解析计算、SciPy 或组合穷举验证）

### 1. 二阶锥规划（SOCP / QCQP）与混合整数二阶锥规划（MISOCP）— [benchmarks_socp.mbt](src/benchmarks_socp.mbt)

[SOCP / MISOCP 验证脚本](verify/verify_socp_misocp.py) 实时核验最小包围圆、稳健组合、波动率上限组合、95% 机会约束和两个圆推力算例。

| 具体模型 | 锥/离散结构特征 | `moonlp` 实测最优结果 | 独立证明 / SciPy+穷举误差 |
| :--- | :--- | :--- | :---: |
| **波动率硬上限基数约束投资组合（MISOCP）** | $\|\Sigma^{1/2}w\|_2 \le 10.5\%$ 锥约束 + 6 选 $\le 3$ 资产 + 最小持仓 10% | 最大收益 **`8.11046%`**（9 节点，**US_Eq 43.21% / Corp_Bond 46.79% / Gold 10.00%**） | vs 41 子集穷举 **`3.74e-11`** |
| **2D 圆推力矢量火箭制导（SOCP & MISOCP）** | 二次 LQR 目标（自动 epigraph 提升）+ $\sqrt{u_x^2+u_y^2} \le u_{\max} z_t$ + $\le 2$ 次点火 | 连续 SOCP **`69.742457`**；2 次点火 MISOCP **`75.203126`** (`[1,1,0,0]`) | vs SciPy+穷举 **`3.31e-8` / `9.11e-7`** |
| **椭球不确定集鲁棒投资组合（Robust SOCP）** | $\max \mu^T w - 1.5 \|\Sigma^{1/2} w\|_2$ | 最坏情形收益 **`-0.02622928`**（风险 `5.350%`） | Conic KKT=`true`；**`2.19e-11`** |
| **95% 高斯机会约束生产规划（SOCP）** | $\Pr(\tilde{a}^T x \le 100) \ge 95\%$ 精确等价二阶锥 | 安全最大利润 **`2046.9777`** | Conic KKT=`true`；**`9.52e-8`** |
| **最小包围圆 / 5G 基站覆盖半径（SOCP）** | 6 个 Lorentz 锥 $\|x - p_i\|_2 \le r$ | 最小半径 **`2.32142858`**，圆心 `(2.000, 1.1786)` | Conic KKT=`true`；**`7.21e-9`** |

### 2. 混合整数二次规划（MIQP）与凸 QP — [benchmarks_qp.mbt](src/benchmarks_qp.mbt)

[QP / MIQP 验证脚本](verify/verify_qp_miqp.py) 实时核验 Markowitz QP、限持仓 MIQP、机组组合、稀疏岭回归、线性 MPC、SVM 对偶和混杂 MPC。

| 具体模型 | 类型与结构特征 | `moonlp` 全局最优结果 | 穷举+SciPy 误差 |
| :--- | :--- | :--- | :---: |
| **电力机组组合与二次经济调度（UC-MIQP）** | 5 机组启停 + 140 MW 负荷 + 20 MW 备用 + 二次煤耗 | 总成本 **`3308.30`**（`Coal 80MW + CCGT 55MW + Peaker2 5MW`） | **`1.64e-11`** |
| **基数约束 Markowitz 资产配置（MIQP）** | 6 选 $\le 3$ 资产 + 最小持仓 10% + 秩 6 半正定协方差 | 最小方差 **`0.00520192`**（`US_Eq 41% / Corp_Bond 49% / Gold 10%`） | **`4.37e-14`** |
| **$L_0$ 基数约束稀疏岭回归（MIQP）** | 5 含噪相关特征限选 $\le 2$ 个非零系数 | 损失 **`0.23809507`**，精准恢复真实支撑集 **`{f0, f3}`** | **`1.59e-13`** |
| **推力最小冲量死区混杂 MPC（MIQP-MPC）** | $u_t \in \{0\}\cup[0.3,1.0]$ + $\le 3$ 次点火 | 代价 **`41.228125`**，开关 **`[1.0, 1.0, OFF, OFF, OFF]`** | **`1.46e-11`** |
| **Markowitz 有效前沿 / 8 步饱和 MPC / 秩 2 SVM 对偶（QP）** | 凸 QP + Wolfe 强对偶 KKT + `.qps`/`QUADOBJ`/`.lp` 往返 | Wolfe KKT 全认证通过 | **`5.76e-13..1.44e-11`** |

---

## 快速开始

```bash
moon update
moon check --deny-warn
moon test --deny-warn
moon run src/examples
moon run interop_moonopt
moon bench --release

# 实时独立验算全部 13 项算例，需 numpy>=1.26 和 scipy>=1.13
python verify/verify_socp_misocp.py
python verify/verify_qp_miqp.py

# 跨后端全量验证（与 GitHub Actions CI 一致）
moon test --deny-warn --target wasm-gc && moon run interop_moonopt --target wasm-gc && moon bench --release --target wasm-gc
moon test --deny-warn --target js      && moon run interop_moonopt --target js      && moon bench --release --target js
moon test --deny-warn --target native  && moon run interop_moonopt --target native  && moon bench --release --target native
```

### 示例：波动率硬上限基数约束投资组合（MISOCP）与最小包围圆（SOCP）

```moonbit
// 1. 波动率硬上限 (vol <= 10.5%) + 最多选 3 只资产的混合整数二阶锥投资组合 (MISOCP)
let misocp = @moonlp.build_vol_capped_cardinality_misocp(max_assets=3, vol_cap=0.105)
let msol = misocp.solve()       // Max Return = 8.11046% (US_Eq 43.2%, Corp_Bond 46.8%, Gold 10.0%)

// 2. 最小包围圆 (SOCP) + 独立二阶锥 KKT 强对偶认证
let disk = @moonlp.build_smallest_enclosing_disk_socp()
let (dsol, dcert) = disk.solve_socp_certified() // r = 2.321429, Conic KKT certified_optimal == true

// 3. 2D 圆推力矢量火箭制导 (二次 LQR 目标 + 精确圆推力锥 ||u_t||_2 <= u_max * z_t, MISOCP)
let rocket = @moonlp.build_switched_isotropic_mpc_misocp(horizon=4, max_burns=2, u_max=1.0)
let rsol = rocket.solve()       // Optimal 2-burn cost = 75.203126
```

---

## 分发包与库外消费

在源码根目录生成并验证核心及互通 ZIP：

```bash
moon package
(cd interop_moonopt && moon package)
python verify/verify_package_consumer.py \
  _build/publish/spring1219-moonlp-1.2.3.zip \
  _build/publish/spring1219-moonlp_interop-0.1.4.zip
```

验收器用两个 ZIP 在仓库外建立独立工作区。核心消费者运行建模、求解、原单位乘子与离线验签，互通消费者从单独解压的互通包加载 `adapter`，验证 moonopt 转换、MPS 往返与锥扩展。JS source map 记录实际使用的包内源码路径。缺包、互换、损坏或依赖版本不匹配会导致失败。互通工作区需要已缓存的 `Freon793/moonopt@0.6.0` 或能访问 MoonBit 注册表。可重复指定 `--target` 选择后端，默认验证 Native、JS 和 Wasm-GC。`verify-scipy` 工作流在构建和核查双 ZIP 后执行同一套消费检查。候选包的工程结果来自本地复测。

## 测试与工程验收

本地 JS、Wasm-GC、Native 各通过严格检查、122 项测试、示例、moonopt 互通和 18 项性能基准。两份独立脚本实时运行全部 13 项算例，核对决策可行性和最优值。风险演示另有三档实时验证。

核心库的 `to_lp_string_checked()` 和 `to_mps_string_checked()` 要求变量名唯一。遇到两个变量同名时，返回含冲突名称的 `Err`。直接用 `@adapter.write_mps_checked(model)` 交接时，调用方仍需保证变量名唯一。需要由核心库检查重名时，先用 `@adapter.from_moonopt(model)` 转为 MoonLP 模型，再调用核心的 `to_mps_string_checked()`。

五份历史 MPS 正文的移除记录、替代模型验证和保留的经典数学算例出处见[第三方数据核查表](THIRD_PARTY_DATA.md)。

- **`Freon793/moonopt@0.6.0` 实时互通与原地扩展测试（5 项，`interop_moonopt/`）**：`from_moonopt()` 内存转换和带界限检查的 MPS 交接（`write_mps_checked`）等价校验、生产规划 LP 原地扩展 95% 机会约束 SOCP、投资组合线性基线原地扩展波动率上限 MISOCP、`moonopt` 拒绝 `.qps QUADOBJ` 与无法求解 CPLEX QCP `.lp` 边界校验、`moonopt` MILP 原地扩展二次热耗 MIQP 验证。
- **SOCP / 旋转二阶锥 / QCQP / MISOCP 引擎（26 项专项测试）**：最小包围圆 + 独立锥 KKT 认证、`add_quad_constraint` 自动二阶锥提升与非凸拦截、分离二阶锥 Conic Farkas 不可行证明、椭球鲁棒投资组合 SOCP、波动率硬上限基数约束 MISOCP、95% 高斯机会约束规划 SOCP、2D 圆推力火箭制导 SOCP & 2 次点火 MISOCP、旋转二阶锥双曲几何均值（`add_rotated_soc_constraint`）、二次目标+二阶锥真实 Wolfe-Conic 强对偶认证（`gap=2.02e-6`）、CPLEX QCP `.lp` 解析与格式往返（限可表示的模型） + 一般二阶锥与低于回读精度极细椭圆导出显式拒收（`to_lp_string_checked` / `to_mps_string_checked`）、大半径有界锥（`||(x,y)||_2 <= 1e10`）与 `1e-6` 缩放小圆盘稳定求解、以及离线分离式锥证书校验与篡改反例（`solve_socp_with_duals` / `verify_socp_certificate`）。
- **QP / MIQP 引擎（13 项专项测试）**：解析 2D 凸 QP、凹目标最大化与弱有效约束退化、纯等式快速路径、非凸/不可行/无界拦截、Markowitz 有效前沿、基数约束选股 MIQP、8 步饱和 MPC、秩 2 半正定 SVM 对偶、单纯形最小二乘与 `.lp`/`.qps` `QUADOBJ` 往返、纯整数二次追踪 MIQP、电力机组组合 UC-MIQP、$L_0$ 稀疏岭回归 MIQP、推力死区混杂 MPC MIQP。
- **LP / MILP 兼容基线（67 项）**覆盖自建 MPS 车间与配送模型、固定种子稀疏模型、RANGES 区间产能、整数排班、GMI 割平面及 Ruiz 缩放。
- **成品验收回归（6 项）**覆盖 MPS 目标行名冲突、极小尺度 LP、非纯 LP 缩放、QP 预处理乘子，以及 LP/MPS 的同名拒收与异名往返。
- **线性行尺度与证书适用范围（5 项）**覆盖 LP/QP 解析最优值及原行乘子、固定变量与常数行矛盾、错误乘子及非有限数据、公开验签入口，以及三类分支定界的连续松弛。

---

## 目录结构

```text
moonlp/
├── moon.mod                      # MoonBit 1.0 模块配置 (v1.2.3，零第三方依赖)
├── moon.work                     # 工作区配置（挂载核心库与 interop_moonopt）
├── THIRD_PARTY_DATA.md           # 第三方历史基准数据逐项核查、移除记录与自建替代证明
├── docs/
│   └── comparison_with_moonopt.md # 全生态排重对比（moonopt/moonqp）与差异矩阵
├── interop_moonopt/
│   ├── adapter/                  # 可导入转换器包 spring1219/moonlp_interop/adapter
│   ├── main.mbt                  # 3 组 Freon793/moonopt@0.6.0 原地扩展实跑演示
│   └── interop_wbtest.mbt        # 5 项实时互通与格式边界测试
├── .github/workflows/ci.yml      # wasm-gc / js / native 三后端 --deny-warn + bench + SciPy 实时验证
├── src/
│   ├── types.mbt                 # 核心类型（SocConstraint、QuadTerm、NonConvex、LinearExpr）
│   ├── model.mbt                 # 6 类问题统一代数建模 DSL、主元 Cholesky 与独立验证器
│   ├── socp.mbt                  # Nesterov-Todd 自缩放 Mehrotra 二阶锥内点法 + 离线 Conic KKT 证明器
│   ├── misocp.mbt                # Best-Bound Branch-and-Bound MISOCP / MIQCQP 引擎
│   ├── benchmarks_socp.mbt       # 6 个 SOCP / QCQP / MISOCP 真实模型（鲁棒组合/波动率MISOCP/机会约束/圆推力火箭/最小包围圆）
│   ├── socp_wbtest.mbt           # 26 项 SOCP / QCQP / MISOCP / QCP 往返、缩放与离线证书专项测试
│   ├── qp.mbt / miqp.mbt         # 尺度归一化 Mehrotra 凸 QP 内核 & Best-Bound MIQP 引擎
│   ├── benchmarks_qp.mbt         # 8 个 QP / MIQP 模型（含 UC-MIQP、L0 岭回归、死区 MPC、Markowitz MIQP）
│   ├── qp_wbtest.mbt             # 13 项 QP / MIQP 与 .qps/.lp 格式往返测试
│   ├── certificate.mbt           # 线性 KKT + 二次 KKT / Wolfe 强对偶独立证明器
│   ├── linear_rows.mbt           # 线性行合并、尺度选择及原单位乘子恢复
│   ├── linear_rows_wbtest.mbt    # 5 项线性行尺度、证书及分支定界回归
│   ├── lp_format.mbt / mps_format.mbt # CPLEX 二次/QCP .lp & MPS / QPS (QUADOBJ/QMATRIX) 解析导出
│   ├── simplex.mbt / dual_simplex.mbt / scaling.mbt / milp.mbt / warm_bb.mbt / cuts.mbt / branch_and_cut.mbt / presolve.mbt / sensitivity.mbt
│   ├── moonlp_wbtest.mbt / review_regression_wbtest.mbt # 73 项 LP/MILP 单元测试与回归集
│   ├── moonlp_bench_wbtest.mbt   # 18 项官方 moon bench --release 性能基准
│   ├── examples/                # 求解示例与单算例 JSON
│   │   ├── main.mbt             # 默认展示、最小圆和稳健组合
│   │   └── live_cases.mbt        # 十一个有独立实时校验的优化算例
│   ├── risk_demo/main.mbt        # 1% / 5% / 10% 机会约束风险梯度可复现演示
│   └── scale_bench/main.mbt      # LP、QP、SOCP 规模基准
└── verify/
    ├── verify_live_risk.py       # 实时调用 moon run src/risk_demo 与 SciPy 在线对拍脚本
    ├── live_cases.py             # 单行 JSON、有限向量、整数性与目标验证
    ├── verify_packages.py        # 双 ZIP 与许可/数据指纹检查
    ├── verify_package_consumer.py # 从双 ZIP 构建库外消费者
    ├── verify_socp_misocp.py     # 独立 SciPy + 全组合穷举对拍脚本（6 个 SOCP/MISOCP 模型）
    └── verify_qp_miqp.py         # 独立 SciPy + 全组合穷举对拍脚本（7 个 QP/MIQP 模型）
```

## License
Apache-2.0
