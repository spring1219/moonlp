# 第三方基准数据核查

核查基线为历史提交 `65f9559`。下表的原位置均指该提交。送审树移除了五份 MPS 数据正文，历史提交仍可检出。上游版本是核对收录情况的证据；历史代码没有记录下载版本、提交或哈希。各项权利人、对历史内嵌版本有效的再分发条款和应随附的声明均未确认。

| 算例名称 | 原所在文件 | 已核实来源与身份 | 许可核查结果 | 本次处置 | 送审版本包含正文 |
|---|---|---|---|---|---|
| AFIRO | `src/benchmarks.mbt` | [Netlib LP/data](https://netlib.org/lp/data/readme) 收录；Michael Saunders 从 Stanford SOL 提供给 Netlib。原始建模者未确认。 | 未确认 | 删除正文及接口，改用自建车间 LP | 否 |
| ADLITTLE | `src/benchmarks_netlib_large.mbt` | [Netlib LP/data](https://netlib.org/lp/data/readme) 收录；同由 Michael Saunders 从 Stanford SOL 提供。原始建模者未确认。 | 未确认 | 删除正文及接口，改用固定种子稀疏负载模型 | 否 |
| AVGAS | `src/benchmarks.mbt` | [HiGHS v1.10.0 测试文件](https://github.com/ERGO-Code/HiGHS/blob/v1.10.0/check/instances/avgas.mps) 收录；原始贡献者未确认。 | 未确认 | 删除正文及接口，改用有界配送 LP | 否 |
| SMALL_MIP | `src/benchmarks_netlib_large.mbt` | [HiGHS v1.10.0 测试文件](https://github.com/ERGO-Code/HiGHS/blob/v1.10.0/check/instances/small_mip.mps) 收录；历史内嵌名为 EXAMPLE，省略了上游模型说明。原始贡献者未确认。 | 未确认 | 删除正文及接口，改用区间产能模型 | 否 |
| FLUGPL | `src/benchmarks_netlib_large.mbt` | [MIPLIB 3.0](https://miplib2010.zib.de/miplib3/miplib3.html) 收录；[原文件](https://miplib2010.zib.de/miplib3/miplib3/flugpl.mps.gz) 的 SOURCE 列 Harvey M. Wagner、John W. Gregory、E. Andrew Boyd，未逐人注明权利归属。 | 未确认 | 删除正文及接口，改用整数排班模型 | 否 |

公开下载入口仅用于追溯。HiGHS 的软件 MIT 声明不能单独证明上述数据文件的授权范围。项目的 Apache-2.0 声明仅适用于本项目按该许可提供的内容。

## 回归覆盖与独立参考值

| 原覆盖 | 自建模型及可复核结果 |
|---|---|
| AFIRO 的 MPS 解析、LP 可行性与证书、示例及计时 | 车间的两条资源约束相加得 3x+4y≤20，(4,2) 取等，最小化负收益为 −20。验证最优状态、原始可行性和 LP 证书。 |
| ADLITTLE 的较大 LP、证书、Ruiz 缩放与计时 | 种子 73 生成 48 行、96 列稀疏模型。各行除以行尺度后求和给出目标上界 642；令每个独立变量为 1、共享变量为生成负载，即同时取等。经 MPS 往返验证证书、缩放前后最优值及系数比改善。 |
| AVGAS 的有界 LP、解析与计时 | 9 单配送中廉价渠道最多处理 6 单，余下 3 单走备用渠道，最低成本 6×2+3×5=27。 |
| SMALL_MIP 的 RANGES 与整数标记 | L、G 两个区间展开成四条约束。机组数满足 5≤2x≤10 且为整数，货量满足 1≤y≤4。最小化 3x−y 得 (3,4)，目标 5；两个新增区间端点均影响答案。 |
| FLUGPL 的 LP 松弛、根割与分支割求解 | 两类班次各取 0 至 4 班。覆盖需求 2a+3b≥7，成本 3a+5b。连续松弛为 10.5，测试穷举 25 种排班得到 11，并要求根割收紧松弛界、整数解可行且达到穷举值。 |

## 接口变更与外部复核

移除 `netlib_afiro_mps()`、`netlib_adlittle_mps()`、`highs_avgas_mps()`、`highs_small_mip_mps()`、`miplib_flugpl_mps()`。示例的自建 MPS 入口为 `workshop_mps()`；其余替代数据位于白盒测试包内。测试 16 的新夹具 `PACKSHIFT` 使用四个变量表示两种包装、库存调整与加班。它同时测试等式、上下限约束和有符号变量界限，约束和目标由测试内的模型给出，解析最优成本为 14。

## 仍使用的经典数学算例

默认白盒测试包含经典问题。下列条目说明公式、参数或图的来源线索。仓库中的 MoonBit/Python 建模代码用于回归测试，项目许可证不构成对参考文献的授权声明。

| 算例 | 当前使用方式 |
|---|---|
| Beale 退化循环例 | `src/moonlp_wbtest.mbt` 测试 6 与 `verify/verify_oracle.py` 以变量和系数构建 LP。循环例的文献背景见 [E. M. L. Beale (1955)](https://doi.org/10.1002/nav.3800020406)。 |
| Klee–Minty 立方体 | 测试 7 与 Python 验证脚本构造四维实例。参考 V. Klee、G. J. Minty，*How Good Is the Simplex Algorithm?* (1972)。 |
| 最大流 | 测试 8 使用 Cormen、Leiserson、Rivest、Stein 的 *Introduction to Algorithms* 最大流章节中的六节点网络，代码按边容量和流量守恒建模，期望最大流为 23。 |
| Gomory 割平面 | 测试 28 和 `verify/verify_v03.py` 以小整数系数构建测试；历史记录未给出这些参数的首发出处。 |

## 分发包复核

本地候选 ZIP 是 `spring1219-moonlp-1.2.3.zip` 和 `spring1219-moonlp_interop-0.1.4.zip`。库外消费者单独解压互通 ZIP 以验证 `adapter`，并使用注册表的 `Freon793/moonopt@0.6.0` 或其缓存。新增实时算例复用现有合成模型的系数，核验方法见 [README](README.md#实时示例与独立验证)。

在同一检出的仓库根目录执行 `moon update && moon package`，再执行 `(cd interop_moonopt && moon package)`。运行 `python verify/verify_packages.py _build/publish/*.zip` 可输出两个 ZIP 的文件清单，并核对完整许可证和历史夹具特征。历史提交仍保留原数据，本文的移除结论限于送审源码快照及由它生成的分发包。

如需自行复核外部算例，请从对应收录页核对使用条件，自行取得并在仓库外解压为本地 MPS 文本（Netlib 压缩格式的展开方法见其 README）。调用 `parse_mps(text)`，连续模型用 `solve_lp`，混合整数模型用 `solve_milp_branch_and_cut`，再用 `verify_solution` 核对可行性，并与来源记录的最优值比较。
