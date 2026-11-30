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

移除 `netlib_afiro_mps()`、`netlib_adlittle_mps()`、`highs_avgas_mps()`、`highs_small_mip_mps()`、`miplib_flugpl_mps()`。示例的自建 MPS 入口为 `workshop_mps()`；其余替代数据位于白盒测试包内。此外，白盒测试 Test 16 原使用的常见教材示例 `TESTPROB` 也已替换为完全自建的 `SHIPPLAN` MPS 样例，确保送审工作树不含任何外部基准或外部文档 MPS 正文。

如需自行复核外部算例，请从对应收录页核对使用条件，自行取得并在仓库外解压为本地 MPS 文本（Netlib 压缩格式的展开方法见其 README）。调用 `parse_mps(text)`，连续模型用 `solve_lp`，混合整数模型用 `solve_milp_branch_and_cut`，再用 `verify_solution` 核对可行性，并与来源记录的最优值比较。默认测试和性能基准均使用项目内的自建模型。
