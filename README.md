# MoonSpectralPrep

纯 MoonBit 的连续实验光谱预处理库，模块 **`Qjoy127/moonspectralprep@0.3.5`**。面向需要把测量数组变成可比较、可积分数据的 Raman、红外/NIR 和仪器数据处理程序。提供带状惩罚基线、冻结的批次散射参考、物理坐标导数及可追踪处理管线。

## 能完成什么

- 二阶差分 Whittaker 默认用五对角 Cholesky 求解，惩罚项远大于权重时改用带状 QR；AsLS、arPLS 给出基线、校正值、实际求解权重、迭代次数、相对变化和收敛状态。
- SNIP 峰裁剪，可选择计数变换；显式背景区间/掩码多项式基线。
- 局部多项式平滑与物理坐标导数；均匀轴对应 Savitzky–Golay `mode=interp`，非均匀轴重新局部拟合。提供中值滤波。
- SNV、MSC、向量/范围归一化、透射率与吸光度转换；MSC 仅用训练数据建立一次参考，新样本不会触发重拟合。
- 有界插值、公共轴批次对齐、带端点插值的裁剪、分段线性带积分、正面积重心和带面积比。
- 批次逐通道均值/样本标准差、失败样本保留索引、描述性质量指标、版本化 JSON 数据/模型/管线报告。
- 管线拥有配置数组，按固定顺序执行，检查估算工作量，默认拒绝未收敛基线。

不提供 FFT、质谱 centroid/峰匹配、JCAMP 解码、化学鉴定、临床诊断、监督预测、仪器驱动或 GUI。所有演示数据均为本项目合成数据，尚无真实实验样本效能或化学定量准确率结论。

## 环境与安装

本版本与 CI 固定使用 `moonc v1.0.0-rc3+59b6157b9`、`moon` / `moonrun 0.1.20261218` 和配套 core。库运行时只依赖 `moonbitlang/core/math` 与 `moonbitlang/core/json`，不需要 Python。0.2.x 迁移说明见 [变更记录](CHANGELOG.md)。

支持 wasm-gc、wasm、JavaScript 和 native 构建目标。JavaScript 运行需要 Node.js；native 需要系统 C 编译器。本机 Windows 的前三个目标已实测，native 在配有 C 编译器的 Linux CI 中执行；最新真实状态见 [Actions](https://github.com/Qjoy127/moonspectralprep/actions)。

若 MoonCakes 已提供该版本，可在已有 MoonBit 模块中安装精确版本；从源码验证时无需 `moon add`，可直接运行下方三个示例：

```sh
moon add Qjoy127/moonspectralprep@0.3.5
```

在使用库的 `moon.pkg` 中配置：

```text
import { "Qjoy127/moonspectralprep" @prep }
pkgtype(kind: "executable")
```

## 快速开始

把下面内容放入该包的 `main.mbt` 后运行 `moon run .`：

```moonbit
fn main {
  try {
    let axis = @prep.regular_axis(0.0, 8.0, 9)
    let measured = @prep.spectrum(axis, [2.0, 2.1, 2.2, 3.3, 8.4, 3.5, 2.6, 2.7, 2.8])
    let result = @prep.asls(measured, options=@prep.iteration_options(lambda=100.0))
    let corrected = measured.with_values(result.corrected)
    let band = @prep.integrate_band(corrected, 2.0, 6.0)
    println("area=\{band.area}; converged=\{result.converged}")
  } catch {
    error => { println("preprocessing failed: \{error}"); panic() }
  }
}
```

轴单位由调用者保持一致；如果横轴为 cm⁻¹、强度为计数，面积单位就是计数·cm⁻¹。库不会自动识别或转换坐标单位。`Spectrum` 构造和访问均复制数组，外部修改不会改变已有光谱。

## 三个可运行工作流

克隆仓库后，在根目录运行：

```sh
moon run examples/raman
moon run examples/nir
moon run examples/alignment
```

| 使用者与输入 | 实际处理与输出 |
| --- | --- |
| Raman 算法开发者：含荧光背景与两个峰的合成连续光谱 | AsLS → 局部平滑 → 两个区间的弦线扣除积分及面积比；示例同时检查数值范围 |
| NIR/红外质控程序：带散射差异的训练批次和独立新样本 | 训练均值参考 → JSON 保存/恢复 → MSC → SNV；输出斜率、截距、残差及标准差，参考保持冻结 |
| 仪器/数据工程程序：两个不同测量网格 | 显式公共轴插值 → 批次均值/样本标准差 → 裁剪和一阶导数 → 含逐步诊断的 JSON 报告；重复运行结果一致 |

示例结果和单位见 [验证记录](docs/validation.md)。插值不会隐式外推；不重叠的测量域需要调用者先选择公共区间。

## 核心 API 与数据交换

完整接口：[pkg.generated.mbti](pkg.generated.mbti)。`Spectrum`、`ScatterModel`、`Polynomial` 和 `Pipeline` 的内部数组不公开；结果结构中的数组由调用者拥有。错误类型为 `SpectralError::{Invalid, Numerical, Budget}`。

```moonbit
// 输入 JSON schema=1，仅包含 schema、axis、values 三个字段。
let signal = @prep.parse_spectrum("{\"schema\":1,\"axis\":[0,1,2],\"values\":[1,3,1]}")
let flow = @prep.pipeline([@prep.LocalPolynomial(3, 2, 0), @prep.Snv])
let config = flow.to_json()
let result = @prep.pipeline_from_json(config).run(signal)
let report_json = result.to_json().stringify()
```

上述片段放在能够处理 `SpectralError` 的函数中。背景掩码用 `interval_mask(signal, [(left, right), ...])` 生成，再传给 `masked_polynomial_baseline`。`fit_scatter(training)` 需要完全相同的轴；`model.transform(sample)` 默认也严格比较轴。如确需坐标容差，可显式设置 `axis_tolerance`，其比较尺度为 `tolerance * (1 + abs(reference_axis))`。

`scatter_batch` 为每个输入返回 `Corrected(index, result)` 或 `Rejected(index, message)`。`align_batch` 是整批成功或报错，不返回部分结果。`Pipeline::run` 默认要求基线收敛；明确传入 `require_convergence=false` 时仍保留未收敛标记，不可把该标记当作分析成功证明。

`Pipeline::to_json()` 导出可重放的配置，`PipelineResult::to_json()` 仅导出结果和诊断。配置 schema 1 以 `maximum_work`、`require_convergence` 和有序 `steps` 保存策略，每步为 `[名称, 参数…]`。参数按 `Step` 构造顺序排列，迭代选项依次展开为 λ、最大迭代次数、容差，`msc` 保存模型的冻结参考。恢复时调用 `pipeline_from_json`，检查字段、参数数量、类型与取值；掩码至少选取两个点且选点数必须大于次数；裁剪区间的两端之间必须还能表示至少一个坐标。窗口、掩码与实际输入是否匹配，以及裁剪区间内是否有采样点，在运行时检查。仅接收已解析的 JSON 值，调用者需在解析外部配置前限制文本大小和嵌套。

## 数值与资源边界

- 单条光谱 3–65,536 点，有限严格递增轴，轴/强度绝对值不超过 `1e100`；不隐式排序、补缺失值或去除 NaN。
- Whittaker 的二阶差分在**采样索引**上定义。跨仪器比较应先对齐到合适的均匀物理轴；它不是非均匀网格有限元平滑器。求解为 O(n) 时间与空间。迭代中的校正量在恢复线性趋势前计算；大背景下，直接用原值减去已舍入的基线可能丢失部分校正量。大 λ 与极端权重对比可能损失精度或导致 `Numerical`，应降低 λ/权重对比。
- λ 在 `(0,1e12]`，迭代 1–200 次；权重在 `[1e-8,1e8]`。arPLS 有 `1e-8` 权重下限，残差全零时直接收敛，否则负残差数量不足或方差退化时报告未收敛；初次拟合、强趋势或负残差统计不稳定时会复核残差；长谱采用带保护位的五对角求解；与 pybaselines 不保证逐位一致。
- 多项式次数 0–8，局部窗口为 3–101 的奇数；局部 QR 秩检查为 O(n·window·(degree+1)²)，另有整数矩求解开销，无缓存卷积加速。SNIP 半窗口 1–2048，且小于样本数的一半；边缘缺少完整对称邻居时保留旧值，与采用 padding 的实现边缘不同。
- 求和、差分 MAD、仿射校准、MSC、插值、积分和精确多项式判断使用标准库 `BigInt` 处理二进制网格，运算成本随数值跨度增加。局部拟合和掩码基线用整数网格求值，无法共用精确多项式时按窗口或选点计算整数矩。`fit_polynomial` 用 QR 检查秩，保留精确拟合供求值。各窗口共有的未舍入多项式可用于后续局部拟合和仿射强度处理；重采样插入新点时只保留直线。重新构造光谱或从 JSON 载入时只使用已舍入的样本。
- 掩码多项式基线与 SNIP 分别计算基线和校正量。强背景下应直接使用 `corrected`，由原值减去已舍入的 `baseline` 可能丢失真实弱峰。
- 连续的吸光度仿射校准在换回透射率前合并，避免分步衰减产生假峰。透射率上的偏置在精确抵消后恢复原吸光度关系，真实的暗电流修正仍参与换算。保留输入 `Double` 的实际二进制值，不按容差合并近似相等的读数。用公开读数重新构造光谱时，按新测量处理。
- 对同轴的实测透射率，先分别换成吸光度并做仿射校准，再用 `summarize_batch` 求平均。吸光度均值换回透射率对应校准后透射率的几何平均，不是算术平均。稀疏选点或拟合直线背景时，按实际坐标判断哪些点恰好落在背景线上，不把相邻浮点读数当成同一个点。
- SNV 使用 `ddof=1`。SNV、相关系数及 MSC 参考拒绝常量和近常量光谱（样本标准差不超过 RMS 的 `1e-14` 倍）。MSC 也拒绝协方差无法与冻结参考的舍入误差可靠区分的样本。零方差归一化、非正/过小散射斜率、零透射率和近零比值分母均显式失败。
- 批次最多 256 条/1,048,576 个样本；摘要至少两条，MSC 拟合允许一条指定参考。管线最多 32 步，默认估算工作量上限 `1e8`，可设置至 `1e9`；它不是运行时超时。直接调用单算法受各自规模限制，不受管线总预算约束。
- JSON 文本最多 8 Mi UTF-16 代码单元、嵌套不超过八层；严格检查字段集合与版本，不接受 null 强度。JSON 解析沿用标准库的重复键语义。模型只保存参考，加载时重算回归统计。
- `QualityMetrics` 是描述统计；差分 MAD 和曲率不是已校准的噪声/异常判定。正面积重心只积分大于零的线性片段，不替代峰拟合。

## 检查、构建与独立数值对照

```sh
moon info
moon fmt --check
moon check --deny-warn --target wasm-gc
moon test --deny-warn --target wasm-gc
moon build --deny-warn --target wasm-gc
```

将目标改为 `wasm`、`js` 或 `native` 可执行对应检查；native 需要 C 编译器。当前源码提供 283 个测试，包含分步校准后的有符号弱峰面积、稀疏背景接触点、分别校准的吸光度批均值、大计数背景下的非线性削峰、透射率量程恢复与批均值、跨零插值、微弱正面积、连续求导、零协方差拒绝、分数端点去弦、掩膜背景与归一化的组合、极小百分比透射率、空白谱与微弱峰区分、极端权重解析解、强背景下的收敛判断、方程残差、三点解析逆、非均匀物理导数、冻结参考、失败保留、所有权、配置重放、退化数据和资源边界。

独立对照在 Python 3.12 虚拟环境中运行，验证依赖不会进入库运行时：

```sh
python -m venv .venv
# 激活环境；Windows: .venv\Scripts\Activate.ps1；Linux/macOS: source .venv/bin/activate
python -m pip install -r scripts/requirements-oracle.txt
python scripts/verify_numerics.py --target wasm-gc
python scripts/check_project.py
```

对照 NumPy 密集求解、SciPy Savitzky–Golay、多项式拟合和 pybaselines 的 AsLS/arPLS/SNIP；固定 81 点合成数据、10 项比较，不构成所有参数/真实数据的精度保证。SNIP 仅比较不受 padding 影响的内部区间，arPLS 差异及容差有代码注释。具体误差见 [验证记录](docs/validation.md)。

## 许可、参考与 AI 使用

本项目是原创 MoonBit 实现，采用 [MIT](LICENSE)。算法行为参考 [pybaselines](https://pybaselines.readthedocs.io/en/latest/algorithms/whittaker.html) 与 [SciPy savgol_filter](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.savgol_filter.html) 文档；没有复制其源码或测试数据。测试环境依赖 NumPy（BSD-3-Clause）、SciPy（BSD-3-Clause）、pybaselines（BSD-3-Clause）；MoonBit core 为 Apache-2.0，均不作为项目内 vendored 源码。详见 [参考边界](docs/references.md)。

项目的选题调研、实现、测试、中文说明和验证自动化使用了 AI 编程辅助。数值结果以可运行程序、参考库对照和真实 CI 为依据；不声称绝对唯一性或主办方验收。生态近邻与检索局限记录于 [查重说明](docs/competition/duplicate-check.md)。
