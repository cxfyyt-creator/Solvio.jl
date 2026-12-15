<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/solvio-logo-dark.svg">
    <img alt="Solvio.jl" src="docs/assets/solvio-logo.svg" width="460">
  </picture>
</p>

<p align="center">
  <a href="README.md"><img src="docs/assets/lang-en.svg" alt="English" width="96" height="30"></a>
  <img src="docs/assets/lang-zh-active.svg" alt="简体中文" width="96" height="30">
</p>

<p align="center">
  <strong>用 Julia 求解地球化学平衡、隐式灵敏度与矿物反应动力学</strong>
</p>

<p align="center">
  <a href="#快速上手">快速上手</a> ·
  <a href="#示例">示例</a> ·
  <a href="docs/architecture.md">程序架构</a> ·
  <a href="docs/validation.md">数值验证</a> ·
  <a href="benchmarks/README.md">基准测试</a>
</p>

卤水升温后，有多少方解石会溶解？平衡时的 pH 对温度有多敏感？**Solvio.jl** 可以求解充分混合的单个反应单元中的化学平衡，并计算平衡状态对输入参数的局部导数。你可以用它分析一份水样、并行扫描多组参数，也可以把它作为化学求解模块接入更大的模拟系统。

Solvio 根据指定的元素和相，筛选并编译相关物种与反应。同一套化学体系可以在多个单元中复用，各单元可设置不同的水溶液组成，并以摩尔为单位跟踪矿物存量。计算核心使用 Julia 编写，随包提供热力学数据。

## 快速上手

请使用 Julia 1.10 或更高版本。在 Julia 环境中执行以下命令即可从 GitHub 安装开发版。

```julia
using Pkg
Pkg.add(url="https://github.com/cxfyyt-creator/Solvio.jl.git", rev="main")
```

**从 GeoChem.jl 迁移**　包的 UUID 保持不变。请将 `using GeoChem` 改为 `using Solvio`，并把 `GeoChem.speciate` 等调用改为 `Solvio.speciate`。如果当前环境直接依赖 `GeoChem`，请先执行 `Pkg.rm("GeoChem")`，再安装 Solvio。

### 计算水与方解石的平衡

取一份含溶解钙和无机碳的水样，初始 pH 为 6。让水样与 0.01 mol 方解石接触，目标饱和指数设为 0。初始 pH 用于计算水相物种分布，随后可随矿物反应而变化。

```julia
using Solvio

db = load_database(:phreeqc)
system = compile_system(db;
    elements = ["Ca", "C(4)"],
    phases = ["Calcite"],
    redox_mode = :nonredox)

water = speciate(system, Dict("Ca" => 0.002, "C(4)" => 0.002); pH = 6.0)
cell = with_phases(water, system, Dict("Calcite" => (0.0, 0.01)))
eq = equilibrate(system, cell; solver = AdaptiveEquilibriumSolver())
eq.converged || error(eq.infeasible_reason)
@show eq.pH
```

该单元达到平衡时，pH 约为 **7.154**。

### 计算 pH 对温度的响应

在同一 Julia 会话中继续运行下方代码。矿物刚好耗尽时，升温和降温可能对应不同的响应斜率。在牛顿迭代或参数拟合中使用导数前，应先检查求解器返回的导数可靠性状态。

```julia
response = implicit_sensitivity(system, eq)
@show response.certificate.status
if response.certificate.smooth
    temperature = param_index(response.param_map, :tc)
    @show response.dpH_du[temperature]  # pH units per degree Celsius
end
```

本例返回 `:smooth`，pH 对温度的局部导数约为 **−0.0131 / °C**。如果求解器判定某个导数不可用，请参考[灵敏度示例](examples/03_implicit_sensitivity.jl)中的处理方法。

## 示例

| 问题 | Julia 示例 | 计算方法 |
| --- | --- | --- |
| 压力如何影响 CO₂ 的溶解度？ | [卤水中的 CO₂](examples/01_co2_brine_hpht.jl) | 用 Peng–Robinson 状态方程计算纯气体逸度 |
| 水分蒸发时会析出哪些矿物？ | [卤水浓缩](examples/02_pitzer_evaporation.jl) | Pitzer 活度模型与有限矿物存量 |
| 哪些导数可以使用？ | [局部灵敏度](examples/03_implicit_sensitivity.jl) | 隐式微分与相态检查 |
| 如何同时计算大量单元？ | [网格并行计算](examples/04_batch_parallel_grid.jl) | 每个任务独享计算工作区 |
| 矿物反应有多快？ | [矿物动力学](examples/05_mineral_kinetics.jl) | 局部平衡假设与自适应隐式积分 |

## 选择化学模型

随包提供四套数据库快照，分别为 `:phreeqc`、`:wateq4f`、`:llnl` 和 `:pitzer`。数据库决定了可用的物种、活度模型参数与矿物反应。切换数据库时，请核对相名和元素价态。

参与平衡计算的矿物可以溶解直至耗尽，也可以在过饱和时析出。对于受动力学控制的矿物，可用饱和指数计算反应速率，再由速率方程更新矿物存量。[程序架构指南](docs/architecture.md)介绍了水相和固相的物质的量如何参与计算。

**v0.2 的适用范围**　Solvio 提供局部化学计算及相应的雅可比矩阵，可与输运求解器耦合。当前版本暂不包含空间输运、表面络合、离子交换、非理想固溶体、多组分气体闪蒸或 PHREEQC BASIC 脚本解释器。用户可以用 Julia 自定义速率方程。

## 从源码运行

```sh
git clone https://github.com/cxfyyt-creator/Solvio.jl.git
cd Solvio.jl
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. examples/01_co2_brine_hpht.jl
julia --project=. -t 4 examples/04_batch_parallel_grid.jl
julia --project=. test/runtests.jl
```

测试套件使用 Python 3 将计算结果与归档的 PHREEQC 输出进行对比。运行 Julia 示例无需安装 PHREEQC。如需重新生成参考数据或复现性能测试，请查阅[基准测试说明](benchmarks/README.md)。[数值验证指南](docs/validation.md)列出了对比容差和适用限制。历史报告与数据保留原名 GeoChem。

## 名称与标志

Solvio 的灵感来自英语单词 *solution* 的两层含义。它在数学中指方程的“解”，在化学中指“溶液”。这两层含义恰好体现了数值计算与水溶液地球化学的交汇。

标志将结构化计算网格与连续的地质轮廓线融为一体。网格代表数值离散，流动的曲线象征地质构造、地下流体运动与反应输运。两者共同的边界寓意连续物理过程与离散数学表达之间的联系。三个彩色圆点向 Julia 科学计算生态致意。

## 引用与许可

引用软件时，请使用 [CITATION.cff](CITATION.cff) 中的书目信息，并记录计算所用的提交版本。Solvio.jl 采用 [MIT 许可证](LICENSE)。USGS 数据署名与使用条款见 [NOTICE](NOTICE)，数据库转换流程见[转换工具说明](tools/README.md)，Palandri–Kharaka 速率参数的来源见[动力学参数库](database/kinetics_pk2004.json)。
