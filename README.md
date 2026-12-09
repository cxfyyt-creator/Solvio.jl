# GeoChem.jl v0.2

GeoChem 面向常规至沉积盆地储层温压域，目标是用原生 Julia 编译活跃化学系统，提供 LMA-NCP 多相平衡、附带物理可微性证书的隐式微分，以及面向 JutulDarcy.jl 的耦合接口。

当前包含模块骨架、四库快照、十案例历史基准和独立的 25°C 石膏／硬石膏原型。生产求解器、耦合接口和十案例 v0.2 对标仍待实现。

| 路径 | 内容 |
|---|---|
| src/ | 数据、活跃子图、热力学、活度、工作区、残差、求解与灵敏度接口骨架 |
| database/ | 四套只读 schema 0.2 快照 |
| tools/ | PHREEQC 数据处理与转换测试 |
| prototypes/ | 独立 LMA-NCP 原型 |
| test/benchmarks/ | 原始双套输入、锁定容差、对比器及 phreeqc_ref/ 参考输出 |
| docs/ | 迁移清单及历史缺陷回归清单 |

依赖已在 Julia 1.12.6 实例化，锁定结果见 Manifest-v1.12.toml。其他 Julia 版本按 Project.toml 解析依赖。

运行包测试、工具测试和原型。

~~~sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
python -m unittest tools/test_dat2json_v02.py
julia --project=. prototypes/mvp_gypsum_ncp.jl
~~~

对比器继续从运行目录的 phreeqc/ 读取参考。复用归档时，将 phreeqc_ref/ 中的 .selected.csv 复制到该位置，并提供运行目录下的 geochem/case_status.json 和案例温度步进数据。对比器的 tools/ 导入深度保持有效。
