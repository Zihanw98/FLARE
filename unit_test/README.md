# 独立功能测试

独立的 Python/C++ 测试、验证脚本与共用测试辅助代码统一放在 `unit_test/`。
`tests/` 保留各算例的独立目录，不再放散落的 `.py`、`.cpp` 文件。
后续新增测试脚本和驱动也放入 `unit_test/`。

运行 Python 测试（在项目根目录执行）：

```bash
python3 -m unittest discover -s unit_test -p 'test_*.py'
# 或使用统一入口；可设置 PYTHON 指向所需环境
make -C unit_test python-check
```

Python 测试覆盖动画、快照读取、MESA 网格合并、H/He 分析与流体参考解。
需要 NumPy、Matplotlib、Pillow；安装 Plotly 后也会执行 HTML 回归检查。
`hydro_suite.py`、`gravity_checks.py` 是多个算例的共用运行/验证入口；
`performance_checks.py`、`optimization_checks.py` 保留原有算例与输出路径，可用 `--help` 查看参数。

CCSN 的 Exact/HLL 对照使用 `compare_ccsn_solvers.py`，例如：

```bash
python3 unit_test/compare_ccsn_solvers.py \
  --exact tests/CCSN_Hybrid_1D/comparison_exact_hll_20261126/exact/output \
  --hll tests/CCSN_Hybrid_1D/comparison_exact_hll_20261126/hll/output \
  --output tests/CCSN_Hybrid_1D/comparison_exact_hll_20261126/analysis \
  --end 0.0104
```

脚本检查初态一致性与每帧热力学状态，并输出中心密度、反弹、激波、质量和
气体加自引力总能量对照。引力势能按分片常密度球壳积分；不为 Exact 套用 HLL
质量通量诊断。反弹时刻取已保存快照的中心密度峰值，未完成的运行会明确标记。

原 `test_render3d.py` 所依赖的渲染模块已经删除，因此该孤立测试一并移除。
现有算例仍需使用的快照读取与运行清单校验保留在 `snapshot_io.py`，不依赖渲染模块。

以下为 C++ 测试用法。

每组测试有自己的 `main()`，生成独立可执行文件，不启动 FLARE 模拟主循环，
不需要用户问题文件，也不依赖 Sod 运行结果。使用 C++17 编译器和 GNU Make，
无需额外 C++ 测试框架。

在项目根目录运行全部测试（默认分别编译和检查 1D、2D、3D）：

```bash
make -C unit_test -j4
```

只运行某组、某个维度：

```bash
make -C unit_test -j4 TESTS=wave_timestep DIMENSIONS=1
make -C unit_test -j4 TESTS="mesh facefield godunov" DIMENSIONS="2 3"
```

| TESTS 名称 | 检查内容 |
| --- | --- |
| `newton` | 通用 Newton-Raphson：函数指针和捕获参数的 lambda、热能与辐射能反解、残差归一化、零导数、非有限值、停滞及迭代上限 |
| `optimization` | 转换无堆分配及原公式逐位一致；非均匀网格所有 limiter 的缓存/直接重构一致；随机 exact 通量和波速对比、压力初值复用与无效初值回退、静止气体解析通量、近真空、失败统计 |
| `reconstruction` | PLM_corrected 在非均匀网格上的密度/压力正性、共享斜率系数、阈值连续性、低密度、各方向缓存/直接接口一致及未受限状态逐位兼容 |
| `state` | 原始量/守恒量转换、动能与压力、算术运算、真空、非法状态、各方向物理通量 |
| `cell_conversion` | Cell 的 EoS 转换：副本隔离、Setter 保留 RhoP 热力学状态、失败时状态不变、双能量选择、全局/显式 EoS、真空；`HD_NCOMP=2` 时额外检查 H I/H II 混合物的全部四种 EoS 及组分模型构造函数的热力学状态 |
| `eos` | RhoT/RhoP/RhoE 往返、热力学合法性、显式模型声速、真空；`HD_NCOMP=2` 时检查 Mixed/Ionized/辐射分支 |
| `saha_eos` | `HD_NCOMP=2/3/6`：Saha 平衡的 RhoT/RhoP/RhoE 往返、低温/高温、H⁻、同位素守恒、双能量保持、配置开关、setter 的 allow_saha 透传、冻结组分的 Exact/HLL/物理通量、平衡 RK2/LTS RK2 步进、局部/全域热力学刷新逐值对照（多层、PCM/PLM、周期边界、自引力）、代码单位与失败回滚 |
| `exact_eos` | `HD_NCOMP=2`：辐射通量、gamma=4/3 解析参照、稀疏波/激波/真空、正压力下界与真空回退、同压波状态复用（CGS/代码单位）、接触间断、电离能输运以及周期网格守恒 |
| `nuclear` | Nuclear 热力学转换、声速和单位变换，HLL 与两种 exact 的公开通量接口，以及初始和生成真空的界面采样 |
| `nuclear_wave` | Nuclear 单侧波函数的理想气体解析极限、跨核密度稀疏波与真空极限、独立 Hugoniot 激波状态、导数差分、弱激波及代码单位变换；Newton/二分星区求解的正压力区间、强膨胀回退和生成真空；转折压力两侧极短积分与单侧声速 |
| `species` | 物种表、单态索引、按 `(Z,A)` 查询所有已激活电离态索引（按电荷排序，含负离子） |
| `initialization` | 普通 profile 与 MESA 网格、流体状态读取及错误回滚 |
| `profile_composition` | 专用 `HD_NCOMP=10` 测试：基态输入、可选电离态、同位素别名、MESA 核素映射、质量分数校验与回滚 |
| `implicit` | 温度依赖源项的后向 Euler 解、Newton 阶段及用户 ghost 热力学量一致性、线搜索回退、自适应缩步与失败回滚；能量坐标及其解析方向、各 EoS 的均匀加热；支持 `HD_NCOMP=0/2` |
| `lts_euler` | PCM/PLM/PLM_corrected 多层子循环、16:1 步长、同一子步时刻的 PLM 邻域预测、跨层与周期边界守恒、Euler 等价性、界面压力历史与异常回滚、减少界面求解、球对称几何源项、源项限制、激波跨界、重试回滚及维度限制 |
| `lts_rk2` | 独立的多层 Heun 子循环、单层/全细层 RK2 等价性、固定网格上的二阶时间收敛（含非局部时变源项）、跨层/周期守恒、球对称自引力、激波、界面求解次数、阶段源项限制及状态/压力缓存回滚 |
| `stage_update` | RK2/LTS Euler 的实际面质量与逐单元密度变化一致、各方向周期缝、真实多层子循环、恒定引力做功、stage 拒步后的状态与压力缓存回滚、RK2 源项二阶时间收敛、冷单元双能量修复延后 |
| `mesh` | flat/Index、active/ghost 偏移、const 访问、非均匀间距、越界与损坏的几何 |
| `facefield` | 各方向面数量、flat/Index、const 访问、清零、错误分配和越界 |
| `godunov` | 每个面的左右单元和 gamma、ghost 偏移、散度负号、非均匀网格宽度、面波速归约 |
| `limiter` | 五种斜率限制器、none 中心斜率、线性保持与极值归零、极端数值、MC-beta 端点、配置选择及非法参数 |
| `wave_timestep` | 已有波速回归测试：强激波、真空、CFL、Euler、失败时状态保持不变 |
| `source` | 捕获参数的生命周期与实例独立性、重力/加热 RHS、加热内能时间尺度、真空、自定义源项步长限制、球坐标几何源项；Euler/RK2/LTS Euler 配合 HLL/Exact 的均匀及非均匀球壳引力能量收支 |
| `transport` | 源项类型分派、多输运项与重力/加热共存、扩散解析衰减、单层 Euler/RK2 等价性、跨层/周期/球坐标能量守恒、联合步长限制及阶段回退、隐式扩散和边界能量流出；`HD_NCOMP=2` 额外检查 H/He 扩散质量与能量守恒 |
| `units` | 非平凡质量、长度、时间、温度单位下的常量换算、跨编译单元共享常量、恢复 cgs |
| `output_boundary` | 已有边界/输出测试：多层周期 ghost、角点、用户 hook、参数读取、CSV 和输出频率 |

波速和边界/输出测试源码也位于本目录：`test_wave_timestep.cpp` 和 `test_output_boundary.cpp`。

Saha EoS 测试（2 为 H I/H II，3 增加 H⁻，6 再增加 He I/II/III）：

```bash
make -C unit_test -j4 check NDIM=1 CPPFLAGS=-DHD_NCOMP=2 TESTS="eos saha_eos" BUILD_DIR="$PWD/unit_test/build/saha_eos_ncomp2"
make -C unit_test -j4 check NDIM=1 CPPFLAGS=-DHD_NCOMP=3 TESTS=saha_eos BUILD_DIR="$PWD/unit_test/build/saha_eos_ncomp3"
make -C unit_test -j4 check NDIM=1 CPPFLAGS=-DHD_NCOMP=6 TESTS=saha_eos BUILD_DIR="$PWD/unit_test/build/saha_eos_ncomp6"
```

CCSN MESA 的外层氢诊断读取日志中已完成的快照，检查组分和、热动能非负以及
内能与温度闭合，并生成径向图、时间曲线和 JSON/CSV 数值结果。默认仅选取
初始恒星半径外侧 20% 的固定网格区域，不包含人工大气；氢比例的分母包含 H⁻。
这是 Euler 区域统计，不是随流体运动的质量壳跟踪。运行中的算例也可重新执行：

```bash
python3 unit_test/plot_ccsn_saha.py tests/CCSN_MESA_day13/output_saha_lts_rk2 \
  --log tests/CCSN_MESA_day13/run_saha_lts_rk2.log
```

构建与启动见 `tests/CCSN_MESA_day13/README.md` 的 Saha 配置说明。

`unit_test/run_wave_timestep.sh` 是这个统一入口的快捷调用。
每组是独立程序，其中波速/积分器、边界/输出组同时包含相关模块的集成回归检查。

守恒引力 stage 接口回归（1D/2D/3D）：

```bash
make -C unit_test -j4 TESTS="stage_update source rk2 lts_euler lts_rk2 transport" DIMENSIONS="1 2 3"
```

`gravity_type=1` 支持 `euler`、`rk2` 和 `lts_euler`，尚未接入 `lts_rk2`。
LTS Euler 仍在宏步起点冻结普通源项；每个面按所属时间层累计实际的
`dt_local * area * flux[RHO]`，所有层同步后调用一次 `stage_update`。
周期缝在回调面数组的两端保存同一份累计质量，拒步时清空累计量并恢复起点。
启用 stage 回调时，冷单元对子步总能量的双能量修复延后到宏步修正之后；
最终同步仍可能改变总能量，因此守恒检查同时要求 `dual_energy_correction=0`。
这项接入不解决 Nuclear 热内能保正问题。

`source` 使用独立球壳积分检查固定中心质量与自引力势能，32 步 HLL/Exact
球对称测试的气体能量加势能残差约为 `1e-14`（代码单位）。`stage_update`
还检查时间变化的面质量通量及 RK2 源项解析解；步长减半时误差比约为 `3.93`。

编译产物在 `unit_test/build/ndim1/`、`ndim2/`、`ndim3/`。
框架编译为测试专用静态库，排除 `src/main.cpp`；每个测试只链接它实际引用的对象。
所有维度使用框架默认配置（`NCOMP=NUSER=0`），不读取 Sod 的 `user_config.h`。
旧测试的 `assert` 强制开启；断言或检查失败时返回非零状态并停止本次运行。
参数和 CSV 测试在一次性临时目录中执行，不改动用户输出。

`profile_composition` 不属于默认的无组分测试；它激活 H⁻/H I/H II、He-3 和 He-4
的三个电离态以及中性 C-12，共十个组分。使用独立构建目录运行：

```bash
make -C unit_test -j4 check NDIM=1 CPPFLAGS=-DHD_NCOMP=10 \
  BUILD_DIR="$PWD/unit_test/build/ndim1_profile_composition" \
  TESTS='species profile_composition'
```

将 `NDIM` 和构建目录中的 `ndim1` 改为 2 或 3 可检查多维普通 profile；
MESA 网格构建只在 1D 下执行。

## EoS 与辐射通量

输运入口测试不要求增加任何实际算例的物理配置：

```bash
make -C unit_test -j4 TESTS=transport DIMENSIONS="1 2 3"
make -C unit_test -j4 check NDIM=1 CPPFLAGS=-DHD_NCOMP=2 \
  BUILD_DIR="$PWD/unit_test/build/ndim1_transport_comp" TESTS=transport
```

测试中的常系数能量扩散用于验证公共数值算子，不代表已经实现辐射物理模型。

四种 EoS 的转换、声速、隐式加热和辐射 exact 回归使用 H I/H II 两个组分：

```bash
make -C unit_test -j4 check NDIM=2 CPPFLAGS=-DHD_NCOMP=2 \
  BUILD_DIR="$PWD/unit_test/build/ndim2_eos" \
  TESTS='eos cell_conversion implicit exact_eos'
```

无组分配置下 `exact_eos` 明确跳过辐射测试。可运行的 Mixed/Ionized 输运、加热算例见
[`tests/EoS_Mixed_Ionized_1D`](../tests/EoS_Mixed_Ionized_1D/README.md)。

## 组分 profile 输入

`HD_NCOMP > 0` 自动启用组分，`HD_NCOMP = 0` 关闭组分，没有运行时开关。
在 `composition_activate_file` 中激活所需核素和电荷范围，`HD_NCOMP` 须等于所有激活状态数。
含组分时选择 `IdealGas_Mixed`、`Ionized` 或 `Ionized_Radiative`；
`IdealGas_Default` 只用于 `HD_NCOMP = 0`。例如：

```text
h1 -1 1
he4 0 2
```

对应 `HD_NCOMP=6`，但普通 profile 只需给出两个中性态列：

```text
rho vx vy vz pre gamma HI He_I
1   0  0  0  1   1.6666666666666667 0.7 0.3
```

也可将 `HI He_I` 换成核素名 `h1 he4`（核素名不区分大小写）。同一中性态的两种
名称不能同时出现。省略的电离态质量分数设为零；若显式提供 `HII`、`He_II` 等列，
则保留其值并一起参与总和校验。每个已激活核素的中性态列仍然必需，即使其值为零。

MESA 保持原始六行表头格式，通过 `name_base` 匹配 `h1`、`he3`、`he4`、`c12` 等列。
同位素总质量分数全部写入其 `charge=0` 状态。若 MESA 同时含有 `h1` 和 `prot`，
两者相加存入 H I；仅有 `prot` 时也可作为氢输入。元素总量列
`x_mass_fraction_H`、`y_mass_fraction_He` 等不参与累加，以免重复计数。
内侧填充区复制来源壳层的组分；外侧无来源行的填充区仍由用户初始化。

两个读取入口都会拒绝重复/歧义组分列、负值、超过 1 或非有限值，以及
`|sum(X)-1| >= 1e-6` 的行。总和只包括映射到已激活物种的输入；若漏掉有显著丰度的
核素会报错，不会自动归一化。组分列映射本身不调用 Saha；随后构造 `Cell` 时会
通过 RhoP 调用所选 EoS。开启 Saha 的 Ionized/Ionized_Radiative 模型在此恢复平衡
组分、温度和内能，并保留输入密度与压力。

## SNEC / FLARE thermal-bomb 对照

`snec_thermal_bomb.cpp` 是 testcase 的初始化与质量坐标加热适配器；
`compare_snec_thermal_bomb.py` 负责重新编译本地 SNEC、生成共同初态、运行和比较。
配置、profile fixtures、可独立运行的转换初态和结果说明位于
[`tests/SNEC_Thermal_Bomb`](../tests/SNEC_Thermal_Bomb/README.md)。不修改求解器源码。

```bash
python3 unit_test/compare_snec_thermal_bomb.py run \
  --output tests/SNEC_Thermal_Bomb/output_new --radial-cap 0.02
python3 unit_test/compare_snec_thermal_bomb.py analyze \
  --output tests/SNEC_Thermal_Bomb/output_new
```

### CCSN Euler conservative-gravity audit

For the ideal-gas `CCSN_Simple` thermal-bomb case, compare the current legacy mode
against the pre-conservative-gravity Git revision, then audit both Euler modes:

```bash
python3 unit_test/compare_gravity_versions.py \
  --output tests/CCSN_Simple/gravity_comparison_new --baseline 5dec4db --jobs 3
python3 unit_test/compare_gravity_versions.py --audit-only \
  --output tests/CCSN_Simple/gravity_comparison_new
```

The first command requires a fresh directory and matching historical case inputs.
It compares all production output bytes for full RK2 and Euler runs to `t=100`.
The second links `check_spherical_gravity_energy.cpp` with the same optimized
production objects, accounts for fixed-core and shell self-gravity plus actual
boundary gas/mass fluxes, and verifies its snapshots against production runs.
It records the raw update residual separately from energy added by synchronization.
Results: `compatibility.json`, `energy_summary.json`, and per-step `energy_audit.csv`.

`check_ccsn_euler_gravity.cpp` links the existing CCSN initializer and calls the
production Euler integrator. It independently integrates spherical binding energy
with three-point Gauss quadrature and accounts for boundary gas/potential energy
using the actual Euler face flux. It also reconstructs the rejected candidate to
record thermal energy before/after gravity correction. No energy floor is applied.

```bash
make -C unit_test ccsn-euler-gravity-audit NDIM=1
unit_test/build/ndim1/check_ccsn_euler_gravity \
  tests/CCSN_Hybrid_1D/euler_conservative_20261129/parameters.txt \
  tests/CCSN_Hybrid_1D/euler_conservative_20261129/audit_new
```

Use a fresh audit directory. The configuration must describe the existing
self-gravitating, zero-central-mass CCSN case. Outputs are `energy.csv` for accepted
states and, on rejection, `failed_cells.csv` for the uncommitted candidate.
Exit status 1 indicates a production Euler rejection, not a completed collapse.
The November 29 run conserves global energy to roundoff but rejects negative
thermal energy at the core surface.

### SNEC comparison with conservative gravity

The SNEC case adapter now accepts global Euler in addition to RK2. To select the
new gravity coupling, use `compare_snec_thermal_bomb.py run --integrator euler
--gravity-type 1 --legacy-control --hydro-only`, with a fresh `--output` directory.
`compare_snec_conservative.py --output <directory> --audit` independently checks
actual thermal-source injection and boundary energy fluxes, verifies production
output byte compatibility, and plots shock histories and multi-time profiles.
The existing RK2/default-gravity workflow is retained. See the SNEC case README
for the full reproducible commands and diagnostic definitions.

### Supervised CCSN Saha runs

`supervise_ccsn_saha.py` runs an isolated case directory containing `flare`,
`parameters.txt`, `manifest.json`, and `inputs/species.json`. It records progress
every ten seconds, checks completed snapshots for nonnegative thermal energy,
composition normalization and EoS closure, and reaps the actual solver on exit.
A directory with existing progress is refused; this is not a restart reader.

```bash
python3 unit_test/supervise_ccsn_saha.py /absolute/path/to/fresh/run
python3 -m unittest discover -s unit_test -p test_supervise_ccsn_saha.py -v
```

`progress.json` distinguishes running, stopped, failed and verified completion.
Only a successful solver exit and a validated final snapshot at the configured
physical target produce `completed`. See the CCSN_MESA_day13 case README for
the 10000-second run and its monitoring cadence.

`prepare_ccsn_saha_merged.py` applies the existing `merge_mesa_grid.py` grouping
and writes a runnable MESA-format input with all active isotope columns. It
uses mass-weighted fractions, retains `h1` and `prot`, and checks isotope mass,
total mass and radial momentum after serialization. It initializes from rho/P;
it does not transfer a prior simulation's internal or total energy. Run its
composition tests with `python3 -m unittest discover -s unit_test -p
test_prepare_ccsn_saha_merged.py -v`.


Saha optimization checks (no simulation main in the C++ tests):

```bash
python3 unit_test/validate_saha.py --build-dir unit_test/build/saha_optimized_validation
make -C unit_test -j4 check NDIM=1 CPPFLAGS=-DHD_NCOMP=3 TESTS=saha_eos BUILD_DIR="$PWD/unit_test/build/saha_eos_ncomp3"
make -C unit_test -j4 check NDIM=1 TESTS="newton eos lts_rk2 rk2 reconstruction source performance"
```

Also run `saha_eos` with NCOMP=2 and 6 in separate build directories. These cover
RhoT/RhoP/RhoE, stale warm starts, H-, thermal positivity, units, transactional
failure and both exact/frozen LTS predictors. `validate_saha.py` compares 408
states with an independent 100-digit reference for NCOMP=2/3/6/9, including
repeated solves and active-table changes. `test_newton.cpp` also checks the
bracketed Brent solver on scaled, steep, flat and decreasing functions.

`benchmark_ccsn_saha.py SOURCE_RUN BINARY NEW_DIRECTORY --seconds 0.1` creates
isolated exact LTS, frozen-predictor LTS and global RK2 cases from the same merged
input. It advances every case to the same physical time, validates complete
snapshots and writes timings, call counts and state differences to `summary.json`.
Use `--skip-rk2` for a longer exact/frozen comparison, and `--baseline-smoke OLD_RUN`
to compare a new 0.001-second exact run with the preserved pre-optimization run.
The script refuses to reuse run directories. The frozen switch is an approximation;
short-run agreement alone does not establish accuracy through late recombination.

`benchmark_lts_snapshot parameters.txt snapshot.csv [--performance-detail] [--main-loop]` runs
a bounded LTS timing window from a completed CSV on the original MESA mesh.
The detail flag records reconstruction, Riemann, equilibrium/fixed-composition
EoS, nested Saha, and LTS prediction/update timings separately. These extra
scopes do not read the clock in summary/off modes. Use `self_seconds` for
additive breakdowns: equilibrium EoS inclusive time already includes Saha,
and LTS prediction/update inclusive time includes its EoS and boundary work. This
driver reconstructs conserved fields and refreshes thermodynamic caches; it is
for matched timing comparisons, not a full checkpoint restart. Setup and final
snapshot output are excluded from its reported advancement time.

With `--main-loop`, the timed window calls `advance_one_step` and scheduled
`Output` on every step, as the simulation main does. Initialization is still
excluded; per-step diagnostics and scheduled snapshots are included. For an
older source tree without the thermodynamic-reuse arguments, compile this same
driver with `-DFLARE_BENCH_LEGACY_THERMO` and that tree's headers and objects.
`benchmark_lts_refresh.py SOURCE BEFORE AFTER NEW_DIRECTORY --snapshot CSV
--main-loop --seconds 0.1 --repeats 2` alternates before/after order, checks all
completed snapshots, and compares both equilibrium and frozen predictors.
Add `--after-performance-detail` to profile only AFTER. Passing the same
instrumented binary as BEFORE and AFTER compares summary/detail overhead and
verifies that enabling detailed timers leaves the output unchanged.

The `saha_eos` tests additionally compare synchronized-cache reuse against full
entry refresh with self-gravity, check stale-energy recovery at 300/7000/1e8 K,
and verify cached output does not invoke Saha or mutate cells. `output_boundary`
checks cached CSV fields and vacuum output in each dimension.
`check_ccsn_thermo_boundary.cpp` links the 27-species framework and
`tests/CCSN_MESA_day13/user_problem.cpp`; run it with the CCSN parameters path.
It checks stale donors, positive/negative velocities, the dual-energy branch,
one EoS solve per boundary fill, and nonnegative thermal energy. Build commands
and paired results for this change are retained in
`tests/CCSN_MESA_day13/thermo_reuse_validation_20261205/`.

Radiative Exact inner-solver checks use the existing two-species fixture:

```bash
make -C unit_test -j3 check NDIM=1 CPPFLAGS=-DHD_NCOMP=2 \
  BUILD_DIR="$PWD/unit_test/build/exact_inner_ncomp2" TESTS='exact_eos performance'
```

`exact_eos` compares the safeguarded shock-density Newton solve against the
previous bisection algorithm and Cash-Karp rarefactions against the previous
adaptive RK4 algorithm, in CGS and scaled units. It also checks the independent
gamma=4/3 analytic solution, weak/strong waves, vacuum, wave-cache reuse and
periodic energy/species conservation. The shock comparison spans radiation/gas
pressure ratios 1e-10 to 1e10 and pressure jumps from 2e-7 to about 1e6.

Detailed performance reports now split Exact pressure solving, radiative shock
density solving, radiative rarefaction integration and fan sampling. Temperature
iterations, shock residuals/Newton/bisection steps, rarefaction RHS/attempts/
rejections and fan iterations are counters, without per-iteration clock reads.
Inclusive timings overlap; use self times for additive breakdowns. No physics
switch or convergence tolerance is changed by these optimizations.


Saha now optionally returns `dYe/dlnT` and `dUion/dlnT` at fixed density and
isotope totals. The `saha_eos` six-species fixture checks these against centered
temperature differences in CGS and scaled units, including neutral/ionized
limits. Its tolerance includes amplification of the existing charge-root
error by finite differencing. `newton` exercises safe Newton steps and Brent
fallback with zero or badly scaled derivatives. The 408 independent Saha
reference cases remain applicable.

Composition closure regressions use the same commands above. `validate_saha.py`
also repeats each fixed-temperature equilibrium solve 1000 times and checks
isotope mass drift. The 1D `saha_eos` fixture dilutes a uniform mixture by about
12 orders of magnitude over 300 steps, with both equilibrium and frozen LTS
predictors. It checks composition closure and the analytic Heun update of rho,
momentum and both energies. An injected 1e-8 composition defect must be rejected
with the stage, cell, timestep and original cause preserved, without committing
state or correction diagnostics. The existing multidimensional and local/full
refresh comparisons still apply.

For Saha-enabled Ionized/Ionized_Radiative LTS RK2, small closure errors are
limited by `64*epsilon*(NCOMP+2*NDIM*substeps)*max(rho,base_rho)` and by a 1e-10
relative cap. Larger errors are not normalized. Performance reports include
`lts_composition_correction_mass`: the accumulated `V*sum_k|delta rho_k|` in code
mass units from committed local updates only, excluding predictions and retries.
It bounds the direct isotope-mass adjustment from this closure; it does not
measure Saha redistribution or indirect changes to subsequent fluxes.

The case-specific conservative merge check links the 27-species framework and
the unmerged case initializer. Build from the repository root:

```bash
make -C unit_test -j3 ccsn-shell-merge-audit NDIM=1 CPPFLAGS=-DHD_NCOMP=27 \
  BUILD_DIR="$PWD/unit_test/build/ccsn_shell_merge"
```

Run `check_ccsn_shell_merge PARAMETERS OUTPUT_DIRECTORY` from a run directory
where the relative composition path resolves. The parameter file must describe
the audited 2673-cell profile. The check verifies mass, momentum, hydro total
energy and isotope conservation, thermal positivity, unchanged bomb cell,
preserved H/He interface, and transactional rejection of an incompatible mesh.
It includes nonuniform velocity to test unresolved kinetic energy on merging.

`benchmark_ccsn_shell_merge.py SOURCE_RUN BEFORE AFTER NEW_DIRECTORY --seconds 1
--repeats 2` compares serial AB/BA full initialization runs. BEFORE has the merge
compile flag off; AFTER has it on. For a late diagnostic window, use the same
`benchmark_lts_snapshot` binary for both and add `--snapshot COMPLETED_CSV`;
the script passes `--merge-shells` only to AFTER. The driver applies the remap
before timing. This is a comparison window, not a production restart method.
It checks every completed snapshot and compares fine/coarse profiles on common
coarse volumes, including hydrogen-mass-weighted ionization differences.

`python3 unit_test/animate_ccsn_polar.py RUN_DIRECTORY --frames 360 --fps 12`
renders a verified completed CCSN run to `RUN_DIRECTORY/animations/`. The five
rows show density, signed radial velocity, pressure, temperature and HII fraction
of all hydrogen. Left panels repeat the spherical solution in angle with a
logarithmic radial coordinate; right panels retain every active radial cell.
Frames use the nearest saved state to uniformly spaced physical times, include
both endpoints, and display their actual timestamps. Units and species are read
from snapshot metadata. Scales are fixed across all selected frames. The output
includes an MP4, representative PNGs and a manifest of source files and times.
Use `--preview` to render only the representative PNGs before making the movie.

`python3 unit_test/compare_ccsn_saha_snec.py RUN_DIRECTORY SNEC_DATA_DIRECTORY`
compares the completed CCSN Saha run with the existing profile013 SNEC Data_pA
outputs. It writes five-field radial and enclosed-mass figures and numerical
diagnostics to `RUN_DIRECTORY/snec_comparison/`. Saved SNEC times use the nearest
FLARE output. The final-time figure interpolates SNEC at fixed mass between its
two bracketing outputs; this may smear the shock. Outer-envelope samples include
the initial state, so initial EOS differences can be distinguished from evolution.
The two runs differ in mass cut, bomb energy and deposition, radiation transport,
radioactive heating and smoothing; these are profile discrepancies, not a
controlled measurement of solver error. The SNEC shell data are piecewise
constant for the reported point samples and volume-weighted norms.
