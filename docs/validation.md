# Phase 2.1 运行时配置验证

本次使用 Geant4 11.4.2、LCG 110a 和 GCC 13，在 `cf2677d` 基础上带未提交改动构建。执行 `cmake -S . -B build` 和 `cmake --build build -j 4`。以下结果来自本地运行，输出目录由 Git 忽略。旧 Phase 2 使用空气 World，其结果单独保留。

## 几何、读出与错误输入

- `./build/calo_demo macros/check_small.mac` 使用 4 × 3 单元、2 个周期。Geant4 打印 160 × 90 × 85 mm，灵敏层中心 75.5、82.5 mm，CSV 首体素编号 0、12。10 个电子事例的 SPD、PS、ECAL 数组分别有 12、12、24 项。入射点 (60, 30) mm 的 SPD 峰均为 cell 3。再次运行时保留原文件并生成 check_1.root。使用 `analysis/inspect_hits.py` 回读和绘图成功。
- 在 output/phase21/tests 下用同一 build/calo_demo 执行 check_geometry.mac。v01 尺寸为 404 × 404 × 467 mm。大小两种几何均完成 placed overlap 检查。
- 执行 check_event_reset.mac 前创建 output/phase2/reset_seed。三个 Run 分别写入 2、1、1 个事例，metadata 各一行。回放事例的五个 RAW 分支逐项一致，偏出探测器的事例五项均为零。
- 负 nx、初始化后修改 nx、未知 World 材料及 World 长度仅 10 cm 的四个错误宏均返回 1。见 [测试目录](../output/phase21/tests/)。
- 预运行发现，宏传递带多位小数的动能会发生舍入。50 GeV 电子读回 50000.01099891 MeV。改用 /beam/totalEnergy 和 Geant4 粒子静质量后，[预运行](../output/phase21/pilot/) 的 1 GeV γ、50 GeV 电子、50 GeV π⁺、10 GeV π⁰ 各 5 个事例均读回目标总能量。前三组极角在 0.01 rad 内。π⁰ 垂直入射，双光子专用宏将两个衰变道的分支比分别设为 1、0，5 个事例的直接子粒子均为 [22, 22]。此项验证不涉及重建效率。

## C8H8 密度扫描

[历史复现入口](../CHANGELOG.md) · [最终清单](../output/phase21/density/manifest.csv) · [结果 CSV](../output/phase21/density/density_scan.csv) · [诊断图](../output/phase21/density/density_scan.png)

5 GeV 总能量电子沿 +z 穿过 cell 55 中心。每点 200 个独立事例。三个灵敏组件共同改变密度。最终结果取自 density 目录，早期用动能换算的 scan 目录不参与统计。Geant4 对带单位命令的转换会带来约 10⁻⁶ g/cm³ 以内的微小舍入，分析使用 metadata 中的实际密度。ROOT 回读检查了事例数、真值、数组形状、有限性、非负性和种子。

| 名义密度 (g/cm³) | ECAL 厚度 (X₀) | ECAL 灵敏层平均沉积 ± 标准误 (MeV) | 灵敏层沉积占比 |
|---:|---:|---:|---:|
| 0.850 | 24.0312 | 684.0 ± 2.8 | 14.93% |
| 0.900 | 24.0614 | 710.1 ± 3.0 | 15.53% |
| 0.965 | 24.1006 | 743.2 ± 3.1 | 16.30% |
| 1.000 | 24.1217 | 762.9 ± 3.0 | 16.70% |
| 1.100 | 24.1819 | 817.1 ± 3.4 | 17.91% |

按 [课件第 3 页](../REF/数据分析大作业2026.pdf)，15 mm 转换层与 66 周期 ECAL 分开计算。Geant4 给出铅的 X₀ 为 5.61253 mm，因此转换层为 2.67259 X₀。ECAL 中 132 mm 铅贡献 23.51879 X₀。固定化学组成和厚度，密度 ρ 以 g/cm³ 计，ECAL 总厚度约为 (23.51879 + 0.60286 ρ) X₀。将 24.1 当作精确数时得到 0.96408 g/cm³。若按 24.05 至 24.15 X₀ 的舍入区间，则密度约为 0.881 至 1.047 g/cm³。该范围仅反映取整假设。电子扫描展示响应对材料参数的敏感度，缺少独立测量时无法据此唯一确定材料密度。

# Phase 2 验证报告

测试使用本机 Geant4 11.4.2 和 CERN LCG 110a 环境。编译命令与软件依赖见 [README](../README.md)。Phase 1 的历史结果和环境细节保留在本文后半部分。

## 几何和寻址

先设 `DetectorConfig::layerCount = 2` 编译运行，构造了 83 mm 厚的探测器。在相同横向位置 (60.6, 101) mm 的两片灵敏材料中央分别发射 100 keV 电子。z = 75 mm 的事例仅有体素 26 记录 0.1 MeV，z = 81 mm 的事例仅有体素 126 记录 0.1 MeV。两次均对应 cell 26，即 ix = 6、iy = 2。 [测试 macro](../output/phase2/validation/two_periods.mac)

将层数恢复为 66 并重编译。逐个验证 0–6599 的体素编号与三维索引往返转换。对照 Geant4 ASCIITree 导出的 [几何树](../output/phase2/geometry_tree.txt)，核对了 SPD、PS 各 100 个单元，以及 66 个周期中的 66 块铅板和 6600 个灵敏体素。灵敏片中心为 75、81、…、465 mm，z 从探测器前表面计。两段真空中心为 21.5 和 49.5 mm。构造和递归 overlap 检查完成，日志中无几何异常。 [几何检查日志](../output/phase2/validation/geometry.log) · [纵向几何图](../output/phase2/geometry_longitudinal.png)

## 生产和分析

以下命令在项目根目录、加载 LCG 并编译后运行。检查两周期和正式几何时分别使用各自的输出目录。

~~~bash
mkdir -p output/phase2/reset_seed
./build/calo_demo macros/check_geometry.mac
./build/calo_demo macros/run_electron.mac
./build/calo_demo macros/run_gamma.mac
./build/calo_demo macros/check_event_reset.mac
env -u DISPLAY ./build/calo_demo macros/vis_offscreen.mac
python3 analysis/shower_profiles.py output/phase2/electron_run0.root output/phase2/gamma_run0.root
~~~

两组动能均为 1000 MeV，位置 (20.2, −20.2, −5000) mm，方向 (0, 0, 1)，锥角为 0。两个文件的 run_id 均为 0，event_id 为 0–99。逐事例检查了初级粒子 PDG ID、动能、总能量、方向、顶点和空衰变向量。所有 RAW 值有限且非负，SPD 和 PS 各 100 项，ECAL 6600 项。保存随机状态后，第二个事例的所有非编号列与独立回放完全一致。偏出阵列的事例仍写出一行，RAW 全零。旧版电子文件也通过了 100 × 36 数组读取检查。

| 样本 | SPD 平均沉积 | PS 平均沉积 | ECAL 灵敏材料平均沉积 | 平均纵向曲线最大值位置 | 沉积加权平均 z | cell 55 占 ECAL 灵敏层沉积的比例 |
|---|---:|---:|---:|---:|---:|---:|
| 电子 | 3.05 MeV | 24.46 MeV | 133.00 MeV | 87 mm | 134.73 mm | 69.34% |
| 光子 | 0.52 MeV | 19.60 MeV | 141.04 MeV | 99 mm | 141.57 mm | 74.12% |

纵向曲线先对每个周期的 100 个 cell 求和，再对 100 个事例取平均。累计曲线按整个样本的 ECAL 灵敏材料总沉积归一化。加权平均 z 和横向比例同样按整个样本的沉积加权。表中的峰位是本批样本中平均沉积最大的采样层中心，受采样间距及统计涨落影响。铅转换层与 PS 位于 ECAL 前方，ECAL 纵向曲线只覆盖 66 片灵敏材料。 [纵向对比](../output/phase2/profiles/longitudinal.png) · [横向对比](../output/phase2/profiles/transverse.png)

## π⁰ 直接衰变和束流检查

额外运行了 [独立测试 macro](../output/phase2/validation/truth.mac)。3 个动能 10 GeV 的初级 π⁰ 事例均记录 2 个 PDG ID 为 22 的直接子粒子，子粒子的总能量与三动量分量之和分别与母粒子相符，最大绝对差小于 6 × 10⁻⁹ MeV 或 MeV/c。该检查只使用生成信息。在同一进程里改用 1 MeV 光子后衰变向量清空。100 个锥角测试事例的 θ 在 0.000408–0.009949 rad 内，将半角从 0.01 rad 设回 0 后，方向恢复为 +z。

---

# Phase 1 验证报告

## 环境

验证使用 AlmaLinux 9.7（x86-64）和 CERN CVMFS 的 `LCG_110a/x86_64-el9-gcc13-opt` 环境。

| 项目 | 实际环境 |
|---|---|
| Geant4 | 11.4.2 |
| CMake | 3.30.6 |
| C++ | GCC 13.1.0 |
| Python | 3.13.11 |
| 分析库 | uproot 5.7.1、NumPy 2.4.4、Matplotlib 3.11.0、Awkward 2.9.0 |
| Geant4 物理数据库 | `/cvmfs/geant4.cern.ch/share/data`，12 项均可访问 |
| `Geant4Config.cmake` | `/cvmfs/sft.cern.ch/lcg/releases/Geant4/11.4.2-3e5c4/x86_64-el9-gcc13-opt/lib64/cmake/Geant4/Geant4Config.cmake` |
| 图形环境 | 安装版具备 OpenGL X11，无 Qt。当前会话的 X11 display 无法连接。 |

使用安装目录 `share/Geant4/examples/basic` 下同版本的 B1、B4a 和 B4c。课程提供的应用开发指南是 11.5 版，参考了其几何、用户动作和 Analysis Manager 章节。

主机已有 Expat 2.5.0 运行库，缺少开发头文件。配置时用 `EXPAT_ROOT` 指向 CVMFS 已有的 2.7.1 开发目录。CMake 缓存使用该目录的头文件和共享库，`ldd build/calo_demo` 确认程序解析到同一目录的 `libexpat.so.1`。

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
export EXPAT_ROOT=/cvmfs/sft.cern.ch/lcg/releases/expat/2.7.1-17beb/x86_64-ubuntu2204-gcc11-opt
cmake -S . -B build
cmake --build build -j 4
```

## 几何

```bash
mkdir -p output/phase1
./build/calo_demo macros/check_geometry.mac > output/phase1/geometry.log 2>&1
```

构造时开启 placement overlap 检查。初始化后执行 `/geometry/test/run placed`，Geant4 递归检查所有普通子体积。日志中构造和独立测试各给出 110 个 `OK!`，独立测试显示 `Geometry overlaps check completed !`。两轮共 220 项，未出现 overlap 或 Geant4 异常。

同时用 Geant4 ASCIITree 的详细模式导出 [geometry_tree.txt](../output/phase1/geometry_tree.txt)。逐行解析物理放置、copy number、材料、密度和全局 extent，并与设计值比较。

| 检查 | 结果 |
|---|---|
| SPD、PS、ECAL 灵敏层 | 各 36 个 `C8H8_Demo` 单元，密度 1.0 g/cm³。z 范围依次为 0–15、56–71、73–77 mm。 |
| 铅板 | 两块独立的 `G4_Pb` 体积，z 范围为 28–43 和 71–73 mm。 |
| 空气间隙 | 15–28 和 43–56 mm 内使用 World 的 `G4_AIR`。 |
| 横向放置 | 三层均有唯一的 ID 0–35，边长 200 mm。对每个 ID，三层的 x/y extent 相同，整层及两块铅板均覆盖 ±600 mm。 |
| World 边界 | x/y 为 ±1000 mm，z 为 ±6000 mm。77 mm 厚的探测器、cell 中心入射点和边界入射点都位于 World 内。 |

## 粒子输运

从项目根目录使用编译得到的 `calo_demo` 执行四个 100 事例 macro。

```bash
./build/calo_demo macros/run_electron.mac
./build/calo_demo macros/run_gamma.mac
./build/calo_demo macros/run_pion.mac
./build/calo_demo macros/run_boundary.mac
```

四组均完成初始化和输运，日志未出现 Geant4 异常或导航异常。运行时材料阈值表显示 gamma、e⁻、e⁺ 和 proton 的默认 range cut 均为 0.7 mm，能量阈值随材料而变。四组的动能均为 1000 MeV，方向为 `(0, 0, 1)`。

在加入完整几何前，先用临时 macro 执行 `/run/initialize`、`/random/setSeeds 20261112 101`、`/tracking/verbose 1` 和 `/run/beamOn 1`，确认默认粒子枪能产生一个事例。初次启动检查发现 Geant4 的 `/control/execute` 将宏路径周围的引号视为文件名的一部分，移除后该测试通过。 [source_smoke.log](../output/phase1/source_smoke.log)

| 测试 | PDG ID | 顶点（mm） | 随机种子 | ROOT |
|---|---:|---|---|---|
| 电子 | 11 | (100, 100, −5000) | 20261112, 101 | [electron_run0.root](../output/phase1/electron_run0.root) |
| 光子 | 22 | (100, 100, −5000) | 20261112, 102 | [gamma_run0.root](../output/phase1/gamma_run0.root) |
| 正 pion | 211 | (100, 100, −5000) | 20261112, 103 | [pion_run0.root](../output/phase1/pion_run0.root) |
| 中心边界电子 | 11 | (0, 0, −5000) | 20261112, 104 | [boundary_run0.root](../output/phase1/boundary_run0.root) |

## ROOT 与诊断图

在同一个 LCG 环境下执行下列检查。缓存目录用于当前服务器的字体和 Matplotlib 配置。

```bash
export XDG_CACHE_HOME="$(mktemp -d /tmp/calo-cache.XXXXXX)"
export MPLCONFIGDIR="$XDG_CACHE_HOME/matplotlib" PYTHONNOUSERSITE=1
inspect_case() {
  local sample="$1" pdgid="$2" xy="$3"
  python3 analysis/inspect_hits.py "output/phase1/${sample}_run0.root" \
    --expect-events 100 --expect-pdgid "$pdgid" --expect-energy 1000 \
    --expect-position "$xy" "$xy" -5000 --expect-direction 0 0 1
}
inspect_case electron 11 100
inspect_case gamma 22 100
inspect_case pion 211 100
inspect_case boundary 11 0
```

四个 ROOT 文件都可读取，`run_id` 为 0，`event_id` 完整覆盖 0–99。生成粒子的 PDG ID、动能、顶点和方向逐行符合上表。三列逐 cell 能量各有 `100 × 36` 个值，ROOT 对应列的类型为 `vector<double>`。所有沉积能量有限且非负。逐层求和与对应总量之差最大为 `7.11 × 10⁻¹⁵ MeV`。

光子样本包含 13 个全零沉积事例。事例 4 的 PS、ECAL 灵敏层和两块铅板都有沉积，紧接着的事例 5 的所有数组和标量均为零。四组沉积均存在事例间涨落，图表用于输运和计分检查。

另用随机状态回放单独验证事例清零。

```bash
mkdir -p output/phase1/reset_seed
./build/calo_demo macros/check_event_reset.mac > output/phase1/reset_check.log 2>&1
```

Run 0 的事例 0 在全部五个计分组件中均有沉积。保存事例 1 的初始随机状态，在 Run 1 中重放同一事例。除了 `run_id` 和 `event_id`，16 列 truth 与沉积数据逐字节相同，其中包括 108 个 cell 值。这说明同一 Run 的事例 1 没有继承事例 0 的沉积。Run 2 改用 `(900, 900, −5000) mm` 的束流顶点，仍写出一行，其五项沉积标量和全部 cell 均为零。 [重置验证日志](../output/phase1/reset_analysis.log)

[cell_geometry.csv](../output/phase1/cell_geometry.csv) 中的 36 个中心点与原生几何树逐层一一对应，108 处坐标比较均一致。用非对角线的 cell 10 检查 Matplotlib 网格，能量绘制在 `(300, −300) mm`，横纵坐标均按物理方向递增。实际电子样本中，cell 中心入射时三层都以 cell 21 为主。中心边界样本中，三层的主要沉积都位于共用原点的四个 cell 14、15、20、21。

四个样本共生成 12 张诊断图，每组包括 `energy_distributions.png`、`run0_event0_cell_maps.png`、`mean_cell_maps.png`。光子的事例 0 为全零沉积，使用 `--event 2` 可选择一个非零事例。ROOT 类型、逐组能量统计及各层有沉积的 cell ID 见 [交叉检查日志](../output/phase1/analysis_crosscheck.log)。

## 可视化

```bash
env -u DISPLAY ./build/calo_demo macros/vis_offscreen.mac > output/phase1/vis_offscreen.log 2>&1
```

Geant4 的 ToolsSG 后端成功离屏导出 5 张 1200 × 900 PNG。整体图可见堆叠结构，纵向图可分辨 5 个组件和 2 段空气间隙，沿 z 轴观察时可数出 6 × 6 个单元。 [三维图](../output/phase1/geometry_3d.png) · [纵向图](../output/phase1/geometry_longitudinal.png) · [横向图](../output/phase1/geometry_transverse.png)

两张输运图可见入射电子及分叉的光子、正电子径迹。可视化 Run 的 ROOT truth 分别确认粒子从 `(100, 100, −5000) mm` 和 `(0, 0, −5000) mm` 沿 `+z` 入射。当前环境的 X11 交互 OpenGL 窗口仍待在可用显示会话中实测。 [单元中心入射](../output/phase1/transport_electron.png) · [边界入射](../output/phase1/transport_boundary.png)

还实测了交互式终端入口。在独立目录启动程序，不传 batch macro，输入一次 `/run/beamOn 1` 后正常退出，生成一份 ROOT 文件和 ToolsSG PNG。 [交互测试日志](../output/phase1/interactive.log)

```bash
mkdir -p output/phase1/interactive_session
(
  cd output/phase1/interactive_session
  printf '%s\n' '/analysis/setFileName terminal' '/run/beamOn 1' 'exit' |
    env -u DISPLAY G4VIS_DEFAULT_DRIVER=TSG_OFFSCREEN ../../../build/calo_demo > ../interactive.log 2>&1
)
```

同样的交互测试再次运行后，程序生成 `terminal_run0_1.root`，已有 `terminal_run0.root` 的 SHA-256 保持一致。 [重跑日志](../output/phase1/rerun_verified.log)

## 运行问题与剩余验证

- CMake 查找 Expat 开发文件的问题由已有的 CVMFS 目录解决。Geant4 的 macro 路径引号问题在源验证时修正。
- 此沙箱中 uproot 默认路径读取会等待异步文件系统。检查脚本把本地二进制文件对象直接交给 uproot，用同一套检查验证了实际的 Geant4 ROOT 文件。
- 图形验证已覆盖离屏导出与交互终端，带窗口的 OpenGL 操作待在支持 X11 的环境中验证。材料密度仍是设定值。
