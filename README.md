# Geant4 采样量能器 Phase 1 Demo

这个串行应用模拟粒子穿过 SPD、铅转换层、PS 和一个 ECAL 采样周期。每个事例输出初级粒子 truth、三层逐 cell 能量沉积及两块铅板的总能量沉积。1 GeV 簇射会从这个薄结构中泄漏，输出用于检查几何、输运与计分。

## 几何与运行参数

右手坐标系以探测器前表面为 `z = 0`，粒子沿 `+z` 入射。三层灵敏材料各有 `6 × 6` 个 `200 × 200 mm²` 的单元，覆盖 `x, y ∈ [−600, 600] mm`。`cell_id = iy * Nx + ix`，两个方向的编号都随物理坐标增大。`(100, 100) mm` 是 cell 21 的中心，`(0, 0) mm` 是 cell 14、15、20、21 的公共顶点。两块铅板覆盖同样的横向面积。

| 组件 | 材料 | z 范围（mm） |
|---|---|---:|
| SPD | `C8H8_Demo` | 0–15 |
| Air Gap 1 | `G4_AIR` | 15–28 |
| Lead Converter | `G4_Pb` | 28–43 |
| Air Gap 2 | `G4_AIR` | 43–56 |
| PS | `C8H8_Demo` | 56–71 |
| ECAL Absorber | `G4_Pb` | 71–73 |
| ECAL Active Layer | `C8H8_Demo` | 73–77 |

`C8H8_Demo` 使用自然同位素组成的碳和氢，原子数比为 8∶8。**1.0 g/cm³ 是 Demo 的临时密度假设**，由 [`DetectorConfig.hh`](include/DetectorConfig.hh) 管理，程序初始化时会打印该值。`2 × 2 × 12 m³` 的 World 以原点为中心，World 的 `G4_AIR` 自然填充两段间隙。物理列表为 `FTFP_BERT`，保留默认 Production Cuts。粒子枪默认发射一个 1 GeV 电子，起点 `(100, 100, −5000) mm`，方向 `(0, 0, 1)`。

## 编译与 batch

在本机从项目根目录执行。CERN LCG view 提供 Geant4 11.4.2、C++ 编译器、CMake 和 Python 分析依赖。

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
export EXPAT_ROOT=/cvmfs/sft.cern.ch/lcg/releases/expat/2.7.1-17beb/x86_64-ubuntu2204-gcc11-opt
cmake -S . -B build
cmake --build build -j 4

./build/calo_demo macros/run_electron.mac
./build/calo_demo macros/run_gamma.mac
./build/calo_demo macros/run_pion.mac
./build/calo_demo macros/run_boundary.mac
```

本机通过 `EXPAT_ROOT` 使用 CVMFS 已有的 Expat 开发文件。其他环境可加载自己的 Geant4、Expat 和物理数据库，必要时通过 `-DGeant4_DIR=...` 指定 `Geant4Config.cmake` 所在目录。

使用用户自定义 Geant4 11.4.2 编译项目，包括使用和不使用 LCG view 的步骤，见[编译与运行指南](docs/build-and-run.md)。

四个 macro 分别生成 100 个事例。电子、光子、正 pion 和中心边界测试的随机种子依次为 `(20261112, 101)`、`(20261112, 102)`、`(20261112, 103)`、`(20261112, 104)`。首次运行写出 `output/phase1/{electron,gamma,pion,boundary}_run0.root`，重跑时给已有 ROOT 文件名加数字后缀。同目录的 `cell_geometry.csv` 由模拟的几何参数自动生成，修改几何后可通过 `/analysis/setFileName` 选用新的输出目录。每份 ROOT 的 `events` 表中，一行对应一个事例。能量使用 MeV，位置使用 mm，方向为单位矢量。三个 `*_edep_MeV` cell 数组均按 `cell_id` 排列，两块铅板各有一个标量沉积列。

## 交互式可视化

在 X11 可达且 Geant4 已包含 ToolsSG X11 Z-buffer 驱动的会话中，从项目根目录启动 `calo_demo`。

```bash
G4VIS_DEFAULT_DRIVER=TSG_X11_ZB ./build/calo_demo
```

`macros/vis.mac` 初始化并绘制几何。可在 Geant4 提示符下切换三维、纵向和横向视角，或调整粒子源后查看径迹与次级粒子。

```text
/vis/viewer/set/viewpointThetaPhi 45 30 deg
/vis/viewer/set/viewpointThetaPhi 90 0 deg
/vis/viewer/set/viewpointThetaPhi 0 0 deg
/gun/position 0 0 -5000 mm
/run/beamOn 1
```

无显示连接时，可用 Geant4 ToolsSG 离屏驱动生成三种几何视角及两种入射条件的径迹 PNG。图像写到 `output/phase1/`，具体结果见 [验证报告](docs/validation.md)。远程 X11 的诊断与 OGLSX 情况见[可视化排查报告](docs/visualization-troubleshooting.md)。

```bash
env -u DISPLAY ./build/calo_demo macros/vis_offscreen.mac
```

## 检查 ROOT 与绘图

分析脚本使用 uproot、NumPy、Matplotlib 和 uproot 的 Awkward 后端。下列命令检查电子样本及其入射条件。

```bash
export XDG_CACHE_HOME="$(mktemp -d /tmp/calo-cache.XXXXXX)"
export MPLCONFIGDIR="$XDG_CACHE_HOME/matplotlib"
PYTHONNOUSERSITE=1 python3 analysis/inspect_hits.py output/phase1/electron_run0.root \
  --expect-events 100 --expect-pdgid 11 --expect-energy 1000 \
  --expect-position 100 100 -5000 --expect-direction 0 0 1
```

脚本读取 ROOT 旁的 `cell_geometry.csv`，生成五个组件的沉积直方图、一个事例及全样本的三层热图。热图使用 `x/y` 物理坐标。程序的完整数据路径和源码阅读顺序见 [架构说明](docs/architecture.md)，后续待讨论的物理和技术参数见 [技术决策](docs/design-decisions.md)。

```text
.
├── CMakeLists.txt, main.cc
├── include/, src/          Geant4 应用
├── macros/                 batch 与可视化
├── analysis/               ROOT 检查与绘图
├── docs/                   架构、决策与验证报告
├── REF/                    原有课程资料
└── output/phase1/          ROOT、映射、诊断图及验证日志
```

## 参考资料

- 课程大作业的正式探测器背景和读出定义。 [数据分析大作业2026，PDF 第 3–6、9 页](<REF/数据分析大作业2026.pdf>)
- `G4Box` 半长、体积层次与 overlap 检查。 [实践7 粒子物理模拟(2)，PDF 第 25、28–30、41 页](<REF/实践7 粒子物理模拟(2).pdf>)
- 元素化学计量、NIST 材料与物理列表。 [实践8 粒子物理模拟(3)，PDF 第 6、9–10、15、19–20、25 页](<REF/实践8 粒子物理模拟(3).pdf>)
- Run、Event、Step 动作、计分和 Analysis Manager。 [实践9 粒子物理模拟(4)，PDF 第 12、19–20、25–34、36–40 页](<REF/实践9 粒子物理模拟(4).pdf>)
- 几何、用户动作和 ntuple 章节用于概念参考。API 和实现方式以安装版的示例为准。 [Geant4 Book for Application Developers，项目内 11.5 版](REF/Geant4-BookForApplicationDevelopers.pdf) · [11.4.2 B1](https://github.com/Geant4/geant4/tree/v11.4.2/examples/basic/B1) · [11.4.2 B4](https://raw.githubusercontent.com/Geant4/geant4/v11.4.2/examples/basic/B4/README.md)
