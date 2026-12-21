# Geant4 采样量能器 · Phase 2.1

串行模拟 SPD、铅转换层、PS 和 66 个 ECAL 采样周期。每个事例写入初级粒子四动量和顶点、初级 π⁰ 的直接衰变产物以及逐单元原始能量沉积。簇射投影在 Python 中计算。后续的 seeding、刻度和双光子重建可直接读取同一份数据。

## 几何与运行参数

右手坐标系以探测器前表面为 `z = 0`。横向每层 `10 × 10` 个 `40.4 × 40.4 mm²` 单元，覆盖 x、y 各 ±202 mm。按课件第 5 页，左上角为 0、右下角为 99，`ix` 向右递增、`iy` 向下递增。原点是 44、45、54、55 的公共顶点。cell 55 中心为 `(20.2, −20.2) mm`。

| 组件 | 材料 | z 范围（mm） |
|---|---|---:|
| SPD | `G4_POLYSTYRENE` | 0–15 |
| Vacuum Gap 1 | `G4_Galactic` | 15–28 |
| Lead Converter | `G4_Pb` | 28–43 |
| Vacuum Gap 2 | `G4_Galactic` | 43–56 |
| PS | `G4_POLYSTYRENE` | 56–71 |
| ECAL，66 个周期 | 每周期 2 mm `G4_Pb` + 4 mm `G4_POLYSTYRENE` | 71–467 |

SPD、PS 和 ECAL 灵敏单元使用 Geant4 NIST 的聚苯乙烯 `G4_POLYSTYRENE`，密度为 1.06 g/cm³。构型见 [polystyrene.mac](config/detector/polystyrene.mac)。World 使用 `G4_Galactic` 真空，全长 2 m × 2 m × 12 m。物理列表为 `FTFP_BERT`，使用默认 Production Cuts。

## 编译与 batch

在本机从项目根目录执行。CERN LCG view 提供 Geant4 11.4.2、C++ 编译器、CMake 和 Python 分析依赖。

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
export EXPAT_ROOT=/cvmfs/sft.cern.ch/lcg/releases/expat/2.7.1-17beb/x86_64-ubuntu2204-gcc11-opt
cmake -S . -B build
cmake --build build -j 4

./build/calo_demo macros/run_electron.mac
./build/calo_demo macros/run_gamma.mac
```

本机通过 `EXPAT_ROOT` 使用 CVMFS 已有的 Expat 开发文件。其他环境可加载自己的 Geant4、Expat 和物理数据库，必要时通过 `-DGeant4_DIR=...` 指定 `Geant4Config.cmake` 所在目录。

使用用户自定义 Geant4 11.4.2 编译项目，包括使用和不使用 LCG view 的步骤，见[编译与运行指南](docs/build-and-run.md)。

两组各 100 个 1 GeV 动能的单粒子事例，顶点为 `(20.2, −20.2, −5000) mm`，固定沿 +z，随机种子分别为 `(20261112, 101)` 与 `(20261112, 102)`。可通过 `/gun/particle`、`/gun/energy`、`/gun/position`、`/gun/direction` 更改束流，`/beam/maxTheta 0.01 rad` 在给定轴周围按立体角均匀发射，设为 0 恢复单一方向。另有正 pion 和原点边界测试宏。

首次运行得到 `output/phase2/electron_run0.root` 和 `gamma_run0.root`，重跑时追加数字后缀。请将两个几何 CSV 与 ROOT 放在一起。几何改变时使用独立的输出目录，程序会拒绝覆盖内容不匹配的映射。

## 切换构型

从项目根目录执行。运行宏先加载探测器参数，在 `/run/initialize` 后设置粒子源。下面的示例加载生产构型。

```text
/control/execute config/detector/polystyrene.mac
/run/initialize
/production/seeds 31125 41025
/control/execute config/beam/cell55.mac
/gun/particle e-
/beam/totalEnergy 5 GeV
/analysis/setFileName output/example/electron.root
/run/beamOn 10
```

`/gun/energy` 指定动能。`/beam/totalEnergy` 按当前粒子静质量换算动能，必须先选粒子。完整的 `.root` 文件名在首个 Run 原样使用，若已存在则增加数字后缀。旧式无扩展名前缀仍附加 `_runN`。新构型应使用新的输出目录。

```bash
./build/calo_demo macros/check_small.mac
python3 analysis/inspect_hits.py output/phase21/small/check.root --expect-events 10
```

[配置说明、密度扫描与样本命名](docs/configuration.md) · [验证记录](docs/validation.md)

## ROOT 数据

每个新文件含一行 `metadata`，记录配置版本、日期标签、CMake 配置时的 Git 修订、Geant4 版本、物理列表、World 材料与尺寸、几何参数、灵敏层材料 `active_material`、实际密度 `c8h8_density_g_cm3`、辐射长度和生产种子。用 `/production/date YYYYMMDD` 设日期，未指定时记为 `unspecified`。用 `/production/seeds` 在每个 Run 前设置种子，未通过此命令设置时两列为 0。

`events` 表每事例一行。能量单位 MeV，动量 MeV/c，位置 mm。入射动能由 `/gun/energy` 指定。

| 分支 | 内容 |
|---|---|
| `run_id`, `event_id` | 文件内 Run 与事例号 |
| `GEN_pdgid`, `GEN_E`, `GEN_kinetic_E`, `GEN_px`, `GEN_py`, `GEN_pz` | 初级粒子 PDG ID、总能量、动能、三动量 |
| `GEN_x_init`, `GEN_y_init`, `GEN_z_init` | 初级粒子顶点 |
| `GEN_decay_pdgid`, `GEN_decay_E`, `GEN_decay_px`, `GEN_decay_py`, `GEN_decay_pz` | 初级 π⁰ 直接衰变子粒子的等长向量，同一下标对应同一个粒子。电子、光子样本中为空向量。 |
| `RAW_SPD_Energy`, `RAW_PS_Energy` | 各 100 个 double，逻辑形状为 [iy, ix] |
| `RAW_ECAL_Energy` | 6600 个 double，逻辑形状为 [layer, iy, ix]，只计灵敏材料 |
| `RAW_Converter_Energy`, `RAW_Absorber_Energy` | 铅转换层及全部 ECAL 铅板各自的总沉积 |

`cell_geometry.csv` 给出横向坐标。`layer_geometry.csv` 给出各灵敏片的中心 z 和该层的首个体素编号。C++ 的 `CellId(ix, iy)` 和 `CellX/CellY` 在横向编号和索引间转换。`VoxelId(layer, iy, ix)` 与 `DecodeVoxel(id)` 在三维索引和一维编号间转换。Python 可用 `divmod(voxel_id, nx * ny)` 取层号和 cell ID，再用 `divmod(cell_id, nx)` 得到 iy、ix。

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

无显示连接时，可用 Geant4 ToolsSG 离屏驱动生成三种几何视角及两种入射条件的径迹 PNG。图像写到 `output/phase2/`，具体结果见 [验证报告](docs/validation.md)。远程 X11 的诊断与 OGLSX 情况见[可视化排查报告](docs/visualization-troubleshooting.md)。

```bash
env -u DISPLAY ./build/calo_demo macros/vis_offscreen.mac
```

## 检查 ROOT 与绘图

分析脚本使用 uproot、NumPy、Matplotlib 和 uproot 的 Awkward 后端。下列命令检查电子样本及其入射条件。

```bash
export XDG_CACHE_HOME="$(mktemp -d /tmp/calo-cache.XXXXXX)"
export MPLCONFIGDIR="$XDG_CACHE_HOME/matplotlib"
export PYTHONNOUSERSITE=1
python3 analysis/shower_profiles.py output/phase2/electron_run0.root output/phase2/gamma_run0.root
python3 analysis/inspect_hits.py output/phase2/electron_run0.root \
  --expect-events 100 --expect-pdgid 11 --expect-energy 1000 \
  --expect-position 20.2 -20.2 -5000 --expect-direction 0 0 1
```

[shower_profiles.py](analysis/shower_profiles.py) 使用共享的 uproot 和 Awkward Array 读取函数。纵向图展示 66 层灵敏材料的平均沉积、均值标准误与累计份额。横向图比较两组事例的 SPD、PS 和 ECAL 平均能量图，灰色代表零沉积，每列共用对数色标。见 [纵向图](output/phase2/profiles/longitudinal.png) 和 [横向图](output/phase2/profiles/transverse.png)。

单文件检查脚本兼容 Phase 1 和 Phase 2，读取 ROOT 旁的 `cell_geometry.csv`，生成五个组件的沉积直方图、一个事例及全样本的三层热图。热图使用 `x/y` 物理坐标。程序的完整数据路径和源码阅读顺序见 [架构说明](docs/architecture.md)，后续待讨论的物理和技术参数见 [技术决策](docs/design-decisions.md)。

## 重建与验证

从项目根目录安装 Python 依赖，再用生产清单重建已有数据。

```bash
uv venv --python 3.12
uv pip install -r analysis/reco/requirements.txt
uv run --no-project python production/run_pipeline.py --manifest /path/to/manifest.csv
```

也可用 `--simulate output/production/campaign --jobs 4` 从本地的 Geant4 构建开始运行。重建产物默认写入 `output/reco/`。

报告、验证图表和进度记录见 [Shashlik ECAL 报告仓库](https://github.com/Eric100911/shashlik-ecal-geant4-reco-report)。

- [五能点粒子鉴别](analysis/reco/PID.md) 给出 v2.3 的筛选条件、四种方案的分布图和重叠簇射检验的复算命令。
- [前表面均匀入射样本](https://github.com/Eric100911/shashlik-ecal-geant4-reco-report/blob/main/docs/reco/uniform-face.md) 记录后续位置刻度所用独立样本的生产与验证。

```text
.
├── CMakeLists.txt, main.cc
├── include/, src/          Geant4 应用
├── config/                 探测器与粒子源 macro
├── production/             扫描与生产清单生成
├── macros/                 batch 与可视化
├── analysis/               ROOT 检查、光子重建与绘图
├── data/                   本地生产数据，Git 忽略
├── docs/                   架构、决策与验证报告
├── REF/                    原有课程资料
└── output/                 模拟及分析输出，Git 忽略
```

历史分析入口见 [更新日志](CHANGELOG.md)。

## 参考资料

- 课程大作业的正式探测器背景和读出定义。 [数据分析大作业2026，PDF 第 3–6、9 页](<REF/数据分析大作业2026.pdf>)
- `G4Box` 半长、体积层次与 overlap 检查。 [实践7 粒子物理模拟(2)，PDF 第 25、28–30、41 页](<REF/实践7 粒子物理模拟(2).pdf>)
- 元素化学计量、NIST 材料与物理列表。 [实践8 粒子物理模拟(3)，PDF 第 6、9–10、15、19–20、25 页](<REF/实践8 粒子物理模拟(3).pdf>)
- Run、Event、Step 动作、计分和 Analysis Manager。 [实践9 粒子物理模拟(4)，PDF 第 12、19–20、25–34、36–40 页](<REF/实践9 粒子物理模拟(4).pdf>)
- 几何、用户动作和 ntuple 章节用于概念参考。API 和实现方式以安装版的示例为准。 [Geant4 Book for Application Developers，项目内 11.5 版](REF/Geant4-BookForApplicationDevelopers.pdf) · [11.4.2 B1](https://github.com/Geant4/geant4/tree/v11.4.2/examples/basic/B1) · [11.4.2 B4](https://raw.githubusercontent.com/Geant4/geant4/v11.4.2/examples/basic/B4/README.md)
