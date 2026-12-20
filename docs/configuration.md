# Phase 2.1 配置与样本

## 配置边界

从项目根目录运行。Geant4 在当前目录、源码根目录和源码 macros 目录查找宏。构建目录中旧版复制的宏可能已过时。每次切换几何或密度时用同一个可执行文件启动新进程，保留独立的输出目录。不同几何的 CSV 映射不能混用。

| 宏或命令 | 用途 |
|---|---|
| [v02.mac](../config/detector/v02.mac) | 当前生产构型。沿用 v01 几何，SPD、PS 和 ECAL 灵敏层使用 NIST `G4_POLYSTYRENE`（1.06 g/cm³）。 |
| [v01.mac](../config/detector/v01.mac) | 基准尺寸和 v01 灵敏层材料 `C8H8_Demo`。World 可选 G4_Galactic 或 G4_AIR。两段间隙始终为真空。 |
| [small.mac](../config/detector/small.mac) | 加载 v01 后覆盖部分参数，检查非方形横向阵列、两周期及单位换算。 |
| [cell55.mac](../config/beam/cell55.mac) | 固定在 v01 的 cell 55 中心，垂直入射。更改尺寸时须自行调整这个固定位置。 |
| [uniform_cone.mac](../config/beam/uniform_cone.mac) | 从 (0, 0, −5000) mm 在 +z 半角 0.01 rad 内按立体角均匀发射。 |
| [perpendicular.mac](../config/beam/perpendicular.mac) | 在同一源点固定沿 +z 发射。 |
| `/production/seeds` | 设定并记录两个正整数种子。不要再用其他随机数命令覆盖。回放或原生 `/random/setSeeds` 不会自动写入这两个字段。 |

几何的输入量是全长。尺寸、密度和单元数必须为正。Geant4 检查单位，C++ 在构造前检查几何关系。单元编号仍为 iy × nx + ix，体素编号为 layer × nx × ny + cell。单个轴只有一个单元时，旧的 CSV 绘图工具无法从相邻中心推断宽度。

## 复现 v01 密度扫描

先按 [README](../README.md) 加载环境和编译。生成器要求新的目录，避免覆盖原清单。运行已有清单时另选新目录，防止自动添加的文件名后缀使清单指向旧文件。

```bash
set -e
dir=output/phase21/density
python3 production/generate_macros.py "$dir" --date 20261214 --scan
for job in "$dir"/macros/*.mac; do
    log="$dir/logs/$(basename "$job" .mac).log"
    ./build/calo_demo "$job" > "$log" 2>&1
done
export MPLCONFIGDIR="$PWD/build/cache"
python3 analysis/density_scan.py "$dir"
```

脚本按 manifest.csv 逐文件核对 GEN、RAW、密度和种子，输出 density_scan.csv 和 density_scan.png。横轴为实际材料密度，误差线是均值标准误。active_share 定义为所有 ECAL 灵敏片沉积之和除以灵敏片与 ECAL 铅板沉积之和。该比值不含上游组件。peak_layer 从 0 开始，mean_z_mm 按灵敏片沉积加权。

## 生成生产清单

v02 使用 [prepare_polystyrene.py](../production/prepare_polystyrene.py) 生成宏、清单和 HTCondor 提交文件。附加 `--uniform-face` 可生成 1、2、5 GeV 的前表面均匀入射光子。

```bash
python3 production/prepare_polystyrene.py output/production/v02 --date 20261215
```

复现 v01 生产批次时使用旧入口。

```bash
python3 production/generate_macros.py output/production/20261214-v01 --date 20261214 --density 0.964 --pi0-to-2gamma
```

该命令仅写出清单与宏。日期为样本标签。完整计划包括八档光子各 2000 个，50 GeV 电子和正 pion 各 2000 个，10 GeV π⁰ 共 10000 个。名义能量是总能量。所有任务读取运行时的 v01.mac，生产前应保存确认后的宏和源代码版本，在干净版本上重新运行 CMake 以更新 Git 标识。

`--pi0-to-2gamma` 仅在 π⁰ 任务中加载 [双光子宏](../config/beam/pi0_to_2gamma.mac)。它修改该进程内的 π⁰ 衰变表，包括次级 π⁰。Geant4 11.4.2 中 0 和 1 号道分别为双光子和 Dalitz 道，切换版本后需重新核对。此模式的效率分母是已指定双光子道的生成事例。省略该选项则保留自然分支比，文件标记为 inclusiveDecay。双光子选择可用 GEN_decay_pdgid 复核。

v01 按 24.1 X₀ 反推密度 0.964 g/cm³，标签为 `scintC8H8Density0p964`。对照配置见 [v01_density1p000.mac](../config/detector/v01_density1p000.mac)，标签为 `scintC8H8Density1p000`。历史扫描中 0.965 点保持原值。
