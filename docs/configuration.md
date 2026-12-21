# Phase 2.1 配置与样本

## 配置边界

从项目根目录运行。Geant4 在当前目录、源码根目录和源码 macros 目录查找宏。构建目录中旧版复制的宏可能已过时。每次切换几何时用同一个可执行文件启动新进程，保留独立的输出目录。不同几何的 CSV 映射不能混用。

| 宏或命令 | 用途 |
|---|---|
| [polystyrene.mac](../config/detector/polystyrene.mac) | 生产构型，SPD、PS 和 ECAL 灵敏层使用 NIST `G4_POLYSTYRENE`（1.06 g/cm³）。 |
| [small.mac](../config/detector/small.mac) | 加载生产构型后覆盖部分参数，检查非方形横向阵列、两周期及单位换算。 |
| [cell55.mac](../config/beam/cell55.mac) | 固定在 cell 55 中心，垂直入射。更改尺寸时须自行调整这个固定位置。 |
| [uniform_cone.mac](../config/beam/uniform_cone.mac) | 从 (0, 0, −5000) mm 在 +z 半角 0.01 rad 内按立体角均匀发射。 |
| [perpendicular.mac](../config/beam/perpendicular.mac) | 在同一源点固定沿 +z 发射。 |
| `/production/seeds` | 设定并记录两个正整数种子。不要再用其他随机数命令覆盖。回放或原生 `/random/setSeeds` 不会自动写入这两个字段。 |

几何的输入量是全长。尺寸、密度和单元数必须为正。Geant4 检查单位，C++ 在构造前检查几何关系。单元编号仍为 iy × nx + ix，体素编号为 layer × nx × ny + cell。单个轴只有一个单元时，旧的 CSV 绘图工具无法从相邻中心推断宽度。

## 生成生产清单

使用 [prepare_polystyrene.py](../production/prepare_polystyrene.py) 生成宏、清单和 HTCondor 提交文件。附加 `--uniform-face` 可生成 1、2、5 GeV 的前表面均匀入射光子。

```bash
python3 production/prepare_polystyrene.py output/production/campaign --date 20261215
```
