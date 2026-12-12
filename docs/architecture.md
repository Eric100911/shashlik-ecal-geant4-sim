# 从源码读懂一次模拟

## 启动与初始化

从 [`main.cc`](../main.cc) 开始。`main()` 创建串行 RunManager，向它交付 `DetectorConstruction`、参考物理列表 `FTFP_BERT` 与 `ActionInitialization`，随后交由 Geant4 UI 执行 macro。串行 RunManager 接到 `ActionInitialization` 后调用 `Build()` 注册用户动作。`/run/initialize` 构建几何并初始化物理。`/run/beamOn` 进入 Run，并由 RunManager 调度事件循环。batch 与交互模式使用同一套几何、物理和用户动作。

## 几何与单元身份

接着对照 [`DetectorConfig.hh`](../include/DetectorConfig.hh) 和 [`DetectorConstruction.cc`](../src/DetectorConstruction.cc) 中的 `Construct()`。`G4Box` 是 Solid，只描述形状，其三个尺寸参数是半长。`G4LogicalVolume` 把 Solid 与材料关联起来，并承载可视化属性。`G4PVPlacement` 将 Logical Volume 放在母体中，指定坐标和 copy number。由于同层单元的形状、材料和显示属性都相同，一层只需定义一个 Solid 和一个 Logical Volume，再创建 36 个 placement。

横向外层循环遍历 `iy`，内层遍历 `ix`，编号为 `iy * Nx + ix`。各灵敏层使用相同的中心坐标和编号。步进时用 Logical Volume 指针识别层，再从当前 placement 的 Touchable 读出 copy number。五个计分组件中，两个整块铅板只累计各自的总能量。

## 从初级粒子到 ROOT

1. [`ActionInitialization.cc`](../src/ActionInitialization.cc) 的 `Build()` 安装粒子源、RunAction、EventAction 和 SteppingAction，并连接动作之间的数据依赖。
2. [`RunAction.cc`](../src/RunAction.cc) 定义事例 ntuple。`BeginOfRunAction()` 打开 ROOT 文件，`EndOfRunAction()` 写入并关闭文件。一次 Run 对应该次 `/run/beamOn` 调度的一组 Event。
3. [`PrimaryGeneratorAction.cc`](../src/PrimaryGeneratorAction.cc) 的 `GeneratePrimaries()` 调用 `G4ParticleGun::GeneratePrimaryVertex()`，把顶点和初级粒子放入当前 `G4Event`。macro 中的 `/gun/` 命令在下一次发射时生效。
4. [`EventAction.cc`](../src/EventAction.cc) 的 `BeginOfEventAction()` 将三个 cell 数组及两块铅板的计分清零。一个 Event 从初级粒子开始，也包括输运中产生的次级粒子。每个被输运的粒子对应一条 Track，Geant4 把 Track 的输运分成多个 Step。
5. [`SteppingAction.cc`](../src/SteppingAction.cc) 的 `UserSteppingAction()` 读取 `GetTotalEnergyDeposit()` 和 PreStepPoint 的 Touchable。PreStepPoint 标识该步从哪个体积出发。位置落在几何边界附近时，这一点对归属单元尤其重要。所有 Track 都走这条计分路径。
6. `EndOfEventAction()` 汇总三个灵敏层的能量，读取初级顶点和粒子的 truth，并提交一行 ntuple。Geant4 Analysis Manager 通过绑定的事件数组写出逐 cell 能量。能量列以 MeV 表示，位置列以 mm 表示，方向列为无量纲单位矢量。零沉积事例同样提交一行。

下游 [`inspect_hits.py`](../analysis/inspect_hits.py) 用 ROOT 文件做事件检查，用 CSV 把每列 cell 下标映射到物理坐标。这个脚本位于模拟流程之外，可以单独运行。

应用骨架和 Logical Volume 识别参考 B1。纵向采样结构和按 Step 计分的动作分工参考 B4 与 B4a。后续研究 hits 时可对照 B4c 的 Sensitive Detector 和 Hits Collection。 [Geant4 11.4.2 B1](https://github.com/Geant4/geant4/tree/v11.4.2/examples/basic/B1) · [B4](https://raw.githubusercontent.com/Geant4/geant4/v11.4.2/examples/basic/B4/README.md) · [B4a SteppingAction](https://raw.githubusercontent.com/Geant4/geant4/v11.4.2/examples/basic/B4/B4a/src/SteppingAction.cc) · [B4c CalorimeterSD](https://raw.githubusercontent.com/Geant4/geant4/v11.4.2/examples/basic/B4/B4c/src/CalorimeterSD.cc)
