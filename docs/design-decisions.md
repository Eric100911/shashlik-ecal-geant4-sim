# Phase 2 技术决策

| 决策 | 当前用途与边界 | 后续可讨论的方案 |
|---|---|---|
| 原生 C++ 几何与 `DetectorConfig` | 使用原生 G4GenericMessenger 读入外部宏中的尺寸、层厚、密度，构造与映射使用同一组计算。固定结构下，源码直接呈现放置逻辑。 | 需要与外部工具交换几何时再考虑 GDML。 |
| 循环使用 `G4PVPlacement` | 同层单元共享 Solid 和 Logical Volume。深度 0 的 copy number 对应 cell，父周期编号对应 layer。 | 将来可以比较 `G4PVReplica` 与 `G4PVParameterised` 的编号、几何限制及维护成本。 |
| 灵敏层材料 | v02 在 SPD、PS 和 ECAL 灵敏层使用 Geant4 NIST `G4_POLYSTYRENE`，密度为 1.06 g/cm³。v01 使用自然同位素碳、氢各八个原子组成的 `C8H8_Demo`，按 ECAL 的 24.1 X₀ 反推密度为 0.964 g/cm³，对照配置为 1.000 g/cm³。两段 13 mm 间隙填充 `G4_Galactic`。 | 光学属性须由材料及读出模型确定。 |
| `FTFP_BERT` | 直接使用 Geant4 提供的过程配置与默认 Production Cuts。 | 待确定正式层厚、观测量和精度要求后，再讨论 cuts 和电磁配置。 |
| `G4ParticleGun` | macro 设置顶点、动能、轴方向和可选的均匀立体角锥。 | 后续若需束斑、能谱或角分布，评估 GPS 或自定义源。 |
| `SteppingAction` | 逐步计分过程可以沿 PreStepPoint、Touchable、copy number 直接阅读。 | 体积和观测量增加后，与 B4c 的 Sensitive Detector、Hits Collection 比较。 |
| 串行执行 | 每次只处理一个 Event，事件缓冲区与 ROOT 文件生命周期清晰。 | 有生产需求时再评估并行运行、随机种子管理和 ntuple 合并。 |
| 事例级 ROOT ntuple | 保留 SPD、PS 和 ECAL 每个体素的原始沉积与初级粒子及 π⁰ 直接衰变 truth。由分析端按需投影。 | 形成正式数据定义后再讨论稀疏 hits、分层索引、单位与版本约定。 |
| 66 个采样周期 | 共用一个周期的体积定义，在初始化前通过 /calo/ecal/layerCount 切换周期数。 | 在事例重建阶段研究 seeding、能量刻度和簇射位置。 |

## 物理列表与阈值

Physics List 给粒子配置相互作用过程及相应模型和截面。`FTFP_BERT` 的强子非弹性部分用 Bertini 核内级联处理较低能区，用 Fritiof 和 Precompound 模型处理较高能区，并在适用的重叠能区过渡。它也注册标准电磁物理，用于电子及光子的输运。电磁簇射的增殖主要通过电子和正电子的轫致辐射、光子的电子对产生。电离造成能量沉积，多重散射改变横向扩展，低能光子还可经历康普顿散射与光电效应。Demo 未加磁场和光学物理。 [FTFP_BERT 物理列表说明](https://geant4.web.cern.ch/documentation/pipelines/master/plg_html/PhysicsListGuide/reference_PL/FTFP_BERT.html)

Production Cut 是用长度表达的次级粒子产生阈值。对使用该阈值的过程，Geant4 根据粒子种类和材料换算成能量，部分阈值以下的能量转移由局部沉积处理。Tracking Cut 则是对已产生且正在追踪的 Track 施加终止条件。应用保留默认设置，Geant4 11.4.2 的 `FTFP_BERT` 默认 range cut 为 0.7 mm，列表自身配置的中子时间限制仍然有效。 [Geant4 对产生阈值与追踪终止的说明](https://geant4.web.cern.ch/documentation/pipelines/master/bfad_html/ForApplicationDevelopers/TrackingAndPhysics/thresholdVScut.html) · [Geant4 11.4.2 FTFP_BERT 源码](https://raw.githubusercontent.com/Geant4/geant4/v11.4.2/source/physics_lists/lists/src/FTFP_BERT.cc)
