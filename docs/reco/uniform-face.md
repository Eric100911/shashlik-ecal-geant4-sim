# 第二轮位置刻度样本 · 20261216

已完成独立试跑和原生 HTCondor dry-run。正式作业 235093.0–299 已全部正常退出，300 份 ROOT 共 150,000 个事例通过验证。生产目录为 `output/production/20261216-v02_G4_POLYSTYRENE_uniformFace`，其中 manifest.csv 记录每片的种子和划分，source 和 source.sha256 保存构建时的模拟源码及校验值。

## 物理定义

Geant4 11.4.2，FTFP_BERT，G4_Galactic，v02 G4_POLYSTYRENE。固定顶点 (0,0,−5000) mm。在 SPD 前表面 z=0 独立均匀抽取 x、y，各在 ±202 mm 内。动量方向为 (x,y,5000) 归一化。用 GEN_px、GEN_py 分别乘以 5000/GEN_pz 恢复真值坐标（mm）。塔索引 ix=floor((x+202)/40.4)，iy=floor((202−y)/40.4)。注意 y 轴编号反向。ECAL 入口 z=71 mm 处的未偏转投影还要乘 5071/5000。边缘处可能已经越界，分析时须注明真值平面。

[粒子源](../../src/PrimaryGeneratorAction.cc) 的 /beam/uniformFace 默认关闭。[前表面宏](../../config/beam/uniform_face.mac) 将 maxTheta 置零并打开该模式。manifest 中 max_theta_rad=0.05707218 为四角角度上限。保留旧 60 mrad 样本独立验证。若估计旧锥内且命中前表面的条件平均，面积均匀事件应按 cos³θ 加权再归一化。未命中方形的事件无法由本样本恢复。

## 统计预算

1、2、5 GeV 单光子各 50,000 个，分别按偶数分片训练、奇数分片测试，各 25,000。每片 500 个，300 片。种子 (20261216, 50000–50299)。按文件名与 run_id、event_id 联合定位事例。试跑和原有宽角样本不并入此次生产。

每能点每塔预计 250 个测试入射点。若局部成簇及筛选效率为 ε，平均有效数为 250ε。按原残差宽度，内区、边缘、角落单轴均值标准误约为 0.24、0.38、0.53 mm 再除以 √ε。角落即使无损也达不到 0.5 mm，需约 56,600/ε 个生成事例每能点。保留 50,000 基线，待测得局部效率再决定是否补角落。

| 每塔分格 | 单格边长 mm | 每格每能点测试期望，筛选前 | 三能点合计 |
|---|---:|---:|---:|
| 1×1 | 40.4 | 250 | 750 |
| 2×2 | 20.2 | 62.5 | 187.5 |
| 4×4 | 10.1 | 15.6 | 46.9 |
| 8×8 | 5.05 | 3.9 | 11.7 |

建议先按能点画 2×2 子格，同时按最近边界法向合并等价边，角落单列。每能点测试集距最近边界 0–5 mm 预计有 25,000×[1−(394/404)²]≈1,222 个入射点。分别报告 joint−truth 残差、joint−raw 修正、有效计数及均值标准误。合并能点前检查能量依赖。

## 已验证

独立试跑在 `output/production/20261216-v02-face/checks`，第二种子 49001、49002、49005。三份各 500 事例通过 ROOT 校验，含粒子、能量、顶点、前向动量、投影范围、材料、种子及三层 RAW 长度和数值。合计 100 塔各 7–24 个真值落点，均匀性 χ²=108.67（99 自由度，p=0.238），x、y 的单样本 KS p 分别为 0.548、0.304。未运行下游成簇。

每 500 个事例 Geant4 用户 CPU 时间依次为 4.19、8.37、20.27 秒。外推约 0.91 CPU 小时、295 MB ROOT，未计环境启动、排队和日志。300 个宏与试跑宏逐项核对，仅种子不同。原生 condor_submit -dry-run 解析 300 个作业。

## 正式生产结果

25 个作业曾因节点断连被调度器重新安排，最终 300 个退出码均为 0。所有事例通过上述 ROOT 校验，150,000 对真值横向落点互不重复。下表是 z=0 前表面成簇筛选前的测试集计数。

| GeV | 测试集 | 每塔最少–最多 | 距最近边界 ≤5 mm |
|---|---:|---:|---:|
| 1 | 25,000 | 215–301 | 1,160 |
| 2 | 25,000 | 216–286 | 1,158 |
| 5 | 25,000 | 211–285 | 1,188 |

生产目录的 root/ 保存数据，manifest.csv 定义训练和测试分片。verification.log、face_counts.txt、check_face.py 和 root.sha256 分别保存校验结论、计数、落点检查脚本及文件摘要。

## 操作

以下为提交命令记录，本批已完成，请勿重复提交。
```bash
d=output/production/20261216-v02_G4_POLYSTYRENE_uniformFace
(cd "$d" && test ! -e cluster.id && condor_submit -terse run.sub > cluster.id && cat cluster.id)
```

全部完成后在仓库根目录执行。
```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
python3 production/prepare_polystyrene.py output/production/20261216-v02_G4_POLYSTYRENE_uniformFace --verify
```

如需重新准备，使用 [生产脚本](../../production/prepare_polystyrene.py) 的 `--date YYYYMMDD --uniform-face --binary /path/to/calo_demo` 和全新目录，确保二进制已包含新宏命令，并按服务器需要复制 lib。当前正式目录已备妥。六个旧事例的轨迹另存于 `output/tracks-v02`，可在该目录运行 `sha256sum -c cases.sha256`。
