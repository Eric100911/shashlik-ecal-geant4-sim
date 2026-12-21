# 五能点粒子鉴别与窗口重叠检验

在计算仓库根目录运行，依赖见同目录 requirements.txt。五能点生产目录包含 manifest.csv 和 root/。重叠检验另读 v02 重建的 single.npz。生成物按分析批次保存在输出目录。

```bash
out=output/pid-window-study
python analysis/reco/pid_windows.py output/calo-reco-20261221-v02-pid/manifest.csv "$out" \
    --reference output/shashlik-ecal-report/talk/pid/five.csv
python analysis/reco/pid_window_plots.py "$out" --all-pairs
python analysis/reco/pid_overlay.py "$RECO_OUTPUT/single.npz" "$out/overlay.csv"
PYTHONPATH=analysis/reco python -m unittest discover -s analysis/reco/tests
```

将 RECO_OUTPUT 设为已有的 v02 重建结果目录。可省略 --reference，此选项核对旧表中 80 个混淆矩阵的全部计数。省略 --all-pairs 时每档只画六对联合分布。

## 从沉积到变量

- events.npz 每行对应一个单粒子事例。energy 为束流总能量（GeV），label 按光子、电子、正 π 介子编码为 0、1、2。5、10、20、50、100 GeV 每类每档 2,000 例，偶数分片训练，奇数分片检验。20 GeV 仅用于粒子鉴别。
- SPD、PS 为全平面原始沉积（MeV），ECAL 为全平面原始沉积（GeV）。R 在同单位下取 PS 与 ECAL 比值。
- PS 和 ECAL 逐格相加，最大格为公共窗口中心。只计探测器内的格子。C13、C35 依次为中心格与 3×3、3×3 与 5×5 的能量比。
- M2、M3、M5 依次表示全图、3×3、5×5 内关于各自能量加权质心的横向二阶矩（mm²）。D、D3、D5 为各范围内逐格能量占比的平方和。

## 判别与结果

cuts.csv 的 pooled 合并五档训练，其余行按能点训练。每个 method 下所有条件同时满足才接受为电磁候选。区间含下限、不含上限。PS、ECAL、SPD 的单位同上。ECAL 只扫下限，其余单变量在不同观测值处扫描连续区间。电磁粒子接受率与正 π 介子拒绝率等权，电磁粒子中光子和电子等权。原始三类样本数相同，故区间内每个光子和电子记 +1，正 π 介子记 −2。最大区间和等价于最优单变量得分。联合条件逐个更新区间，保持其余条件固定，至边界不变或六轮结束，得到局部解。

独立用训练光子和电子在 0 至 10 MeV 按 0.1 MeV 扫描 SPD 阈值，最大化两类正确率的算术平均值，同分取最低值。通过电磁筛选后，低于阈值判光子，其余判电子。

metrics.csv 的 local 表示逐档设阈。nij 的行 i 是真值，列 j 是判别结果。em、reject 分别以 2,000 个电磁粒子和 1,000 个正 π 介子为分母。balanced 取两者均值。macro 是三类正确率均值。means.csv 对五档等权平均。所有效率以 0 到 1 记录。

distributions.pdf 按能量升序排列。完整图册每档 13 页，前两页为 12 个变量的直方图，随后 11 页为全部 66 对联合分布。直方图首末箱并入越界值，虚线为单变量统一阈值。散点图中 SPD、R、全图二阶矩和 PS 使用线性与对数衔接的坐标。左上双能量比图的虚线框取联合筛选条件。

## 相邻光子的影响

从旧样本中选取落在前表面内的 1、2、5、10 GeV 预留检验光子，用随机种子 42690 打乱后两两无放回叠加。沿用双峰与每簇 100 MeV 筛选。两个重建中心与两个真值落点有两种配对，取较大距离较小的那种。对 5×5 窗口共享非零沉积的事例，在同一中心比较叠加图与对应孤立光子图。raw 直接在窗口内求和，nearest 把共享格分给较近中心，等距按峰高比例分配。overlay.csv 记录逐簇绝对差的均值、中位数和第 90 百分位。全图对照将同一叠加图分别与两个孤立光子比较。

## 仅使用九格及 PS 下限的对照

PSmin 对全平面 PS 沉积只设下限，PS3min 对同一 PS + ECAL 最大格周围九格的 PS 沉积只设下限，均以 MeV 计。PS 允许双边区间。M3+C13+D3 与 C13+M3+D3 用两种更新顺序检查联合选择。区间两端均无穷表示该变量在最后一轮不再限制事例。三分类的 SPD 一位判别仍使用全平面总沉积。

五档共用阈值时，M3 单独筛选后接 SPD 的三类平均效率为 80.23%。加入九格 PS 下限后为 83.47%。全平面 PS 单下限为 24.534 MeV，接受 3,763 个光子、4,934 个电子和 811 个正 π 介子，每类分母为 5,000。正式方案使用 C13+C35，三类平均效率为 86.98%。

## 四种电磁筛选与 PS 范围比较

运行 `python analysis/reco/pid_comparison.py "$out"` 生成 four.pdf。前四页依次展示 PSmin、M3、M3+PS3min 和 C13+C35 的五档合并检验分布，后五页逐档使用同一组训练阈值。PS 的直方图在 1 MeV 以上按对数分箱，纵轴为每箱事例占比。

PS5min 取同一最大格周围 5×5 的 PS 沉积下限。PSmin、PS3min、PS5min 逐一与形状量联合训练。method 中的变量顺序也是每轮更新顺序。对两个能量比再试先更新 PS 的顺序。五档合并训练时，先更新形状的解放开 PS 下限。先更新九格 PS 得到 5.812 MeV 下限，电磁接受率 92.35%，正 π 拒绝率 98.38%，三类平均效率 85.60%。两个次序说明逐项扫描会得到不同的局部解。
