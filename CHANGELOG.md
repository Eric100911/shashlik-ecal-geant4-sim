# 更新日志

## 当前流水线

- 生产、重建和绘图入口使用通用文件名。新 ROOT 分片按日期、材料和束流命名，重建仍接受已有的 v02 清单和 ROOT 文件。
- v01 的光子能量、位置刻度和密度扫描可从归档 tag `v2.1` 复现。命令和原材料配置见该 tag 的 README 与配置指南。

```bash
git worktree add --detach ../calo-archive v2.1
```
