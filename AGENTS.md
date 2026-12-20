# 运行 Python 分析

Coding agent 的沙箱可能禁止 `asyncio` 用于跨线程唤醒的本地 socket 操作。运行使用 uproot `FSSpecSource` 或其他依赖 `asyncio` 跨线程唤醒的命令时，建议通过运行工具申请提权，在沙箱外执行。PID 入口 `analysis/reco/v02_pid.py` 使用这种读取方式。
