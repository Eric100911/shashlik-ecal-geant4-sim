# Geant4 远程可视化排查

记录日期：2026-12-12。命令在 nd-29 上执行；Mac 端现象来自研究者提供的信息。

## Executive Summary

当前 Agent 的 X11 转发不可用，沙箱外仍无法连接；研究者随后在新 SSH 会话中确认 `xdpyinfo` 成功。已有证据指向 XQuartz 的 indirect GLX 服务端路径值得优先调查，但尚不能确定唯一根因，也不能排除远端运行时库影响。用户先前报告本地 direct GL 正常、indirect 失败，且服务端出现 surface 错误；这些是相关现象，尚未证明因果关系。研究者在新 SSH 会话中使用 TSG_X11_ZB 打开 Viewer-0，并确认几何、径迹和交互操作正常。已验证无 DISPLAY 的 ToolsSG 离屏渲染和 ROOT batch 输出；推荐远程交互使用 TSG_X11_ZB。

## 环境与证据

- `hostname -f`：`nd-29.hepthu.com`；`uname -a`：5.14.0-611.42.1.el9_7.x86_64；AlmaLinux 9.7。hepthu-el9 与此节点的登录/调度关系未能确认，不能将继承的 SSH_CONNECTION 当成本进程直接 SSH 会话的证明；ProxyJump、ControlMaster 和 tmux 关系未知。
- Agent 环境 `DISPLAY=localhost:14.0`，`XAUTHORITY` 未设置，默认 `~/.Xauthority` 存在且权限 600；未读取或输出认证内容。`timeout 5 xdpyinfo` 返回 unable to open display。沙箱内 `ss -ltn` 因 netlink 权限失败；授权沙箱外执行 `timeout 8 xdpyinfo` 同样失败，`ss -ltn | rg ':6014\b'` 无匹配。不能断言失效原因。新会话研究者执行 `xdpyinfo >/dev/null && echo X11_OK` 返回 `X11_OK`。
- `git status --short` 返回 not a git repository：该环境 `.git` 是空的只读挂载，无法判断已有未提交更改。未更改代码和已有宏。
- `rpm -qa | rg -i 'mesa|libglvnd'`：Mesa 25.2.7-4.el9.alma.1、libglvnd 1.3.4-1.el9；`ldd /usr/bin/glxinfo` 显示 libX11、libGL、libGLX、libGLdispatch 来自 /lib64；这不覆盖 dlopen 和传递依赖。
- `build/CMakeCache.txt` 的 C++ 编译器及 Geant4_DIR 指向 LCG_110a gcc13；`geant4-config --version` 为 11.4.2，prefix 为 `/cvmfs/sft.cern.ch/lcg/releases/Geant4/11.4.2-3e5c4/x86_64-el9-gcc13-opt`。`readelf` 检查 main.cc.o 和 G4 库证实 GCC 13.1.0，程序 DT_RPATH 指向 gcc13 view。gcc14 view 存在，但加载后已有程序仍从 RPATH 载入 gcc13 Geant4，同时载入 gcc14 libstdc++；推荐使用与构建匹配的 gcc13 setup。未重编译。未加载该环境时 `ldd build/calo_demo` 报系统 libstdc++ 缺少 GLIBCXX_3.4.31；加载 gcc13 setup 后动态链接成功。
- `geant4-config --features`：Qt no，Motif yes，OpenGL X11 yes，RayTracer X11 yes。`G4VisExecutive::Initialize()` 后以 batch macro 执行 `/vis/list`，实际注册：ASCIITree、DAWNFILE、RayTracer、VRML2FILE、gMocrenFile、TOOLSSG_OFFSCREEN、OpenGL Immediate/Stored Xm 和 X、RayTracerX、TOOLSSG X11 GLES/ZB、TOOLSSG XT GLES/ZB。注册不代表窗口可用。
- `main.cc` 无参数时创建 UI 并执行 `vis.mac`；有参数时执行指定 batch macro。`vis.mac` 的 `/vis/open` 使用 Geant4 默认选择，环境变量 `G4VIS_DEFAULT_DRIVER` 可指定。程序每次初始化 vis manager，不改变物理初始化。

### 本次执行的测试

在临时目录执行，避免覆盖研究者的输出：

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
mkdir -p /tmp/calo-vis-test/output/phase1
printf '/vis/list\n' > /tmp/calo-vis-test/list.mac
cd /tmp/calo-vis-test
env -u DISPLAY /home/storage29/users/chiwang/geant4-project-calo-reco/build/calo_demo list.mac
env -u DISPLAY /home/storage29/users/chiwang/geant4-project-calo-reco/build/calo_demo /home/storage29/users/chiwang/geant4-project-calo-reco/macros/vis_offscreen.mac
```

两次退出码均为 0。生成 1200×900 PNG：`/tmp/calo-vis-test/output/phase1/geometry_3d.png`、`geometry_transverse.png`、`geometry_longitudinal.png`、`transport_electron.png`、`transport_boundary.png`；电子及边界事例各生成 ROOT。实际打开横截面和电子图，分别可见 6×6 阵列以及多条不同颜色的径迹；三维和纵向文件已确认 PNG 格式和非零大小，未逐张核对几何正确性。输出位于临时目录，可能被系统清理。

另以 `/run/initialize`、`/analysis/setFileName output/phase1/batch_test`、`/run/beamOn 1` 构造临时 macro，`env -u DISPLAY .../build/calo_demo batch.mac` 返回 0，生成 33813 字节 ROOT 文件。未做 ROOT 内容及物理结果的详细回归。使用当前不可用 DISPLAY 执行 `/run/initialize`、`/vis/open TSG_X11_ZB`、`/vis/drawVolume`、`/vis/viewer/flush` 返回 1，日志为 `can't open display`、`base_session::is_valid() failed`；这不能判断 ZB 在有效 X11 上的功能。

| 条件 | X11 | GLX context | 动态库 | 状态 |
|---|---|---|---|---|
| Agent 完整环境 | 失败 | 无法测试 | glxinfo 直接依赖系统库 | 无法判断 GLX |
| 清理 LCG | 当前显示不可用 | 未测 | 运行时未追踪 | 待新会话 |
| Mesa vendor | 当前显示不可用 | 未测 | 未追踪 | 待新会话 |
| indirect | 当前显示不可用 | 未测 | 未追踪 | 待新会话 |

## 原因分析

SSH 负责传递认证后的 X11 协议；远端 Mesa/GLVND 作为客户端，indirect GLX 命令由 Mac 的 XQuartz GLX 服务端处理。Mac 本地 direct 渲染成功并不证明服务端 indirect 工作。`LIBGL_ALWAYS_SOFTWARE=1` 在远端设置不能替换 Mac 服务端 provider。日志中的 `Core OpenGL GL provider` 表示服务端初始化了该 GLX provider，不足以证明它成功创建或绑定 context，也不能等同于本地客户端的 llvmpipe。

[XQuartz 2.8.7 release notes](https://www.xquartz.org/releases/XQuartz-2.8.7.html) 说明客户端支持 AppleGL、llvmpipe、softpipe、indirect 路径；macOS 26.0–26.5 默认 llvmpipe 是对系统问题的绕过，并记录了 surface 位置修复。相关变量作用于启动它们的进程，不应假定可切换已经启动的 XQuartz 服务端 provider。[上游问题 #446](https://github.com/XQuartz/XQuartz/issues/446) 报告 Tahoe 的 OpenGL 问题，维护者称系统问题在 macOS 26.6 修复；不能据此证明本例 indirect 故障已修复。[问题 #370](https://github.com/XQuartz/XQuartz/issues/370) 报告 RHEL 9 与旧版 XQuartz 的类似 GLX 错误，但不能证明相同根因。`xp_configure_surface`/`DRICreateSurface` 与 context 失败可能相关，缺少对应时间和调用栈，不能证明。Mesa 25.2.7 具体协议兼容性、服务端软件 provider 可否配置以及补丁是否修复此例均待验证。

## 新会话后续测试

研究者已在新会话验证基本 X11、窗口、几何、径迹和交互操作。交互式方案：

```bash
cd ~/geant4-project-calo-reco
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
G4VIS_DEFAULT_DRIVER=TSG_X11_ZB ./build/calo_demo
# 在 Geant4 提示符执行 /run/beamOn 1，并测试旋转和缩放
```

在同一新会话先做下列对照；不要复制旧 DISPLAY 或输出认证文件。先确认 xdpyinfo 成功才解释 GLX 结果：

```bash
xdpyinfo >/dev/null && echo X11_OK
/usr/bin/glxinfo -B
env -u LD_LIBRARY_PATH -u LD_PRELOAD -u LIBGL_DRIVERS_PATH -u MESA_LOADER_DRIVER_OVERRIDE -u GALLIUM_DRIVER xdpyinfo >/dev/null && echo CLEAN_X11_OK
env -u LD_LIBRARY_PATH -u LD_PRELOAD -u LIBGL_DRIVERS_PATH -u MESA_LOADER_DRIVER_OVERRIDE -u GALLIUM_DRIVER /usr/bin/glxinfo -B
env __GLX_VENDOR_LIBRARY_NAME=mesa /usr/bin/glxinfo -B
env LIBGL_ALWAYS_INDIRECT=1 /usr/bin/glxinfo -B
env -u LD_LIBRARY_PATH -u LD_PRELOAD -u LIBGL_DRIVERS_PATH -u MESA_LOADER_DRIVER_OVERRIDE -u GALLIUM_DRIVER LIBGL_ALWAYS_INDIRECT=1 /usr/bin/glxinfo -B
```

若基础连接正常但 GLX 失败，可在同一会话分别对完整和清理环境执行 `LD_DEBUG=libs LIBGL_DEBUG=verbose /usr/bin/glxinfo -B 2> /tmp/glx-libs.log`，检查 libGLX_mesa、DRI、LLVM、libstdc++ 和 libgcc_s 的实际加载路径；日志可能含本地路径，分享前检查。该追踪尚未执行。

Mac 端可在 XQuartz 终端比较 `/opt/X11/bin/glxinfo -B` 与 `LIBGL_ALWAYS_INDIRECT=1 /opt/X11/bin/glxinfo -B`，记录结果和对应 XQuartz 日志时间；这些仅改变客户端进程。核实 XQuartz 精确版本及 macOS 版本，并考虑维护者报告的 macOS 26.6 修复，升级系统属于研究者自行决定的变更，尚未验证为本例修复。

## 仓库更改

仅新增本报告；未更改几何、物理、source、scoring、ROOT 输出或已有宏。已有 `macros/vis_offscreen.mac` 与 `macros/vis_scene.mac` 提供验证过的离屏方式；OGLSX 原路径保留。

## 在没有 LCG 的机器上运行

不要求必须使用 LCG 或从源码编译 Geant4；目标机器可以使用兼容的预编译 Geant4 安装，但需要匹配的平台、编译器运行库、所需可视化驱动和物理数据集。现有 `build/calo_demo` 的 ELF RPATH 和 CMake 缓存指向本机 CVMFS 路径，物理数据也在 `/cvmfs/geant4.cern.ch/share/data`，因此不要把当前 build 目录视作可移植安装。通常应在新机器加载其 Geant4 环境后用新的构建目录重新配置并编译本项目，检查 `Geant4Config.cmake`、数据集和驱动；目标环境尚未实测。Geant4 的 [安装指南](https://geant4.web.cern.ch/documentation/dev/ig_html/InstallationGuide/) 介绍预编译包和源码构建两种方式。
