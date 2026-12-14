# Geant4 11.4.2 编译与运行指南

本项目以 Geant4 **11.4.2** 为环境基准。下面说明如何使用机器上已有的用户自定义 Geant4 安装，分别在加载和不加载 LCG view 的情况下编译项目。两种方式都使用独立的构建目录；切换 Geant4 安装或编译器时，应使用新的构建目录。

## 准备与依赖

- **Geant4 11.4.2**：需要头文件、库、`Geant4Config.cmake`、安装环境脚本和与该版本匹配的物理数据。安装方式可以是预编译包或用户自行编译，不要求通过 LCG 获取。安装脚本通常位于安装前缀的 `bin/geant4.sh`，具体以安装说明为准。
- **C++ 和 CMake**：CMake 3.16 或更新版本；C++ 编译器及其运行库要与自定义 Geant4 的构建兼容，满足该安装的 C++ 标准要求。本项目使用 `std::filesystem`；当前已验证的组合为 GCC 13.1.0、CMake 3.30.6 和 Geant4 11.4.2。其他版本需在目标机器验证。
- **Geant4 安装自身的依赖**：可能包括 CLHEP、Expat、Xerces-C、zlib、X11 等，具体由该 Geant4 的构建选项决定。当前 LCG 构建链接了 CLHEP、Expat、Xerces-C、Motif 和 X11；不能据此认为所有安装都需要相同配置。CMake 或动态链接器报缺失时，应使用与自定义 Geant4 匹配的依赖。
- **可视化**：`TSG_X11_ZB` 需要 Geant4 构建包含该驱动及可用的 X11 显示；`TSG_OFFSCREEN` 需要对应的离屏驱动。驱动取决于 Geant4 的编译选项，稍后用 `/vis/list` 检查。batch 运行无需 X11 显示。
- **ROOT 输出与分析**：模拟通过 Geant4 `G4AnalysisManager` 写 ROOT 格式，不要求单独安装 CERN ROOT 来生成文件。`analysis/inspect_hits.py` 使用 Python、NumPy、Matplotlib、uproot 和 Awkward；这些是分析依赖，不是运行模拟的必要条件。

当前环境的实测版本：Python 3.13.11、NumPy 2.4.4、Matplotlib 3.11.0、uproot 5.7.1、Awkward 2.9.0；这是已观察到的组合，不是最低版本要求。

下面命令均从项目根目录执行。将 `CUSTOM_G4` 和 `CUSTOM_G4_CMAKE` 换成实际路径；后者必须是**包含 `Geant4Config.cmake` 的目录**。可用 `find "$CUSTOM_G4" -name Geant4Config.cmake -print` 查找。CMake 搜索到的自定义安装和环境脚本必须属于同一套 Geant4。

```bash
cd /path/to/geant4-project-calo-reco
export CUSTOM_G4=/path/to/geant4-11.4.2-install
export CUSTOM_G4_CMAKE="$CUSTOM_G4/lib64/cmake/Geant4"  # 按实际位置修改，可能是 lib 而非 lib64
test -f "$CUSTOM_G4_CMAKE/Geant4Config.cmake" || echo '请修正 CUSTOM_G4_CMAKE'
```

`CMakeLists.txt` 当前使用 `find_package(Geant4 11 REQUIRED ui_all vis_all)`：它接受符合条件的 Geant4 11 版本，**不会强制要求 11.4.2**。因此配置前要核对版本，配置后还要核对 CMake 的实际发现结果。

## 方案 A：自定义 Geant4 与 LCG view

适合使用 LCG 提供编译器及其他依赖，但 Geant4 选用另一套用户安装。先开启新的 shell，避免继承其他 Geant4 安装的变量；根据自定义 Geant4 的构建信息选择兼容的 LCG view。下面的 gcc13 view 是当前机器的示例，不代表适合所有自定义 Geant4。

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh
source "$CUSTOM_G4/bin/geant4.sh"
"$CUSTOM_G4/bin/geant4-config" --version
"$CUSTOM_G4/bin/geant4-config" --features
"$CUSTOM_G4/bin/geant4-config" --datasets
cmake --version
g++ --version
```

确认输出版本为 `11.4.2`，并确认数据集路径存在。如果自定义安装使用其他编译器，请改用匹配的工具链。LCG view 也包含 Geant4；通过 `Geant4_DIR` 明确指定自定义安装，并在下文检查实际链接和数据路径。注意个别 `G4…DATA` 变量可能覆盖通用数据路径；有旧设置时按 `geant4-config --datasets` 和目标安装说明核对，不要混用其他版本的数据。

当前 nd-29 的 LCG 环境曾需要额外设置 `EXPAT_ROOT`。仅当目标机器的 CMake 报 Expat 缺失且确认自定义 Geant4 与对应 Expat 兼容时，才应设置为该机器实际安装的前缀；不要照搬另一台机器的 CVMFS 路径。

```bash
cmake -S . -B build-custom-lcg -DGeant4_DIR="$CUSTOM_G4_CMAKE"
cmake --build build-custom-lcg -j 4
```

## 方案 B：自定义 Geant4，不加载 LCG view

在没有 LCG 的机器上，使用干净的新 shell，先按自定义安装的说明加载与其兼容的编译器和第三方依赖，再加载 Geant4。不要加载 `/cvmfs/.../lcg/views/.../setup.sh`。

```bash
# 如本机有编译器模块或用户安装的依赖，在这里按该机器的说明加载
source "$CUSTOM_G4/bin/geant4.sh"
"$CUSTOM_G4/bin/geant4-config" --version
"$CUSTOM_G4/bin/geant4-config" --features
"$CUSTOM_G4/bin/geant4-config" --datasets
cmake --version
g++ --version
cmake -S . -B build-custom-standalone -DGeant4_DIR="$CUSTOM_G4_CMAKE"
cmake --build build-custom-standalone -j 4
```

如使用 Clang 或非默认编译器，首次配置时可附加 `-DCMAKE_CXX_COMPILER=/实际路径/clang++`；它必须与 Geant4 的 ABI 和运行库兼容。目标安装若不提供 `geant4-config`，请从其安装元数据确认版本、构建选项和数据路径；上述检查命令相应调整。

## 检查构建结果和数据

以下 `CALO_BUILD` 选用刚才的一套构建目录，不必两种方式同时运行。

```bash
export CALO_BUILD=build-custom-standalone   # 或 build-custom-lcg
rg '^(Geant4_DIR|CMAKE_CXX_COMPILER):' "$CALO_BUILD/CMakeCache.txt"
```

没有 `rg` 时可用 `grep -E` 执行同样的匹配。检查配置输出中的 `Found Geant4` 是否为自定义路径及 11.4.2，编译器是否符合自定义安装要求。Linux 可检查运行时库：

```bash
ldd "$CALO_BUILD/calo_demo" | grep -E 'G4|CLHEP|stdc\+\+|not found'
```

macOS 可改用 `otool -L "$CALO_BUILD/calo_demo"`。确认没有缺失库且 Geant4 实际路径正确；如有其他动态加载库，还需结合运行时错误进一步检查。配置缓存、二进制 RPATH 和环境变量都可能保留旧路径，故切换安装应使用新的构建目录。

`geant4-config --datasets` 列出此安装需要查找的数据及路径。可检查所有列出的目录是否存在：

```bash
"$CUSTOM_G4/bin/geant4-config" --datasets | while read -r dataset variable path; do
  if [ -d "$path" ]; then printf 'OK %s %s\n' "$dataset" "$path"; else printf 'MISSING %s %s\n' "$dataset" "$path"; fi
done
```

不同物理过程使用的数据集可能不同；请按安装说明准备匹配版本的数据，并确认运行时环境指向它们。当前 Geant4 11.4.2 的数据清单可见 `geant4-config --datasets`，实际路径是 `/cvmfs/geant4.cern.ch/share/data`。

## Batch 运行与结果检查

从项目根目录运行，输出路径相对于当前工作目录：

```bash
env -u DISPLAY "./$CALO_BUILD/calo_demo" macros/run_electron.mac
ls -lh output/phase2/electron_run*.root output/phase2/cell_geometry.csv
```

该 macro 运行 100 个电子事例；已有 ROOT 文件不会被覆盖，后续运行会增加数字后缀。`cell_geometry.csv` 如果已存在且与当前几何不一致，程序会报错并要求更换输出目录。也可运行 `macros/run_gamma.mac`、`run_pion.mac` 或 `run_boundary.mac`。

分析时先确保 Python 环境包含前述四个包，然后将下面的 ROOT 路径替换为**本次实际生成的文件**：

```bash
python3 -c 'import numpy, matplotlib, uproot, awkward; print("analysis dependencies OK")'
python3 analysis/inspect_hits.py output/phase2/electron_run0.root \
  --expect-events 100 --expect-pdgid 11 --expect-energy 1000 \
  --expect-position 20.2 -20.2 -5000 --expect-direction 0 0 1
```

## 可视化

无需打开图形窗口即可列出已注册驱动：

```bash
printf '/vis/list\n' > /tmp/calo-vis-list.mac
env -u DISPLAY "./$CALO_BUILD/calo_demo" /tmp/calo-vis-list.mac
```

驱动出现在列表中表示已注册，还需实际打开窗口或生成图像确认可用。

X11 会话中 `xdpyinfo >/dev/null && echo X11_OK` 成功，且列表包含 `TSG_X11_ZB` 时，可运行：

```bash
G4VIS_DEFAULT_DRIVER=TSG_X11_ZB "./$CALO_BUILD/calo_demo"
```

在 Geant4 提示符输入 `/run/beamOn 1` 查看径迹。nd-29 的 gcc13 LCG Geant4 11.4.2 环境中，研究者已确认窗口、几何、径迹和交互操作正常；其他安装须独立验证。原有 OpenGL 可用 `G4VIS_DEFAULT_DRIVER=OGLSX` 选择，要求环境支持对应 GLX 路径。

若列表包含 `TSG_OFFSCREEN`，可在无显示环境下生成 PNG：

```bash
mkdir -p output/phase2
env -u DISPLAY "./$CALO_BUILD/calo_demo" macros/vis_offscreen.mac
ls -lh output/phase2/geometry_*.png output/phase2/transport_*.png
```

宏使用固定 PNG 文件名，重复运行可能覆盖已有图片。该宏还运行两个事例并生成 ROOT 输出。nd-29 的 LCG 安装已实际生成图像；其他安装需要验证。

## 当前环境验证与参考

Phase 1 在 nd-29 实测通过 gcc13 LCG view、指定该 view 的 `Geant4_DIR`，在独立 `/tmp/calo-portability-build` 完成 CMake 配置和构建；在无 DISPLAY 环境运行 `run_electron.mac` 退出码为 0，生成 ROOT 文件，分析脚本验证了其中 100 个事例和 6×6 单元。它验证了命令流程，但不等同于验证另一套自定义安装或不使用 LCG 的机器。完整的远程显示诊断见 [visualization-troubleshooting.md](visualization-troubleshooting.md)。

Geant4 官方文档：[安装指南](https://geant4.web.cern.ch/documentation/dev/ig_html/InstallationGuide/)、[安装后环境与数据](https://geant4.web.cern.ch/documentation/dev/ig_html/InstallationGuide/postinstall.html)。
