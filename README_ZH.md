# ZeroSeam-PostProcess

**适用于 Bambu Studio 与 OrcaSlicer 的双墙等体积耦合无 Z 缝 G-code 后处理工具**

[English](README.md) | [简体中文](README_ZH.md)

**ZeroSeam-PostProcess** 是一款零第三方依赖的纯 Python 后处理工具，支持 **Bambu Studio** 与 **OrcaSlicer**（兼容 Bambu Lab、Klipper/Voron、Marlin 等使用 `; CHANGE_LAYER` 标记的配置）：**在不改动原切片填充、支撑、桥接及官方运动学参数的前提下，仅通过双墙等体积耦合大幅消除外表面 Z 缝。**

*（暂不支持 PrusaSlicer 的 `;LAYER_CHANGE` 语法——误传入时会自动原样跳过、不会报错崩溃，后续版本计划适配。）*

区别于传统在外壁直接启停/回抽（产生拉链状 Z 缝）或斜接缝（Scarf Seam 依赖 Z 轴升降斜切），本工具将每一组拓扑配对的闭合 `Inner wall`（内墙）与 `Outer wall`（外墙）重构为一条连续的 **C2 五次平滑跨壁耦合路径**，在换道窗口内逐微步严格满足体积质量守恒。

## 实测效果对比（Ø20×20 mm 测试圆柱）

测试条件：**Bambu Lab P2S** + **黄色 PLA Matte（哑光 PLA）**，0.4 mm 喷嘴，0.20 mm 层高，完全相同的切片参数，仅对比是否挂载 `zeroseam.py`：

| 原生切片 Z 缝（处理前） | ZeroSeam 后处理（处理后） |
| :---: | :---: |
| ![原生切片接缝](docs/images/seam_before.jpg) | ![ZeroSeam 处理后效果](docs/images/seam_after.jpg) |
| 明显拉链状竖缝、顶部起包与细微拉丝 | 层纹连续闭合，无凸起无拉丝，仅侧光下有极淡过渡带 |

## ⚠️ 安全与免责声明（打印前必读）

> **请在使用前仔细阅读：**
> 本项目为**实验性 G-code 后处理工具**，按**“现状”（AS IS）**开源提供，不附带任何明示或暗示的担保（详见 [LICENSE](LICENSE)）。
>
> 1. **务必先在切片预览中检查**：将后处理生成的 `.gcode` 或 `.gcode.3mf` 在 Bambu Studio / OrcaSlicer 中预览，确认空驶、层高、墙体路径均正常后再上机打印。
> 2. **首次测试请全程盯守**：在新机型、新喷嘴或新耗材上首次运行时，请在前几层保持人工观察，随时准备暂停或急停。
> 3. **内置门禁不等于绝对免风险**：尽管工具内置了多重安全门禁（校验零 Z 轴下坠、回抽严格守恒、自动原样跳过不支持格式 / `M82` 绝对挤出 / 禁用回抽的文件、对含 AMS 换料/`M600`/`G91`/`G10` 的楼层整层直通），任何对 G-code 的二次改写都仍存在打印失败、堵头或机械碰撞的潜在风险。
> 4. **责任自负**：运行本工具或打印其生成的 G-code，即视为您已充分知晓上述风险并自行承担验证责任。作者及贡献者不对因使用本工具导致的任何设备损坏、喷嘴/热床刮擦、耗材损耗或其他直接/间接损失承担责任。

## 核心原理与特性

| 对比维度 | 原生 Z 缝 | 斜接缝（Scarf Seam） | **ZeroSeam-PostProcess** |
| :--- | :---: | :---: | :---: |
| 外壁直接启停 / 回抽 | 是（明显竖缝） | 减轻 | **否**（落刀与延迟负压擦嘴均藏于内墙实体内唇） |
| 是否需要 Z 轴升降斜切 | 否 | 是（可能留下斜痕） | **否**（默认全程平面恒 Z，不改真实层数） |
| 重叠区挤出体积守恒 | — | 近似 | **逐微步精确雅可比守恒**（`de_A + de_C + de_D === ds_in * e_in + dsig * e_out`） |
| 保留原生填充 / 支撑 / 桥接 | 是 | 是 | **是**（非配对路径 100% 原样直通，保留原速度/加速度/风扇） |
| 适用几何范围 | 任意 | 任意 | **任意闭合二维轮廓与内孔**（窗口 `6.5→5.0→3.6→2.6→1.6 mm` 自适应，急弯自动回退） |

- **免依赖 / 直接支持 `.gcode.3mf`**：纯 Python 3.9+ 标准库，或在 [GitHub Releases](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/releases) 直接下载单文件可执行程序；命令行可直接处理裸 `.gcode` 与已切片的 `.gcode.3mf`（自动更新每盘大写 MD5 并保持 `slice_info.config` 顺序合法）。
- **幂等安全标记**：处理后的 G-code 头部自动写入 `; ZEROSEAM_APPLIED`，重复执行不会二次改写。

## 2 分钟快速上手

### 第一步：切片前提设置（4 项）
在 **Bambu Studio** 或 **OrcaSlicer** 中确认：
1. **墙层数（Wall loops）**：`>= 2`（丝绸 PLA 建议 3 层壁，可减少内部稀疏填充透壁微点）。
2. **相对挤出（`M83`）**：开启（默认已开启）。
3. **关闭原生斜接缝（Scarf Seam）及环上擦拭（Wipe on loops）**，避免与本工具耦合窗口叠加冲突。
4. **打印顺序**：保持默认的 `先内后外（Inner/Outer）`。

### 第二步：在切片软件挂载（`工艺` → `其他` → `后处理脚本`）

#### 方式 A：直接下载单文件程序（无需安装 Python，推荐）
前往 [GitHub Releases](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/releases) 下载对应平台文件：
- **Windows (x64)**：`zeroseam-windows-x64.exe`，填入：
  ```bat
  "C:\你的路径\zeroseam-windows-x64.exe"
  ```
- **macOS (Apple Silicon `arm64`)**：`zeroseam-macos-arm64`（*Intel Mac 请用下方方式 B*）。首次使用需在终端解除未签名拦截并赋权一次：
  ```bash
  chmod +x "/你的路径/zeroseam-macos-arm64"
  xattr -d com.apple.quarantine "/你的路径/zeroseam-macos-arm64"
  ```
  然后在「后处理脚本」填入 `"/你的路径/zeroseam-macos-arm64"`。
- **Linux (x64)**：`chmod +x /你的路径/zeroseam-linux-x64`，再填入 `"/你的路径/zeroseam-linux-x64"`。

#### 方式 B：源码运行（Python 3.9+）
下载或克隆本仓库（保持 `zeroseam.py` 与 `gcode_core.py` 位于同一目录）。**请务必填入 Python 解释器的完整绝对路径**，因为图形界面启动的切片软件常常读取不到 Homebrew 或用户环境变量 `PATH`：
- **macOS / Linux**：先在终端执行 `which python3` 获取路径，再填入，例如：
  ```bash
  "/opt/homebrew/bin/python3" "/你的路径/ZeroSeam-PostProcess/zeroseam.py"
  ```
- **Windows**：先在命令提示符执行 `where python` 获取路径（避开 `WindowsApps\python.exe` 微软商店空壳），再填入，例如：
  ```bat
  "C:\Users\你的用户名\AppData\Local\Programs\Python\Python312\python.exe" "C:\你的路径\ZeroSeam-PostProcess\zeroseam.py"
  ```

### 第三步：10 秒确认是否生效
点击 **切片单盘** 后：
1. 在右侧预览面板勾选 **「缝」**，所有闭合双墙及以上的外墙竖向白点应消失（若开启了「仅顶面单壁」，最顶 1 层无内壁会正常保留 1 个原生接缝）。
2. 或导出 `.gcode`，在文件头部搜索 `; ZEROSEAM_APPLIED`。

> **提示**：Bambu Studio 的 **命令行模式（CLI `--slice`）** 不支持执行 `post_process` 脚本；请在 **GUI 界面** 中切片，或先普通导出再使用下方独立命令行处理。

### 第四步：命令行单独测试（支持 `.gcode` 与已切片 `.gcode.3mf`）
不覆盖原文件，自动创建缺失的输出目录并打印 JSON 审计报告：
```bash
python3 zeroseam.py input.gcode -o output/input_zeroseam.gcode --audit
python3 zeroseam.py model.gcode.3mf -o output/model_zeroseam.gcode.3mf --audit
```
*（若传入未切片的纯模型 `.3mf` 工程文件，程序会给出清晰英文提示并以退出码 `2` 退出，不会崩溃乱码。）*

## 🧪 诚邀社区实测：测试圆柱挑战！

目前已在 **Bambu Lab P2S + PLA Matte** 上完成实测，欢迎提交更多机型、喷嘴与耗材的实拍报告！

1. 下载仓库自带基准模型：[`examples/test_cylinder_20x20.stl`](examples/test_cylinder_20x20.stl)（Ø20×20 mm，视配置约 10–18 分钟、约 3 g 耗材）。
2. 用平时配置（对齐接缝）先打一个**对照组**。
3. 挂载 ZeroSeam，保持**同一卷耗材与完全相同参数**打一个**实验组**。
4. 侧光并排拍照，点击 **[提交实测报告（Test Report）](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml)**！

### 社区机型与耗材实测矩阵

| 打印机 / 固件 | 切片软件 | 耗材 | 喷嘴 | 当前状态 | 备注 / 贡献者 |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Bambu Lab P2S** | Bambu Studio | PLA Matte | 0.4 mm | ✅ 已验证 | 作者实测（双墙层 `0` 预览白缝，默认 `6.5 mm` 缓角） |
| **Bambu Lab X1C / P1S / P1P** | Bambu Studio / OrcaSlicer | PLA / 丝绸 PLA / PETG / ABS | 0.4 mm | 🧪 招募实测 | [点此提交报告](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |
| **Bambu Lab A1 / A1 Mini** | Bambu Studio / OrcaSlicer | PLA / 哑光 PLA | 0.4 mm | 🧪 招募实测 | [点此提交报告](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |
| **Voron / Klipper / 开源机型** | OrcaSlicer | ABS / ASA / PLA | 0.4 / 0.6 mm | 🧪 招募实测 | 已兼容 `PRINT_END` / `END_PRINT` 与 `bed_shape` — [点此提交报告](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |
| **Prusa MK4 / CORE One** | PrusaSlicer | — | — | 🗓️ 计划支持 | 当前自动原样跳过（也可先通过 OrcaSlicer 试用） |
| **多孔 / 锐角 / 复杂有机曲面** | Bambu Studio / OrcaSlicer | 任意 | 任意 | 🧪 招募实测 | [点此提交报告](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |

## 常用微调参数

默认参数（`--kiss-len 6.50 --seam-flush 0.0 --seam-boost 0.0`）已在 P2S 实测为最平整基线，绝大多数耗材开箱即用：

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `-o, --output <路径>` | *(原地覆盖)* | 输出到指定路径，不修改原文件（自动创建父目录） |
| `--audit` | 关闭 | 打印 JSON 格式的耦合统计与安全门禁审计结果 |
| `--version` | — | 打印版本号并退出 |
| `--kiss-len <mm>` | `6.50` | 平滑区优选双墙耦合窗口长度（遇急弯自动按 `6.5→5.0→3.6→2.6→1.6 mm` 回退） |
| `--seam-flush <mm>` | `0.0` | 剥离缝心法向微移（`-0.12` ~ `+0.12` mm；负值建议用等号写法，如 `--seam-flush=-0.015`） |
| `--seam-boost <比例>` | `0.0` | 剥离缝心平滑流量微调（`-0.15` ~ `+0.20`） |
| `--hole-flush-scale <系数>` | `0.5` | 内孔/通孔壁的法向微移缩放系数（`0.0` 表示内孔不外移以保公差） |
| `--flush-schedule <表>` | 关闭 | 按 Z 高度分段校准表 `z_max:flush_mm:boost,...`（例：`--flush-schedule=6.7:0:0,13.3:0.015:0.02,999:0.03:0.04`） |
| `--dither <mm>` | `0.0` | 周向黄金角亚毫米微摆振幅（`0.0` ~ `0.35` mm） |
| `--micro-saddle` | 关闭 | 开启 32 μm 微鞍槽 Z 下沉（默认关闭以保持恒 Z） |
| `--isolate-interior` | 关闭 | 实验选项：将稀疏填充略微离壁并在深腔起刀 |
| `--keep-aux-fan` | 关闭 | 在 Bambu P2S + PLA Silk 上保留原 `M106 P2/P10` 辅扇转速不做置零 |

## 运行本地自检测试

```bash
python3 tests/test_smoke.py
```

## 支持与打赏

如果这个小工具让你的打印件更漂亮、省去了打磨接缝的时间，欢迎点个 **Star ⭐** 并提交 [实测报告](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml)，让更多 3D 打印玩家看到并一起参与测试！

如果想请作者喝杯咖啡（或赞助一卷测试耗材），欢迎使用支付宝扫码打赏：

<p align="center">
  <img src="docs/images/alipay_qr.jpg" alt="支付宝打赏码" width="240" />
</p>

## 开源协议

本项目基于 **MIT 协议** 开源，详见 [LICENSE](LICENSE)。
