---
name: test-control-calc
description: "测试测量与控制计算 Skill（纯公式、零第三方依赖，2 个子命令，输出稳定 JSON 契约供伯德图与阶跃响应小组件消费）：采集系统参数核算（最低采样率与保护系数、Butterworth 抗混叠滤波截止/阶数、ADC 最小位数与量化误差/ENOB、多传感器误差 RSS 与最坏情况合成、风险提示）和控制系统频域分析（传递函数分子/分母系数或 FOPDT/积分+惯性模型，Bode 幅相采样数组、增益裕度/相位裕度/穿越频率/延迟裕度/−3dB 带宽、闭环阶跃响应、Ziegler–Nichols 与 IMC 的 PID 初值、不稳定/非最小相位/零极点等边界提示）。当用户说“算最低采样率/保护系数”“抗混叠滤波要几阶/截止频率多少”“ADC 要几位/量化误差/ENOB”“多传感器误差合成 RSS 最坏情况”“画伯德图/算增益裕度相位裕度/穿越频率/带宽/延迟裕度”“给 PID 初值/Ziegler–Nichols/IMC 整定”“分析这个传递函数的频域特性/阶跃响应”等，或给出 f_max、量程精度、ADC 位数、传递函数分子分母/PID 整定要求时使用。非触发边界：不做实际电路/滤波器硬件与 ADC 器件选型定案，不做多变量/非线性/离散域/时变/采样数据系统分析，不替代标准试验、器件手册参数、闭环仿真与安全评审，不做控制代码生成或参数整定最终确认，也不处理与测试测量或经典控制计算无关的泛化问答；参数不足时列出缺项而非编造数值。"
---

# 测试测量与控制计算（test-control-calc）

## 目标

把测试测量与控制系统分析中的常用公式变成**可重复、可溯源、纯公式**的命令行计算，零第三方依赖（仅 Python 3 标准库）：

1. **采集系统参数核算**（`acquisition-plan`）：采样率/保护系数、抗混叠滤波截止与阶数、ADC 最小位数与量化误差/ENOB、多传感器误差 RSS 与最坏情况合成、风险提示；
2. **控制系统频域分析**（`control-frequency`）：Bode 幅相采样数组、增益/相位裕度、穿越频率、延迟裕度、−3 dB 带宽、闭环阶跃响应、Ziegler–Nichols 与 IMC 的 PID 初值，以及不稳定/非最小相位/零极点等边界提示。

**硬性原则：所有数值只能来自脚本输出，不得在回答中编造或改写脚本没有输出的数字；参数不足时先运行脚本获取中文报错/缺项，把缺项告诉用户，不自行补参数。所有结果都是简化解析模型/经典教材公式估算，必须向用户转述假设、警告、未评估项与免责声明。**

## 何时使用 / 非触发边界

使用场景：

- 采集系统：最低采样率（奈奎斯特 × 保护系数，保护系数可配）、抗混叠 Butterworth 滤波截止频率与阶数、给定截止/阶数时校核混叠与带内衰减、ADC 位数（按 SNR、量化误差或直接给位数）、量化最大/RMS 误差、理想 SNR/ENOB、多传感器合成误差（RSS 与最坏情况）与风险提示；
- 控制系统：由传递函数分子/分母系数（或 FOPDT `K/τ/θ`、积分+惯性 `K/lags`）计算频率响应、Bode 采样数组、增益裕度、相位裕度、穿越频率、延迟裕度、闭环 −3 dB 带宽、闭环阶跃响应、稳定性与结构提示（RHP 零极点、虚轴极点、积分环节、近似对消、纯延时）；
- PID 初值：Ziegler–Nichols（闭环极限增益法；FOPDT 且有纯滞后时另给开环反应曲线法）与 IMC（仅 FOPDT），支持 PI/PID 类型、带单位与适用条件；
- 触发词示例：算采样率、抗混叠滤波、ADC 位数、量化误差、ENOB、误差合成 RSS、伯德图、增益裕度、相位裕度、穿越频率、延迟裕度、带宽、阶跃响应、PID 初值、Ziegler–Nichols、ZN、IMC。

不要用于：

- 实际电路/滤波器硬件设计与 ADC 器件选型定案、传感器选型询价；
- 多变量/非线性/离散域/时变/采样数据系统的严格分析；
- 替代标准试验、器件数据手册参数、实测标定、闭环仿真与安全评审；
- 控制代码生成、PID 参数最终确认（本 Skill 仅给出初值与估算）；
- 与测试测量或经典控制计算无关的泛化问答（此时不应触发本 Skill）。

## 统一入口与通用约定

脚本从自身位置解析，建议在 Skill 根目录执行（Windows 用 `py -3`，其他平台用 `python3`）：

```bash
python3 scripts/test_control_calc.py --help
python3 scripts/test_control_calc.py acquisition-plan --help
python3 scripts/test_control_calc.py control-frequency --help
```

两个子命令都支持通用输出选项：

| 选项 | 说明 |
|---|---|
| `--json` | 把完整结构化 JSON 打印到 stdout（优先于 Markdown） |
| `--out-json PATH` | 把结构化 JSON 写入文件（UTF-8，目录须已存在） |
| `--out-md PATH` | 把中文 Markdown 报告写入文件（UTF-8，目录须已存在） |
| `--quiet` | 不向 stdout 打印 Markdown（不影响文件与 `--json`） |

- **退出码约定**：`0` 成功；`2` 输入参数缺失/非法（中文错误写到 stderr，`参数错误：` 或 `输入错误：` 前缀）；`1` 运行时内部错误。
- 所有结果带单位、输入回显、假设、警告、未评估项与免责声明。
- JSON 契约（含 Bode/阶跃响应字段）见 `references/json_contract.md`；公式、符号表、适用条件与参考书见 `references/formulas.md`。

## 子命令 1：`acquisition-plan`（采集系统参数核算）

```bash
python3 scripts/test_control_calc.py acquisition-plan --f-max 1000 --amp-error-pct 1 \
  --protection-factor 2.56 --adc-bits 12 --sensor-range 10 --signal-amplitude 8 \
  --sensor-accuracy-pct 0.1 --out-json acq.json --out-md acq.md
```

主要参数：

- `--f-max HZ`（必需）：信号最高频率 `f_max`；
- 误差预算：`--amp-error-pct PCT`（允许幅值误差，%）或 `--snr-db DB`（按 `100·10^(−SNR/20)` 换算等效幅值误差），至少给一个；
- 采样：`--protection-factor K`（默认 2.0，须 >1.0，`fs_min = 2·f_max·k`）；`--sampling-rate HZ`（可选，须严格 > `2·f_max`）；
- 抗混叠滤波：`--filter-cutoff HZ`、`--filter-order N`（都可留空 → 自动推荐截止频率与阶数）；`--alias-error-pct PCT`、`--passband-error-pct PCT`（预算分摊，缺省取允许幅值误差）；
- ADC：`--adc-bits N`；或 `--target-snr-db DB` / `--quant-error-pct PCT`（配 `--quant-error-mode max|rms`）推算最小位数；`--adc-sinad-db DB` 算 ENOB；`--adc-range V` 算 LSB 电压；
- 传感器与误差合成：`--sensor-range FS`（满量程幅值上限，±10 V 填 10、0–5 V 填 5）、`--signal-amplitude A`、`--sensor-accuracy-pct PCT`（单只 %FS）、`--sensor-count M`、`--sensor-combine sum|mean`（相加：最坏 ×M、RSS ×√M；平均：最坏 ×1、RSS /√M）、`--channels C`、可重复的 `--error-source NAME=PCT`（附加 %FS 误差源）。

输出分区：`sampling`、`anti_aliasing_filter`、`adc`、`error_budget`（`full_scale_items`、`full_scale_composite`、`signal_relative_items`、`total_composite`）、`recommendations`、`assumptions`、`warnings`、`not_evaluated`。总误差相对信号幅值的换算与预算判定需要同时提供 `--sensor-range` 与 `--signal-amplitude`，否则 `total_composite.available=false` 并列入 `not_evaluated`。

## 子命令 2：`control-frequency`（控制系统频域分析）

```bash
# 一般传递函数（系数按 s 升幂）：G(s)=1/(s(s+1))
python3 scripts/test_control_calc.py control-frequency --num 1 --den 0,1,1 \
  --pid-methods zn,imc --out-json control.json --out-md control.md

# FOPDT 模型：G(s)=2·e^(-s)/(5s+1)
python3 scripts/test_control_calc.py control-frequency --model fopdt \
  --gain 2 --tau 5 --delay 1 --pid-methods zn,imc --pid-type pid

# 积分+惯性模型：G(s)=2/(s(1+0.5s)(1+0.2s))
python3 scripts/test_control_calc.py control-frequency --model integrator-lag \
  --gain 2 --lags 0.5,0.2 --pid-methods zn
```

主要参数：

- 模型：`--model poly`（默认，`--num` 与 `--den`，升幂系数，逗号/空格分隔）；`--model fopdt`（`--gain K --tau τ [--delay θ]`）；`--model integrator-lag`（`--gain K --lags T1,T2,...`）；任意模型可加 `--delay S`（额外纯延时）；
- 频率网格：`--freq-min HZ`、`--freq-max HZ`（缺省自动）、`--points N`（默认 200）、`--spacing log|lin`（默认 log）；
- 阶跃响应：`--step-points N`（默认 101）、`--step-t-end S`（缺省按闭环动态自动估计）；
- PID：`--pid-methods zn,imc`（缺省不输出 PID）、`--pid-type pi|pid`（默认 pid）、`--imc-lambda S`（IMC 期望闭环时间常数 λ，缺省 `max(0.8θ, 0.1τ)`）。

输出顶层包含：`system`（系数、零极点、稳定性、结构标志）、`freq_hz[]`、`magnitude_db[]`、`phase_deg[]`（连续展开相位）、`margins`（`gain_margin_db`、`phase_margin_deg`、`phase_crossover_hz`、`gain_crossover_hz`、`delay_margin_s`、`bandwidth_hz`、穿越列表等）、`step_response{t, y, ...}`、`pid`、`assumptions`、`warnings`、`not_evaluated`。

关键约定：

- 不穿越时：增益裕度为 `null` 且 `gain_margin_infinite=true`（视作 ∞）；无增益穿越时相位裕度/延迟裕度为 `null` 并给原因；
- 存在多个穿越频率（条件稳定/含延时）时，标量裕度取最保守（最小）值，同时给出完整穿越列表（每类最多 20 个）；
- PID 按模型开关：ZN 闭环法需存在 −180° 相位穿越且开环无 RHP 极点；ZN 开环反应曲线法与 IMC 仅对 FOPDT 给出（反应曲线法还要求 θ>0）；不适用时 `available=false` 并给出中文原因；
- 闭环阶跃响应为单位负反馈 `T(s)=G(s)/(1+G(s))` 在单位阶跃输入下的输出；含延时响应为 RK4 数值近似（`approximate=true`）。

## 工作流（按顺序执行）

1. **识别子命令与输入完整性**：判断用户问题属于采集核算还是控制频域分析（或两者）；列出缺失参数（如 `f_max`、误差预算、ADC 规格、`num/den` 或模型参数）。参数不足时直接运行脚本看中文报错或结构化缺项，把缺项原样告诉用户，不编造数值。
2. **运行脚本计算**：按用例选择参数，建议同时 `--out-json` 与 `--out-md` 保存结果；核对退出码为 0 后再读取结果。
3. **转述结果并保留边界**：引用脚本输出的数值（带单位）；说明采用的假设（如理想 Butterworth、理想均匀量化、单位负反馈、并联 PID 形式）、`warnings` 中的边界提示与 `not_evaluated` 未评估项。参数缺失或不可行（如滤波器设计 `feasible=false`、PID 方法 `available=false`）时如实告知原因，不要绕过脚本自行补算。
4. **对接小组件**：后续伯德图/阶跃响应小组件直接消费 `test-control-calc/control-frequency/v1` JSON：以 `freq_hz[]` 为横轴（对数）、`magnitude_db[]` / `phase_deg[]` 为纵轴（跳过 `null`），阶跃用 `step_response.t[]` / `step_response.y[]`；契约见 `references/json_contract.md`，改字段须升 `schema` 版本。
5. **自检**：修改脚本后可运行 `python3 scripts/test_control_calc.py --help` 与两个子命令 `--help` 检查 CLI；在工作副本可运行 `python3 -m unittest discover -s tests`。

## 假设与边界（摘要，详见 references/formulas.md）

- 采集核算：抗混叠滤波器按理想 Butterworth 幅频特性 `|H(f)|=1/sqrt(1+(f/fc)^(2n))`，只考虑最低镜像 `f_img=fs−f_max` 处最坏单频干扰；量化按理想均匀量化（无 INL/DNL/噪声/时钟抖动），假设传感器满量程与 ADC 满量程线性匹配；RSS 假设各误差源独立、同置信水平、无共同系统偏置，最坏情况按各源上界线性相加；`%FS` 按满量程幅值上限解释。
- 控制频域：升幂系数约定；单位负反馈；连续展开相位；增益/相位裕度按经典定义（多穿越保守取值）；延迟裕度 `PM/ω_gc` 为额外可加纯延时；带宽相对闭环直流增益；含延时系统闭环极点/稳定性不做多项式根判定；零极点数值求根与穿越检测为数值方法，存在边界漏检可能（列入未评估项）。
- PID 初值：Ziegler–Nichols 与 IMC 的系数/近似在不同教材中可能存在版本差异，**以教材原式为准**；输出仅为初值，不含限幅、采样、噪声滤波与抗积分饱和设计。
- 本 Skill 不做器件选型定案、控制代码生成或最终整定确认，不替代实测、仿真与安全评审。

## 免责声明

本工具输出为基于经典教材简化公式的工程估算，仅作教学、方案初筛与整定初值参考；不能替代器件数据手册、标准试验、实测标定、闭环仿真与安全评审。所有结果需工程人员复核后使用；数值只能来自脚本输出，不得在回答中编造或改写。
