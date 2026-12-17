# test-control-calc（测试测量与控制计算）

纯公式、零第三方依赖（仅 Python 3 标准库）的测试测量与经典控制计算 Skill：一个技能包包含两个子命令，输出带单位、输入回显、假设、警告与未评估项的 Markdown / JSON；其中控制频域 JSON 为稳定契约，供后续「伯德图与阶跃响应」小组件直接消费。

## 能力概览

| 子命令 | 解决什么问题 | 主要输出 |
|---|---|---|
| `acquisition-plan` | 采集系统参数核算：信号最高频率、允许幅值误差/信噪比、传感器量程精度、ADC 位数等 → 最低采样率、抗混叠滤波截止/阶数、ADC 最小位数/量化误差/ENOB、多传感器合成误差（RSS 与最坏情况）与风险提示 | `sampling`、`anti_aliasing_filter`、`adc`、`error_budget`、`recommendations`、`assumptions`、`warnings`、`not_evaluated` |
| `control-frequency` | 控制系统频域分析：传递函数分子/分母系数（或 FOPDT / 积分+惯性模型）→ Bode 幅相采样数组、增益裕度、相位裕度、穿越频率、延迟裕度、−3 dB 带宽、闭环阶跃响应、ZN/IMC 的 PID 初值，以及不稳定/非最小相位/零极点/延时等边界提示 | `system`、`freq_hz[]`、`magnitude_db[]`、`phase_deg[]`、`margins`、`step_response{t, y}`、`pid`、`assumptions`、`warnings`、`not_evaluated` |

## 目录结构

```
test-control-calc/
├── SKILL.md                      # Skill 入口（frontmatter 仅 name + 单行 description，含触发/非触发边界与工作流）
├── README.md                     # 本文件
├── STATUS.md                     # 目标 / 当前状态 / 验证结果 / 待用户事项
├── LICENSE                       # MIT
├── .gitignore
├── .wsproject                    # 工作区收尾工具登记（keep_in_root: SKILL.md）
├── scripts/
│   └── test_control_calc.py      # 统一 CLI（纯标准库，2 个子命令）
├── references/
│   ├── formulas.md               # 公式、符号表、适用条件、简化假设、参考书
│   └── json_contract.md          # Bode / 阶跃响应 / 采集核算 JSON 契约
├── tests/
│   └── test_tcc_skill.py         # 标准库 unittest（手算校核、边界、非法输入、JSON 结构/文件/退出码）
├── output/                       # 公开样例输出与云端发布回执
└── _scratch/                     # 一次性脚本与中间产物（不随仓库/上云包发布）
```

## 运行环境

- Python 3.8+（实测 Python 3.14），仅使用标准库：`argparse`、`cmath`、`json`、`math`、`os`、`re`、`sys`、`datetime`、`typing`，**不依赖 numpy/scipy**。
- Windows 下把示例中的 `python3` 换成 `py -3`。

```bash
py -3 scripts/test_control_calc.py --help
py -3 scripts/test_control_calc.py acquisition-plan --help
py -3 scripts/test_control_calc.py control-frequency --help
```

## 子命令 1：`acquisition-plan`

```bash
py -3 scripts/test_control_calc.py acquisition-plan \
  --f-max 1000 --amp-error-pct 1 --protection-factor 2.56 \
  --adc-bits 12 --sensor-range 10 --signal-amplitude 8 --sensor-accuracy-pct 0.1 \
  --out-json output/example_acquisition_plan.json --out-md output/example_acquisition_plan.md
```

- 误差预算：`--amp-error-pct`（允许幅值误差 %）或 `--snr-db`（按 `100·10^(−SNR/20)` 换算）至少给一个。
- 采样率：`fs_min = 2·f_max·k`（`k = --protection-factor` 可配，须 >1.0）；`--sampling-rate` 可选，须严格大于 `2·f_max`。
- 抗混叠滤波：不指定 `--filter-cutoff` / `--filter-order` 时按经典 Butterworth 阶数公式自动推荐截止频率与阶数；给定其一时给出对应约束；两者都给时校核实际混叠误差与带内衰减。`--alias-error-pct` / `--passband-error-pct` 可单独分摊预算。
- ADC：`--adc-bits` 直接指定；或用 `--target-snr-db` / `--quant-error-pct`（配 `--quant-error-mode max|rms`）推算最小位数；`--adc-sinad-db` 计算 ENOB；`--adc-range` 给 LSB 电压。
- 多传感器合成误差：`--sensor-accuracy-pct`（单只 %FS）+ `--sensor-count` + `--sensor-combine sum|mean`；可重复 `--error-source NAME=PCT` 加附加误差源。满量程项用 RSS 与最坏情况合成；提供 `--sensor-range` 与 `--signal-amplitude` 后可折算为相对信号幅值误差并与允许幅值误差预算比较。
- 风险提示：保护系数偏低（FFT/波形建议）、滤波器阶数过高、截止频率 ≥ 镜像频率、**截止频率等于 `f_max` 时带内恒衰减 29.29%**、带内衰减/混叠超预算、ENOB 低于标称位数、信号削顶或占满量程不足 10%、传感器数大于通道数等。

## 子命令 2：`control-frequency`

```bash
# 一般传递函数（s 升幂系数）：G(s)=1/(s(s+1))
py -3 scripts/test_control_calc.py control-frequency --num 1 --den 0,1,1 \
  --pid-methods zn,imc --out-json output/example_control_frequency.json --out-md output/example_control_frequency.md

# FOPDT：G(s)=2·e^(-s)/(5s+1)，ZN + IMC PID 初值
py -3 scripts/test_control_calc.py control-frequency --model fopdt --gain 2 --tau 5 --delay 1 \
  --pid-methods zn,imc --pid-type pid --imc-lambda 1 \
  --out-json output/example_control_frequency_fopdt_pid.json --out-md output/example_control_frequency_fopdt_pid.md

# 积分+惯性：G(s)=2/(s(1+0.5s)(1+0.2s))
py -3 scripts/test_control_calc.py control-frequency --model integrator-lag --gain 2 --lags 0.5,0.2 \
  --pid-methods zn
```

- 模型：`poly`（`--num --den`，升幂且分子阶数 ≤ 分母阶数）、`fopdt`（`--gain --tau --delay`）、`integrator-lag`（`--gain --lags`）；任意模型可加 `--delay`。
- 频率网格：`--freq-min`、`--freq-max`（缺省自动，覆盖穿越频率）、`--points`（默认 200）、`--spacing log|lin`。
- 输出：`freq_hz[]`、`magnitude_db[]`、`phase_deg[]`（连续展开相位，含延时不会折回）、`margins`（`gain_margin_db`、`gain_margin_linear`、`gain_margin_infinite`、`phase_crossover_hz`、`phase_margin_deg`、`gain_crossover_hz`、`delay_margin_s`、`bandwidth_hz`、`bandwidth_rad_s`、`closed_loop_dc_gain`、穿越列表等）、`step_response{t, y, ...}`、`pid`。
- 数值方法：Durand–Kerner 求根、对数密集网格扫描 + 二分精修穿越点；无延时阶跃响应用精确零阶保持矩阵指数离散化，含延时用 RK4 时域数值积分（`approximate=true`）。
- PID 初值（按模型开关，带单位与适用条件）：
  - `zn.closed_loop`：由相位穿越处极限增益 `Ku` 与周期 `Tu`，PID `Kp=0.6Ku, Ti=0.5Tu, Td=0.125Tu`；PI `Kp=0.45Ku, Ti=Tu/1.2`；
  - `zn.reaction_curve`：仅 FOPDT 且 `θ>0`，PID `Kp=1.2τ/(Kθ), Ti=2θ, Td=0.5θ`；PI `Kp=0.9τ/(Kθ), Ti=3.33θ`；
  - `imc`：仅 FOPDT，PI `Kc=τ/[K(λ+θ)], Ti=τ`；PID `Kc=(τ+θ/2)/[K(λ+θ/2)], Ti=τ+θ/2, Td=τθ/(2τ+θ)`，默认 `λ=max(0.8θ, 0.1τ)`。
- 边界提示：开环右半平面极点（ZN 闭环法不可用）、右半平面零点（非最小相位，IMC 不可用）、虚轴极点、积分环节、近似零极点对消、闭环不稳定/临界、多穿越频率、裕度低于常见工程经验参考、含延时闭环稳定性未判定等。

## 退出码与错误约定

| 退出码 | 含义 |
|---|---|
| `0` | 成功 |
| `2` | 输入参数缺失/非法；中文错误写到 stderr，`参数错误：`（命令行解析）或 `输入错误：`（语义校验）前缀 |
| `1` | 运行时内部错误（stderr `运行时错误：...`） |

## JSON 契约

- 控制频域：`schema = "test-control-calc/control-frequency/v1"`，顶层稳定字段 `freq_hz`、`magnitude_db`、`phase_deg`、`margins`、`step_response{t, y}`、`system`、`pid`、`assumptions`、`warnings`、`not_evaluated`；严格 JSON（无 `NaN`/`Infinity`，无穷/不适用用 `null` + 标志/原因说明）。
- 采集核算：`schema = "test-control-calc/acquisition-plan/v1"`。
- 字段逐项说明、null 语义与小组件消费流程见 [`references/json_contract.md`](references/json_contract.md)；公式与符号表见 [`references/formulas.md`](references/formulas.md)。

## 测试与体检

```bash
# 单元测试（42 个用例）
py -3 -m unittest discover -s tests -v

# Skill 上云前 lint（项目按工作区工具路径执行）
py -3 ../scix-skill-lint/scripts/skill_lint.py .
```

## 边界与免责声明

本工具所有输出为基于经典教材简化公式的工程估算，仅作教学、方案初筛与整定初值参考；不能替代器件数据手册、标准试验、实测标定、闭环仿真与安全评审。公式约定差异（%FS 口径、SNR 定义、Butterworth 阶数公式、ZN/IMC 系数版本等）“以教材原式为准”。所有结果需工程人员复核后使用。

## 发布信息

- GitHub 公开仓库：<https://github.com/shen1950/test-control-calc>（默认分支 `main`）
- 玻尔云端 Skill：名称 `test-control-calc`，skill id `2586`，版本 `1.0.0`（versionId `skillver_R6E44S6MkGGzRNE4b8iMH_AS`），可见性 `public`（先 private 后 public 均成功）；`scixVisible=false`（科学空间展示开关，需在玻尔网页端确认）
- 本机玻尔技能目录：`<用户目录>/.bohrium/skills/test-control-calc/`（SKILL.md / scripts / references，读回 sha256 与仓库一致）
- 云端发布回执：见 [`output/cloud_publish_receipt.md`](output/cloud_publish_receipt.md) 与 [`output/cloud_publish_receipt.json`](output/cloud_publish_receipt.json)

## 许可

MIT，见 [LICENSE](LICENSE)。
