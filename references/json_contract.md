# JSON 契约（test-control-calc）

> 本文件定义 `scripts/test_control_calc.py` 输出的稳定 JSON 契约，供后续「伯德图与阶跃响应」等小组件直接消费。
> **版本规则**：删除字段、改字段语义或改单位必须升级 `schema` 后缀（`v1` → `v2`），不得静默修改 `v1`；新增可选字段可保持 `v1` 并在本文件登记。
> 通用约定：严格 JSON（无 `NaN`/`Infinity`）；不适用/无穷用 `null` 并在同层给出布尔标志或 `*_reason` / `*_note` 说明；数组与频率网格等长；所有数组元素单位见顶层 `units` 与字段后缀。

---

## A. `test-control-calc/control-frequency/v1`（`control-frequency` 子命令）

### A.1 顶层结构

| 字段 | 类型 | 必有 | 说明 |
|---|---|---|---|
| `schema` | string | 是 | 固定 `"test-control-calc/control-frequency/v1"` |
| `tool` | string | 是 | `"test-control-calc"` |
| `version` | string | 是 | 工具版本（`1.0.0`） |
| `command` | string | 是 | `"control-frequency"` |
| `model` | string | 是 | `"classic-frequency-response-margins-step-response-pid-initial"` |
| `disclaimer` | string | 是 | 中文免责声明 |
| `metadata` | object | 是 | `generated_at`（UTC ISO），`scan`（内部穿越扫描网格信息与截断标志） |
| `inputs` | object | 是 | 输入回显与默认值来源（频率范围来源等） |
| `units` | object | 是 | 单位字典 |
| `system` | object | 是 | 系统模型、零极点、稳定性与结构提示（§A.2） |
| `freq_hz` | number[] | 是 | Bode 频率网格（Hz，升序；`points` 个） |
| `magnitude_db` | (number\|null)[] | 是 | 开环幅值 `20·log10|G(j2πf)|`（dB），与 `freq_hz` 等长；奇点处 `null` |
| `phase_deg` | (number\|null)[] | 是 | 开环**连续展开相位**（°，与 `freq_hz` 等长）；含延时系统可远低于 −180°；奇点处 `null` |
| `margins` | object | 是 | 裕度、带宽与穿越列表（§A.3） |
| `step_response` | object | 是 | 闭环单位阶跃响应采样（§A.4） |
| `pid` | object\|null | 是 | PID 初值；未请求 `--pid-methods` 时为 `null`（§A.5） |
| `assumptions` | string[] | 是 | 假设与简化（中文） |
| `warnings` | string[] | 是 | 警告与边界提示（中文，可为空数组） |
| `not_evaluated` | string[] | 是 | 未评估项（中文，可为空数组） |

**小组件绘图要点**：直接以 `freq_hz[]` 为横轴（推荐对数刻度），分别绘制 `magnitude_db[]`（纵轴单位 dB）与 `phase_deg[]`（纵轴单位 °）；跳过 `null` 元素即可处理奇点。`phase_deg` 已展开，无需再 unwrap。

### A.2 `system`

| 字段 | 类型 | 说明 |
|---|---|---|
| `model` | string | `"poly"` / `"fopdt"` / `"integrator-lag"` |
| `num_ascending` | number[] | 分子系数（s 升幂）：`num[0] + num[1]·s + ...` |
| `den_ascending` | number[] | 分母系数（s 升幂） |
| `delay_s` | number | 纯延时 `Td`（s） |
| `transfer_function` | string | 公式说明字符串 |
| `coefficient_order` | string | 固定 `"ascending powers of s"` |
| `order` | int | 分母阶数 |
| `relative_degree` | int | `deg(den) − deg(num)` |
| `integrator_order` | int | 分母 `s=0` 极点重数（积分环节阶数） |
| `zeros_at_origin` | int | 分子 `s=0` 零点重数 |
| `poles` | `{re,im}[]` | 开环极点（按 `re, im` 升序） |
| `zeros` | `{re,im}[]` | 开环零点 |
| `dc_gain` | number\|null | 开环直流增益 `G(0)`；积分环节时为 `null` |
| `dc_gain_db` | number\|null | `20·log10|dc_gain|` |
| `open_loop_has_rhp_poles` | bool | 是否含右半平面极点 |
| `open_loop_has_rhp_zeros` | bool | 是否含右半平面零点 |
| `non_minimum_phase` | bool | 等价于 `open_loop_has_rhp_zeros` |
| `rhp_pole_count`, `rhp_zero_count`, `imaginary_axis_pole_count` | int | 计数（虚轴极点不含 `s=0`） |
| `near_pole_zero_cancellations` | object[] | 近似零极点对消对：`{pole:{re,im}, zero:{re,im}, distance}` |
| `roots_converged` | bool | Durand–Kerner 求根是否判定收敛 |
| `closed_loop_stable` | bool\|null | 单位负反馈闭环稳定；含延时或不可判定时为 `null` |
| `closed_loop_marginal` | bool\|null | 临界稳定（虚轴/原点闭环极点） |
| `closed_loop_poles` | `{re,im}[]`\|null | 闭环特征根 `den(s)+num(s)=0`；含延时为 `null` |
| `closed_loop_poles_evaluated` | bool | 是否做了多项式特征根判定（`delay_s == 0` 时为 `true`） |
| `closed_loop_note` | string | 说明 |
| `closed_loop_dc_gain` | number\|null | 闭环直流增益 `T(0)` |
| `closed_loop_dc_gain_note` | string | 计算说明 |
| `model_parameters` | object | 仅 `fopdt`/`integrator-lag` 提供：`{K, tau_s, theta_s}` 或 `{K, lags_s[], delay_s}` |

### A.3 `margins`

| 字段 | 类型 | 说明 |
|---|---|---|
| `gain_margin_db` | number\|null | 增益裕度 dB；`null` 表示不穿越（∞），此时 `gain_margin_infinite=true` |
| `gain_margin_linear` | number\|null | 线性增益裕度 `1/|G(jω_pc)|` |
| `gain_margin_infinite` | bool | 是否无相位穿越（视作 ∞） |
| `phase_crossover_hz` | number\|null | 主相位穿越频率（对应最保守 GM） |
| `phase_margin_deg` | number\|null | 主相位裕度 °（对应最保守 PM）；无增益穿越为 `null` |
| `gain_crossover_hz` | number\|null | 主增益穿越频率（对应最保守 PM） |
| `delay_margin_s` | number\|null | 延迟裕度 s = `PM(rad)/ω_gc`（多穿越取最小；PM≤0 时 0） |
| `bandwidth_hz`, `bandwidth_rad_s` | number\|null | 闭环 −3 dB 带宽（相对 `|T(0)|`）；无法确定时为 `null` |
| `bandwidth_reason` | string\|null | 带宽 `null` 的原因 |
| `closed_loop_dc_gain` | number\|null | 同 `system.closed_loop_dc_gain` |
| `closed_loop_dc_gain_db` | number\|null | `20·log10|T(0)|` |
| `phase_margin_undefined_reason` | string\|null | 相位裕度不可用原因 |
| `phase_crossover_list` | object[] | 全部相位穿越（最多 20 个）：`freq_hz, omega_rad_s, magnitude_db, magnitude_linear, gain_margin_linear, gain_margin_db, phase_deg` |
| `gain_crossover_list` | object[] | 全部增益穿越（最多 20 个）：`freq_hz, omega_rad_s, magnitude_db, phase_deg, phase_margin_deg, delay_margin_s` |
| `definitions` | object | 各指标中文定义公式 |

**约定**：多穿越时标量裕度取最保守（最小）值；单穿越系统与经典教材定义一致。`delay_margin_s` 是在现有 `delay_s` 基础上还能额外附加的纯延时。

### A.4 `step_response`

| 字段 | 类型 | 说明 |
|---|---|---|
| `available` | bool | 是否成功给出响应 |
| `reason` | string | `available=false` 时原因（其他情况不出现或为 null 等价） |
| `t` | number[] | 时间采样（s，升序），`points` 个 |
| `y` | number[] | 输出采样（单位阶跃输入），与 `t` 等长；`available=false` 时为空数组 |
| `t_unit` | string | `"s"` |
| `y_unit` | string | 说明字符串（单位阶跃输入下的输出） |
| `model` | string | 单位负反馈闭环 `T=G/(1+G)`，输入 `r(t)=1(t)` |
| `method` | string | 数值方法说明（无延时：精确 ZOH 矩阵指数；含延时：RK4 DDE） |
| `t_end_s` | number | 仿真时长（s） |
| `t_end_source` | string | `"auto_heuristic"` 或 `"user"` |
| `points` | int | 采样点数（= `len(t)` = `len(y)`） |
| `dt_internal_s` | number | 内部离散步长（s） |
| `substeps_per_output_interval` | int | 每输出区间内部子步数（无延时 ZOH 为 1） |
| `final_value`, `max_value`, `min_value` | number | 末值 / 最大 / 最小 |
| `approximate` | bool | 含延时的 RK4 仿真为 `true`；无延时精确 ZOH 为 `false` |

**小组件绘图要点**：直接以 `t[]` 为横轴、`y[]` 为纵轴绘制阶跃曲线；`y[0]` 在无直通对象为 0，在双真分式对象可含初值跃变。数组已对齐同长。

### A.5 `pid`（请求 `--pid-methods` 时非 null）

顶层：`type`（`"pi"`/`"pid"`）、`form`（并联形式说明）、`methods_requested`（`["zn"]` / `["imc"]` / `["zn","imc"]`）、`units`、`notes`。

按请求出现 `zn` 和/或 `imc` 键：

- `pid.zn.closed_loop` 与 `pid.zn.reaction_curve`：均为
  - `available`: bool；不可用时 `reason`: string，`controller_gain`/`parameters` 为 `null`；
  - `controller_gain`: `{Kp, Ki, Kd, Ti_s, Td_s}`（并联形式，`Ki=Kp/Ti`，`Kd=Kp·Td`；PI 时 `Td_s=0, Kd=0`）；
  - `parameters`: `zn.closed_loop` 为 `{Ku, Tu_s, omega_u_rad_s, phase_crossover_hz, gain_margin_db_at_ultimate}`；`zn.reaction_curve` 为 `{K, tau_s, theta_s}`；
  - `formulas`: object（公式字符串）；`conditions`: string[]（适用条件）。
- `pid.imc`：同结构；`parameters` 为 `{K, tau_s, theta_s, lambda_s, lambda_source}`；`formulas` 含 `pi`/`pid`/`lambda` 说明。

| 方法键 | 适用模型 | 说明 |
|---|---|---|
| `zn.closed_loop` | 任意存在 −180° 相位穿越且开环无 RHP 极点的模型 | 极限增益 `Ku`、振荡周期 `Tu` |
| `zn.reaction_curve` | 仅 `fopdt` 且 `delay_s > 0` | 开环反应曲线法 |
| `imc` | 仅 `fopdt` | IMC-PI / IMC-PID（一阶 Padé 近似），λ 默认 `max(0.8θ, 0.1τ)` |

---

## B. `test-control-calc/acquisition-plan/v1`（`acquisition-plan` 子命令）

### B.1 顶层结构

| 字段 | 类型 | 必有 | 说明 |
|---|---|---|---|
| `schema` | string | 是 | 固定 `"test-control-calc/acquisition-plan/v1"` |
| `tool`, `version`, `command`, `model`, `disclaimer` | string | 是 | 工具元信息 |
| `metadata` | object | 是 | `{generated_at}`（UTC ISO） |
| `inputs` | object | 是 | 全部输入回显（未给为 `null`） |
| `units` | object | 是 | 单位字典 |
| `sampling` | object | 是 | 采样率需求（§B.2） |
| `anti_aliasing_filter` | object | 是 | 抗混叠滤波器设计与校核（§B.3） |
| `adc` | object | 是 | ADC 位数/量化/SNR/ENOB（§B.4） |
| `error_budget` | object | 是 | 误差源与 RSS/最坏情况合成（§B.5） |
| `recommendations` | string[] | 是 | 建议设置（中文） |
| `assumptions` | string[] | 是 | 假设与简化 |
| `warnings` | string[] | 是 | 风险提示/警告 |
| `not_evaluated` | string[] | 是 | 未评估项 |

### B.2 `sampling`

`f_max_hz`, `nyquist_rate_hz`（`2·f_max`）, `protection_factor`（k）, `min_sampling_rate_hz`（`2·f_max·k`）, `sampling_rate_hz`（采用值）, `sampling_rate_source`（`"min_sampling_rate"` / `"user_sampling_rate"`）, `samples_per_fmax_period`（`fs/f_max`）, `image_frequency_hz`（`fs − f_max`）, `formula`。

### B.3 `anti_aliasing_filter`

| 字段 | 类型 | 说明 |
|---|---|---|
| `design_mode` | string | `"recommended_design"` / `"order_from_cutoff"` / `"evaluate_actual"` |
| `type` | string | `"butterworth_lowpass"` |
| `response_formula` | string | `|H(f)| = 1/sqrt(1+(f/fc)^(2n))` |
| `passband_edge_hz`, `stopband_edge_hz` | number | `f_p = f_max`；`f_s = f_img` |
| `cutoff_hz` | number | 采用/推荐截止频率 `fc` |
| `cutoff_defaulted` | bool | 是否因只给阶数而默认 `fc=f_max` |
| `order` | int\|null | 采用/推荐阶数；设计不可行时为 `null` |
| `order_is_recommended` | bool | 阶数是否为工具推荐（非用户给定） |
| `order_raw_design`, `order_raw_alias`, `order_raw_passband` | number\|null | 对应约束的未取整阶数（调试用） |
| `min_order_for_alias`, `min_order_for_passband`, `max_order_for_passband` | int\|null | 分项最小/最大阶数参考 |
| `alias_budget_pct`, `passband_budget_pct` | number | 混叠/带内预算（%） |
| `required_stopband_attenuation_db`, `required_passband_attenuation_db` | number | `A_s`、`A_p`（dB） |
| `actual_attenuation_db_at_stopband` | number\|null | `−20·log10|H(f_img)|` |
| `alias_error_pct` | number\|null | 实际混叠误差（%，相对信号幅值） |
| `passband_droop_pct` | number\|null | 实际带内衰减（%） |
| `meets_alias_budget`, `meets_passband_budget` | bool\|null | 是否满足各自预算 |
| `feasible` | bool | 设计是否可行（`order != null` 且满足预算） |
| `infeasible_reasons` | string[] | 不可行原因（中文） |

### B.4 `adc`

`bits_used`（采用位数）, `bits_input`（用户输入或 `null`）, `recommended_min_bits`, `min_bits_for_snr`, `min_bits_for_quant_error`, `quant_error_mode`（`"max"`/`"rms"`）, `meets_min_bits`（bool\|null）, `lsb_pct_fs`（`100/2^N`）, `quantization_max_error_pct_fs`（`100/2^(N+1)`）, `quantization_rms_error_pct_fs`（`100/(2^N·√12)`）, `ideal_snr_db`（`6.02N+1.76`）, `enob_from_sinad`（number\|null）, `lsb_volts`（需 `--adc-range`，否则 `null`）, `lsb_engineering_units`（需 `--sensor-range`，否则 `null`）, `formulas`（公式说明字典）。

### B.5 `error_budget`

| 字段 | 类型 | 说明 |
|---|---|---|
| `amplitude_error_budget_pct` | number | 允许幅值误差预算 `B`（%） |
| `amplitude_error_budget_source` | string | 来源（`amp-error-pct` / `snr-db(等效幅值误差…)` / 组合） |
| `snr_db_input` | number\|null | 输入 SNR |
| `snr_equivalent_amplitude_error_pct` | number\|null | `100·10^(−SNR/20)` |
| `alias_budget_pct`, `passband_budget_pct` | number | 同 §B.3 |
| `full_scale_items` | object[] | 满量程误差项：`{name, worst_case_pct_fs, rss_pct_fs, basis}`；`name` 取值 `sensor_accuracy`、`adc_quantization` 或用户 `--error-source` 名 |
| `full_scale_composite` | object | `{worst_case_pct_fs, rss_pct_fs, worst_case_engineering_units, rss_engineering_units, formulas}`；工程单位字段需 `--sensor-range`，否则 `null` |
| `signal_relative_items` | object[] | 相对信号幅值误差项：`{name, error_pct_of_signal, basis}`；`name` 为 `aliasing` / `filter_passband_droop` |
| `signal_amplitude`, `sensor_range` | number\|null | 输入回显 |
| `full_scale_utilization_pct` | number\|null | `A_signal / FS × 100`（需两者都给） |
| `total_composite` | object | 见下 |

`total_composite`：

- `available`: bool —— 需同时提供 `--sensor-range`、`--signal-amplitude` 且滤波器给出有效混叠/带内结果；
- `available=true` 时：`scale_fs_to_signal`（`FS/A_signal`）、`note`、`composite_rss_pct_of_signal`、`composite_worst_case_pct_of_signal`、`within_budget_rss`（bool）、`within_budget_worst_case`（bool）；
- `available=false` 时：`reason`（中文缺项说明），其余数值/布尔字段为 `null`。

---

## C. 消费端示例（Bode + 阶跃响应的最小流程）

```bash
# 1) 生成完整 JSON 与 Markdown
python scripts/test_control_calc.py control-frequency --num 1 --den 0,1,1 \
  --pid-methods zn,imc --out-json control.json --out-md control.md --quiet

# 2) 小组件读取 control.json：
#    x_log = freq_hz[]
#    y_mag = magnitude_db[]     (dB, 跳过 null)
#    y_ph  = phase_deg[]        (°, 已连续展开, 跳过 null)
#    margin_points = margins.phase_crossover_hz / margins.gain_crossover_hz
#    step: t = step_response.t[], y = step_response.y[]
```

最小 JSON 片段（字段裁剪示意，完整结果以脚本输出为准）：

```json
{
  "schema": "test-control-calc/control-frequency/v1",
  "freq_hz": [0.00159, "..."],
  "magnitude_db": [40.0, "..."],
  "phase_deg": [-90.09, "..."],
  "margins": {
    "gain_margin_db": null,
    "gain_margin_infinite": true,
    "phase_margin_deg": 51.827,
    "gain_crossover_hz": 0.12512,
    "delay_margin_s": 1.1506,
    "bandwidth_hz": 0.20245
  },
  "step_response": {"t": [0.0, "..."], "y": [0.0, "..."], "available": true},
  "system": {"num_ascending": [1.0], "den_ascending": [0.0, 1.0, 1.0], "delay_s": 0.0},
  "assumptions": ["..."],
  "warnings": ["..."]
}
```
