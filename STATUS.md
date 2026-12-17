# STATUS — test-control-calc

## 目标

开发并发布「测试测量与控制计算」Skill（规范名 `test-control-calc`）：一个技能包两个子命令——`acquisition-plan`（采集系统参数核算）与 `control-frequency`（控制系统频域分析，含 PID 初值），纯公式、零第三方依赖（仅 Python 3 标准库）；输出稳定 JSON 契约供后续「伯德图与阶跃响应」小组件消费；完成本地验证、GitHub 公开仓库、本机玻尔技能安装与玻尔云端发布。

## 当前状态

**已完成：本地实现与 42 个 unittest 全部通过；lint 干净（暂存上云包 0 error / 0 warn / 0 info）；本机玻尔技能目录已安装并读回 sha256 一致；GitHub 公开仓库 `shen1950/test-control-calc` 已创建并推送 `main`；玻尔云端 Skill 已发布 `1.0.0` 且先 `private` 后 `public` 成功。**

- 工作副本：`projects/01-agent-tooling/test-control-calc/`
- 公开仓库：<https://github.com/shen1950/test-control-calc>（public，默认分支 `main`）
- 初始提交：`09d5105`（`feat: add test-control-calc skill with acquisition and control frequency calculators`）；`STATUS.md`、README 发布信息与云端回执在后续提交入库
- 本机安装：`<用户目录>/.bohrium/skills/test-control-calc/`（仅新建本 Skill 子目录：`SKILL.md`、`scripts/test_control_calc.py`、`references/formulas.md`、`references/json_contract.md`；`.bohrium` 经 Python `os.lstat` 属性与 PowerShell 双重检测为真实目录非 Junction，未改动其他内容）
- 玻尔云端：skill id **2586**，名称 `test-control-calc`，版本 `1.0.0`（versionId `skillver_R6E44S6MkGGzRNE4b8iMH_AS`），draft revision 1，发布时间 `2026-12-17T18:52:45.194Z`，stagingId `00dce9f8-afb6-4343-9616-5430aba82951`；publish-check `publishable=true`，5 项检查全 passed，checksum `8be4d93e4df2af20c710359a6cd8ad3e17524e30005cae32bc628e77eb2cf648`（sha256-v1），ZIP 64777 字节 sha256 `b0d0e66a0ae0eb63056956525ad96b0d9aa13fb7d8d924df90ccb611947ec982`；最终可见性 `public`（回执见 `output/cloud_publish_receipt.json` / `.md`）；`scixVisible=false`（科学空间展示开关，待用户在玻尔网页端确认）

## 完成内容

- `scripts/test_control_calc.py`：统一 CLI（`python3 scripts/test_control_calc.py <acquisition-plan|control-frequency>`），纯标准库（argparse/cmath/json/math/os/re/sys/datetime/typing）。
  - 通用输出选项：`--json`（stdout JSON，优先于 Markdown）、`--out-json PATH`、`--out-md PATH`、`--quiet`（抑制 stdout Markdown）；退出码 `0` 成功 / `2` 输入缺失或非法（中文错误，`参数错误：`/`输入错误：`前缀）/ `1` 运行时错误。
  - `acquisition-plan`：输入 `--f-max`（必需）、`--amp-error-pct` 或 `--snr-db`（至少一个）、`--protection-factor`（默认 2.0，>1.0）、`--sampling-rate`（可选，须严格 >2·f_max）、`--filter-cutoff`/`--filter-order`（可自动推荐）、`--alias-error-pct`/`--passband-error-pct`、`--adc-bits` 或 `--target-snr-db`/`--quant-error-pct`（配 `--quant-error-mode max|rms`）、`--adc-sinad-db`、`--adc-range`、`--sensor-range`、`--signal-amplitude`、`--sensor-accuracy-pct`、`--sensor-count`、`--sensor-combine sum|mean`、`--channels`、可重复 `--error-source NAME=PCT`。
    - 采样：`nyquist_rate_hz=2·f_max`、`min_sampling_rate_hz=2·f_max·k`、`image_frequency_hz=fs−f_max`；
    - 滤波：理想 Butterworth `|H(f)|=1/sqrt(1+(f/fc)^(2n))`；无给定参数时按经典阶数公式 `n=ceil(log10((10^(0.1As)−1)/(10^(0.1Ap)−1))/(2 log10(fs/fp)))` 与 `fc=fp/(10^(0.1Ap)−1)^(1/(2n))` 推荐；给定截止/阶数时校核混叠误差与带内衰减，标记 `feasible` 与原因（含 `fc=f_max` 时带内恒衰减 29.29% 的提示）；
    - ADC：`q=FS/2^N`、最大误差 `±q/2=100/2^(N+1)%FS`、RMS `100/(2^N·√12)%FS`、`SNR=6.02N+1.76 dB`、`ENOB=(SINAD−1.76)/6.02`、最小位数按 SNR/最大或 RMS 量化误差推算；
    - 误差合成：满量程项（传感器精度按 `sensor-count` 的 `sum` 最坏×m / RSS×√m 或 `mean` 最坏×1 / RSS/√m、量化最坏/RMS、附加误差源）给出 worst 与 RSS；混叠与带内衰减按相对信号幅值单列；同时给 `--sensor-range` 与 `--signal-amplitude` 时折算成相对信号幅值总误差并与允许幅值误差预算比较；给出 `recommendations`、`assumptions`、`warnings`、`not_evaluated`。
  - `control-frequency`：输入 `--model poly|fopdt|integrator-lag`、`--num/--den`（升幂系数）或 `--gain/--tau/--lags`、`--delay`、`--freq-min/--freq-max/--points/--spacing`、`--step-points/--step-t-end`、`--pid-methods zn,imc`、`--pid-type pi|pid`、`--imc-lambda`。
    - 频域：纯标准库 Durand–Kerner 求根（极点/零点/闭环极点）、可控标准型 + 精确 ZOH 矩阵指数阶跃仿真（无延时）与 RK4 DDE 数值积分（含延时，标记 `approximate=true`）；对数密集网格扫描 + 二分精修穿越点，连续展开相位（有理部分密集网格展开 + 精确减去延时相位）；
    - 输出顶层：`schema="test-control-calc/control-frequency/v1"`、`system`、`freq_hz[]`、`magnitude_db[]`、`phase_deg[]`、`margins`（增益/相位裕度、穿越频率、延迟裕度、−3 dB 带宽、闭环直流增益、穿越列表、定义）、`step_response{t, y, ...}`、`pid`、`assumptions`、`warnings`、`not_evaluated`；
    - 边界提示：开环 RHP 极点/零点（非最小相位）、虚轴极点、积分环节、近似零极点对消、闭环不稳定/临界、多相位/增益穿越（保守取值 + 列表）、裕度低于常见经验参考、含延时闭环稳定性未判定、纯比例/无增益穿越等；
    - PID 按模型开关：`zn.closed_loop`（任意存在 −180° 相位穿越且开环无 RHP 极点的模型，Ku/Tu → PID 0.6Ku/0.5Tu/0.125Tu，PI 0.45Ku/Tu/1.2）；`zn.reaction_curve`（仅 FOPDT 且 θ>0：PID 1.2τ/(Kθ)/2θ/0.5θ，PI 0.9τ/(Kθ)/(10/3)θ）；`imc`（仅 FOPDT：PI `Kc=τ/[K(λ+θ)], Ti=τ`；PID `Kc=(τ+θ/2)/[K(λ+θ/2)], Ti=τ+θ/2, Td=τθ/(2τ+θ)`，默认 `λ=max(0.8θ,0.1τ)`）；不适用时 `available=false` + 中文 `reason`；带单位、公式与适用条件。
- `references/formulas.md`：中文公式、符号表、适用条件、简化假设与按主题参考书（经典教材/手册，约定差异处标「以教材原式为准」）。
- `references/json_contract.md`：Bode/阶跃响应/采集核算 JSON 稳定契约（字段、null 语义、单位、小组件消费要点、版本规则）。
- `SKILL.md`：frontmatter 仅 `name: test-control-calc` 与单行 `description`（触发 + 非触发边界）；正文约 150 行（<500），含两子命令用法、工作流、假设与免责声明。
- `README.md`、`LICENSE`（MIT）、`.gitignore`、`.wsproject`（`keep_in_root: ["SKILL.md"]`）。
- `tests/test_tcc_skill.py`：42 个标准库 unittest。
- `output/`：公开样例（`example_acquisition_plan.json/.md`、`example_control_frequency.json/.md`、`example_control_frequency_fopdt_pid.json/.md`）与发布回执 `cloud_publish_receipt.json/.md`。
- `_scratch/2026-12-18/`：lint 报告（project、cloud）、云端暂存目录与 ZIP、玻尔接口原始回执 JSON、GitHub 建库一次性脚本（不入库、不上云）。

## 验证结果

1. **单元测试**：`py -3 -m unittest discover -s tests -v` → **Ran 42 tests ... OK**（约 0.67 s，Python 3.14.5）。覆盖：
   - 求根/矩阵指数：三次多项式根、复根/零根/重根、`expm` 幂零矩阵；
   - `acquisition-plan`：推荐设计手算（`f_max=1000`、1%、`k=2.56` → `fs_min=5120 Hz`、`f_img=4120 Hz`、`n_raw=4.6287`、`n=5`、`fc=1476.528 Hz`、实际混叠 0.591%、带内 1.0%）、SNR=40 dB ↔ 1% 等效、给定截止 1500 Hz 分项阶数（混叠 3 / 带内 5）、`fc=f_max` 带内不可行、实际校核 4 阶 `fc=1000`（混叠 0.3471%、带内 29.289%）、12-bit 量化（`q=100/4096%`、最大 `q/2`、RMS `q/√12`、理想 SNR 74.0 dB）、目标 SNR 74/75 dB 最小位数 12/13、量化最大/RMS 模式 0.01% → 13/12 bit、SINAD 70 dB → ENOB 11.3355、传感器 4 只 sum/mean 合成（最坏 0.4/0.1 %FS、RSS 0.2/0.05 %FS）、总误差相对信号幅值手算一致、附加误差源、削顶/利用率 5%/80%、缺 `--signal-amplitude` 时总误差 `available=false`、高阶滤波警告、通道数不足警告；
   - `control-frequency`：`G=1/(s(s+1))` 手算 PM 51.8273°、`ω_gc=0.78615 rad/s`、延迟裕度 1.1506 s、带宽 1.27202 rad/s、闭环极点 −0.5±j0.8660、ζ=0.5 阶跃解析式逐点吻合（~1e-5）；纯积分 `PM=90°`、`DM=π/2`、带宽 1 rad/s、`y=1−e^(−t)`；一阶 `G=1/(s+1)` 带宽 2 rad/s、`y=0.5(1−e^(−2t))`、PM 不适用；三阶 `G=1/(s(s+1)(s+2))` 手算 GM=6（15.5630 dB）、`ω_pc=√2 rad/s`、PM 53.4108°、ZN Ku=6/Tu=4.44288/PID 3.6/2.22144/0.55536 与 PI；FOPDT K=2/τ=5/θ=1：IMC PID λ=1 → 1.83333/5.5/0.454545、PI → 1.25/5、默认 λ=0.8 → 2.11538、ZN 反应曲线 PID → 3.0/2.0/0.5、PI → 2.25/3.3333、θ=0 时反应曲线不可用、负增益 Kp 为负；`integrator-lag` K=2/lags 0.5,0.2 → den `[0,1,0.7,0.1]`、相位穿越 √10 rad/s、GM 手算一致、IMC/反应曲线不可用；非最小相位 `(1−s)/(s+1)^2` 提示与 IMC 不可用、开环不稳定 `1/(s−1)` 提示与 ZN 闭环不可用、虚轴极点 `1/(s²+1)` 提示且严格 JSON；大延时 FOPDT 多相位穿越（保守 GM=列表最小值、相位连续远低于 −180°）；Bode 120 点对数等距与 3 点手算、线性网格；含延时阶跃 `t<θ` 为 0、末值 0.5、含超调；双真分式 `(s+2)/(s+1)` 阶跃初值 0.5 与解析逐点吻合；纯比例 Z=0 阶；近似零极点对消 `(s+1)/((s+1)(s+2))` 提示；
   - CLI：两子命令 `--out-json`/`--out-md`/`--quiet`/`--json`、目录不存在退出码 2、缺失子命令/未知参数中文 `参数错误`、各类非法/缺失输入退出码 2 中文 `输入错误`、JSON 契约字段齐全、输出无 `NaN`/`Infinity`。
2. **Lint（scix-skill-lint 1.0.0）**：
   - 工作副本（含 `_scratch/`、`output/`、`tests/`）：**error 0 / warn 2 / info 1**（PASS；2 个 warn 均为备份/产物目录 `CLOUD003`（`_scratch`、`output` 属工作区要求目录），1 个 info 为 `TEST001` 发现测试文件；已清理全部 `__pycache__`）；
   - 干净上云暂存包（`_scratch/2026-12-18/cloud-stage/test-control-calc`：SKILL.md、LICENSE、scripts/test_control_calc.py、references/formulas.md、references/json_contract.md）：**error 0 / warn 0 / info 0**（PASS）。两次报告存于 `_scratch/2026-12-18/lint-reports/`（不上云）。
3. **本机安装与读回**（`<用户目录>/.bohrium/skills/test-control-calc/`）：
   - `SKILL.md` 13030 B sha256 `e79ded50fc91f0020a5c26b4258da7b7ed0101550c540ff0610d28bb8f8d5235`；
   - `scripts/test_control_calc.py` 139535 B sha256 `9a43a0100fbb1ce9a7685a0ed6d662463dcb37af1b444afcd928d9d1ebed06d6`；
   - `references/formulas.md` 23741 B sha256 `9b6d51f9edf3546589d7c82b2789fc5ae6be77c0746aca1c9e6c9911c678cfaf`；
   - `references/json_contract.md` 15653 B sha256 `83604d7ba03413cffbf4509726cd9d5bc3ea5cbf3367d384fac3409c4e169ecc`；
   - 读回 sha256 与工作副本一致；从安装目录运行 `control-frequency --num 1 --den 0,1` 冒烟通过（PM=90.0°、BW=1.0 rad/s）。
4. **GitHub**：仓库 `shen1950/test-control-calc` 创建成功（public，默认分支 `main`），SSH 推送成功（`* [new branch] main -> main`），初始提交 `09d5105`。
5. **玻尔云端发布**：`bohr skills search/list` 查重无同名/近似命中（772 项）；ZIP 64777 字节；preflight → `commit --action create --yes`（初次未带 `--yes` 返回 `CONFIRMATION_REQUIRED`，按提示带 `--yes` 一次成功）→ `draft get 2586`（revision 1）→ `publish-check`（publishable=true，5 项全 passed）→ `draft publish`（versionId `skillver_R6E44S6MkGGzRNE4b8iMH_AS`，1.0.0）→ `visibility private` 成功 → 尝试 `visibility public` 成功；`skills search` 公开检索命中 `test-control-calc`；回执写至 `output/cloud_publish_receipt.json/.md`。
6. **收尾门禁**：`py -3 tools/workspace-hygiene/wsweep.py sweep --project projects/01-agent-tooling/test-control-calc --apply` 已执行（归档 1 个一次性脚本 `create_github_repo.py` 至 `_scratch/archive/`，根目录与产物复核通过，基线同步更新）；随后 `check` 输出 `✓ 通过：projects/01-agent-tooling/test-control-calc 没有新增污染`，**退出码 0**。

## 限制与已知事项

- 结果均为简化解析模型/经典教材公式估算，不替代器件手册、标准试验、实测标定、闭环仿真或安全评审；教材/手册约定差异以教材原式为准。
- 抗混叠滤波只按最长镜像单频干扰 + 理想 Butterworth 幅频估算（未计纹波、群时延、实际阻带泄漏、电路容差）；ADC 只按理想均匀量化（未计 INL/DNL、噪声、时钟抖动）。
- 频率穿越基于密集网格符号变化 + 二分：切触式穿越或极近虚轴极点可能漏检；含延时系统搜索上限受 `θ·ω ≤ 300 rad` 约束，穿越每类最多记录 20 个。
- 含延时闭环仅给频域裕度与 RK4 近似阶跃（不含闭环极点/严格稳定性判据）；零极点由纯标准库 Durand–Kerner 求根，重根附近数值精度有限。
- PID 仅给经验初值（ZN/IMC），不含执行器限幅、采样保持、噪声滤波与抗积分饱和设计。
- GitHub 凭据与玻尔 AccessKey 未写入任何项目文件或回执。

## 待用户事项

1. **`scixVisible=false`**：云端 Skill 已 `public` 且可被 `bohr skills search` 检索，但「科学空间展示开关」需在玻尔网页端确认是否开启（发布 CLI 回执不含该开关）。
2. 如希望伯德图/阶跃响应小组件立即接入，可直接按 `references/json_contract.md` 消费 `test-control-calc/control-frequency/v1`；小组件属后续独立任务。
3. 云端 ZIP 不含 `tests/`、`output/`、`README.md`、`STATUS.md`（与干净暂存包一致）；若希望仓库用户直接查看样例，可从 GitHub 仓库获取。
