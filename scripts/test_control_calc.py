#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""test-control-calc: 测试测量与控制计算 CLI（2 个子命令，纯 Python 标准库，零第三方依赖）。

子命令：
  acquisition-plan    采集系统参数核算（采样率/保护系数、抗混叠滤波截止与阶数、ADC 位数/量化/ENOB、误差合成）
  control-frequency   控制系统频域分析（Bode 幅相采样、增益/相位裕度、带宽、延迟裕度、阶跃响应、PID 初值）

退出码约定：0 成功；2 输入参数缺失/非法（中文错误写到 stderr）；1 运行时内部错误。
所有输出均为基于经典教材公式的简化估算，不替代实测、器件手册、仿真或安全评审。
公式、符号表、适用条件与 JSON 契约见 references/formulas.md 与 references/json_contract.md。
"""
from __future__ import annotations

import argparse
import cmath
import json
import math
import os
import re
import sys
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Sequence, Tuple

TOOL_NAME = "test-control-calc"
TOOL_VERSION = "1.0.0"

EXIT_OK = 0
EXIT_RUNTIME = 1
EXIT_INPUT = 2

DISCLAIMER = (
    "本工具输出为基于经典教材简化公式的工程估算，仅作教学、方案初筛与整定初值参考；"
    "不能替代器件数据手册、标准试验、实测标定、闭环仿真与安全评审，所有结果需工程人员复核后使用。"
)

DEFAULT_NOT_SAMPLED = "本工具未执行实际采集/仿真验证。"


# ---------------------------------------------------------------------------
# 通用工具
# ---------------------------------------------------------------------------
class InputError(Exception):
    """输入参数缺失或非法（退出码 2）。"""


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def jnum(x: Optional[float], nd: int = 9) -> Optional[float]:
    """把浮点数四舍五入到 nd 位小数，清理 -0.0；非有限值返回 None（JSON 安全）。"""
    if x is None:
        return None
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(v):
        return None
    v = round(v, nd)
    if v == 0.0:
        return 0.0
    return v


def fmt(x: Any, nd: int = 4) -> str:
    """Markdown 显示格式化。"""
    if x is None:
        return "—"
    if isinstance(x, bool):
        return "是" if x else "否"
    if isinstance(x, int):
        return str(x)
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not math.isfinite(v):
        return "—"
    if v == 0:
        return "0"
    av = abs(v)
    if av >= 1e6 or av < 1e-4:
        return f"{v:.{nd}e}"
    s = f"{v:.{nd}f}".rstrip("0").rstrip(".")
    return s if s not in ("", "-0") else "0"


def _fmt_bool_or_na(x: Any) -> str:
    if x is None:
        return "未判定"
    return "是" if x else "否"


def sanitize_json(obj: Any) -> Any:
    """递归清理非有限浮点数，保证输出严格 JSON（无 NaN/Infinity）。"""
    if isinstance(obj, dict):
        return {k: sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    return obj


def _write_text(path: str, text: str) -> None:
    parent = os.path.dirname(os.path.abspath(path))
    if parent and not os.path.isdir(parent):
        raise InputError(f"输出文件所在目录不存在：{parent}")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def _dump_json(obj: Any) -> str:
    return json.dumps(sanitize_json(obj), ensure_ascii=False, indent=2, allow_nan=False)


def _emit(args: argparse.Namespace, result: Dict[str, Any], md_text: str) -> None:
    if args.out_json:
        _write_text(args.out_json, _dump_json(result) + "\n")
    if args.out_md:
        _write_text(args.out_md, md_text.rstrip() + "\n")
    if args.json:
        print(_dump_json(result))
    elif not args.quiet:
        print(md_text.rstrip())


def _require_pos(name: str, val: Optional[float], allow_zero: bool = False) -> float:
    if val is None:
        raise InputError(f"缺少必需参数 {name}")
    if not math.isfinite(val):
        raise InputError(f"参数 {name} 必须是有限数值")
    if allow_zero:
        if val < 0:
            raise InputError(f"参数 {name} 必须 ≥ 0，收到 {val}")
    else:
        if val <= 0:
            raise InputError(f"参数 {name} 必须 > 0，收到 {val}")
    return float(val)


def _opt_pos(name: str, val: Optional[float], allow_zero: bool = False) -> Optional[float]:
    if val is None:
        return None
    return _require_pos(name, val, allow_zero=allow_zero)


def _parse_csv_floats(name: str, text: str) -> List[float]:
    """解析逗号/空格/分号分隔的数值列表，返回升幂系数数组。"""
    if text is None or not str(text).strip():
        raise InputError(f"参数 {name} 不能为空")
    s = str(text).strip()
    s = s.strip("[]()")
    parts = [p for p in re.split(r"[,;\s]+", s) if p]
    if not parts:
        raise InputError(f"参数 {name} 未包含任何数值")
    out: List[float] = []
    for p in parts:
        try:
            v = float(p)
        except ValueError:
            raise InputError(f"参数 {name} 含非法数值：'{p}'")
        if not math.isfinite(v):
            raise InputError(f"参数 {name} 含非有限数值：'{p}'")
        out.append(v)
    return out


# ---------------------------------------------------------------------------
# 采集系统参数核算（acquisition-plan）
# ---------------------------------------------------------------------------
def _butter_mag(f: float, fc: float, n: int) -> float:
    """理想 n 阶 Butterworth 低通幅频增益 |H(f)| = 1/sqrt(1+(f/fc)^(2n))。"""
    if f <= 0:
        return 1.0
    if n <= 0:
        return 1.0
    r = f / fc
    if r <= 1.0:
        x = r ** (2 * n)
        if x > 1e300:
            return 1e-150
        return 1.0 / math.sqrt(1.0 + x)
    x = 2.0 * n * math.log10(r)
    if x > 12.0:
        return 10.0 ** (-x / 2.0)
    return 1.0 / math.sqrt(1.0 + 10.0 ** x)


def compute_acquisition_plan(args: argparse.Namespace) -> Tuple[Dict[str, Any], str]:
    f_max = _require_pos("--f-max", args.f_max)
    warnings: List[str] = []
    not_evaluated: List[str] = []
    assumptions: List[str] = []

    # 保护系数与采样率
    k = args.protection_factor
    if k is None:
        k = 2.0
    if not math.isfinite(k) or k <= 1.0:
        raise InputError(f"保护系数 --protection-factor 必须 > 1.0（采样率须严格高于奈奎斯特率 2·f_max），收到 {k}")
    nyquist_rate = 2.0 * f_max
    fs_min = 2.0 * f_max * k
    fs_source = "min_sampling_rate"
    if args.sampling_rate is not None:
        fs = _require_pos("--sampling-rate", args.sampling_rate)
        if fs <= nyquist_rate:
            raise InputError(
                f"采样率 --sampling-rate={fmt(fs)} Hz 不高于奈奎斯特率 2·f_max={fmt(nyquist_rate)} Hz，"
                "会发生混叠，无法满足采集要求"
            )
        fs_source = "user_sampling_rate"
        if fs < fs_min * (1.0 - 1e-12):
            warnings.append(
                f"给定采样率 {fmt(fs)} Hz 低于按保护系数 {fmt(k)} 计算的最低采样率 {fmt(fs_min)} Hz"
            )
    else:
        fs = fs_min
    if abs(k - 2.56) > 0.25 and k < 2.56:
        warnings.append(
            f"保护系数 k={fmt(k)} < 1.28（即 fs < 2.56·f_max）：若用于 FFT 频谱分析，建议 fs ≥ 2.56·f_max = "
            f"{fmt(2.56 * f_max)} Hz 以保证整周期采样与峰值搜索精度"
        )
    if k < 2.5:
        warnings.append(
            f"保护系数 k={fmt(k)} < 2.5（即 fs < 5·f_max）：若需时域波形较好重建，建议 fs ≥ 5~10·f_max"
        )

    # 误差预算（幅值误差 / SNR）
    amp_budget: Optional[float] = None
    budget_source = ""
    if args.amp_error_pct is not None:
        amp_budget = _require_pos("--amp-error-pct", args.amp_error_pct)
        if amp_budget >= 100.0:
            raise InputError(f"--amp-error-pct 必须 < 100（%），收到 {amp_budget}")
        budget_source = "amp-error-pct"
    snr_db = _opt_pos("--snr-db", args.snr_db)
    if snr_db is not None:
        snr_equiv = 100.0 * 10.0 ** (-snr_db / 20.0)
        if amp_budget is None:
            amp_budget = snr_equiv
            budget_source = "snr-db(等效幅值误差 100·10^(-SNR/20))"
        else:
            budget_source = "amp-error-pct(同时记录 snr-db)"
        if amp_budget >= 100.0:
            raise InputError("由 --snr-db 推导的等效幅值误差 ≥ 100%，请提高 SNR 要求")
    if amp_budget is None:
        raise InputError("缺少误差预算：必须提供 --amp-error-pct（允许幅值误差 %）或 --snr-db（信噪比 dB）之一")

    alias_budget = _opt_pos("--alias-error-pct", args.alias_error_pct)
    if alias_budget is None:
        alias_budget = amp_budget
    if alias_budget >= 100.0:
        raise InputError("--alias-error-pct 必须 < 100（%），否则无滤波意义")
    passband_budget = _opt_pos("--passband-error-pct", args.passband_error_pct)
    if passband_budget is None:
        passband_budget = amp_budget
    if passband_budget >= 100.0:
        raise InputError("--passband-error-pct（或默认幅值误差预算）必须 < 100（%）")

    eps_s = alias_budget / 100.0
    eps_p = passband_budget / 100.0
    A_s_db = -20.0 * math.log10(eps_s)
    A_p_db = -20.0 * math.log10(1.0 - eps_p)

    # 抗混叠滤波
    f_p = f_max
    f_s = fs - f_max  # 最低镜像频率：落在 f_s 处的最坏单频干扰折叠到 f_max
    filter_cutoff_arg = _opt_pos("--filter-cutoff", args.filter_cutoff)
    filter_order_arg = None
    if args.filter_order is not None:
        if args.filter_order < 1 or args.filter_order > 50:
            raise InputError(f"--filter-order 必须在 1..50 之间，收到 {args.filter_order}")
        filter_order_arg = int(args.filter_order)

    C_s = 10.0 ** (0.1 * A_s_db) - 1.0
    C_p = 1.0 / ((1.0 - eps_p) ** 2) - 1.0
    if C_p <= 0 or not math.isfinite(C_p):
        raise InputError("带内衰减预算数值异常，无法计算 Butterworth 阶数")

    def _ceil_tol(x: float) -> int:
        return int(math.ceil(x - 1e-9))

    filter_feasible = True
    filter_reasons: List[str] = []
    min_order_alias: Optional[int] = None
    min_order_pass: Optional[int] = None
    max_order_pass: Optional[int] = None
    order: Optional[int] = None
    fc: float = f_p
    order_is_recommended = False
    design_mode = ""
    cutoff_defaulted = False
    order_raw_alias: Optional[float] = None
    order_raw_pass: Optional[float] = None
    order_raw_design: Optional[float] = None
    order_upper_pass: Optional[int] = None

    if filter_cutoff_arg is None and filter_order_arg is None:
        design_mode = "recommended_design"
        # 经典 Butterworth 阶数公式：n ≥ log10((10^(0.1As)-1)/(10^(0.1Ap)-1)) / (2 log10(fs/fp))
        order_raw_design = math.log10(C_s / C_p) / (2.0 * math.log10(f_s / f_p))
        order = max(1, _ceil_tol(order_raw_design))
        fc = f_p / (C_p ** (1.0 / (2.0 * order)))
        order_is_recommended = True
        # 分项阶数参考
        if f_s > fc:
            order_raw_alias = math.log(1.0 / (eps_s * eps_s) - 1.0) / (2.0 * math.log(f_s / fc))
            min_order_alias = max(1, _ceil_tol(order_raw_alias))
        if fc > f_p:
            order_raw_pass = math.log(C_p) / (2.0 * math.log(f_p / fc))
            min_order_pass = max(0, _ceil_tol(order_raw_pass))
    elif filter_cutoff_arg is not None and filter_order_arg is None:
        design_mode = "order_from_cutoff"
        fc = filter_cutoff_arg
        order_is_recommended = True
        # 混叠约束
        if f_s > fc:
            val = 1.0 / (eps_s * eps_s) - 1.0
            order_raw_alias = math.log(val) / (2.0 * math.log(f_s / fc))
            min_order_alias = max(1, _ceil_tol(order_raw_alias))
        else:
            filter_feasible = False
            filter_reasons.append(
                f"截止频率 {fmt(fc)} Hz 不低于镜像频率 f_img = fs − f_max = {fmt(f_s)} Hz，"
                "阶数再高也无法把该镜像分量压到预算内"
            )
        # 带内衰减约束
        if fc > f_p * (1.0 + 1e-12):
            order_raw_pass = math.log(C_p) / (2.0 * math.log(f_p / fc))
            min_order_pass = max(0, _ceil_tol(order_raw_pass))
        elif abs(fc - f_p) <= 1e-12 * max(1.0, f_p):
            # 截止点恰在 f_max：幅值增益恒为 0.7071，衰减 29.29%
            if eps_p >= 1.0 - 1.0 / math.sqrt(2.0) - 1e-12:
                min_order_pass = 0
            else:
                filter_feasible = False
                filter_reasons.append(
                    f"截止频率等于 f_max（{fmt(f_p)} Hz）：Butterworth 在截止点衰减 29.29%，"
                    f"超过带内衰减预算 {fmt(passband_budget)}%，且与阶数无关"
                )
        else:
            # fc < f_max：带内衰减至少 29.29%，且阶数越高衰减越大，给出最高允许阶数
            if C_p > 1.0:
                order_upper_pass = int(math.floor(math.log(C_p) / (2.0 * math.log(f_p / fc)) + 1e-9))
                if order_upper_pass >= 1:
                    min_order_pass = 1
                    max_order_pass = order_upper_pass
                else:
                    filter_feasible = False
                    filter_reasons.append(
                        f"截止频率 {fmt(fc)} Hz 低于 f_max，带内衰减超过预算 {fmt(passband_budget)}%"
                    )
            else:
                filter_feasible = False
                filter_reasons.append(
                    f"截止频率 {fmt(fc)} Hz 低于 f_max，带内衰减至少 29.29%（超过预算 {fmt(passband_budget)}%）"
                )
        if filter_feasible and min_order_alias is not None:
            order = max(1, min_order_alias, min_order_pass or 0)
            if max_order_pass is not None and order > max_order_pass:
                filter_feasible = False
                filter_reasons.append(
                    f"混叠约束要求阶数 ≥ {order}，但带内衰减约束要求阶数 ≤ {max_order_pass}，在当前截止频率下无可行阶数"
                )
            elif max_order_pass is not None and order > max_order_pass:
                filter_feasible = False
        if not filter_feasible:
            order = None
    else:
        # 给定阶数（无论是否给截止频率），做实际校核
        design_mode = "evaluate_actual"
        order = filter_order_arg
        if filter_cutoff_arg is None:
            fc = f_p
            cutoff_defaulted = True
            warnings.append(
                f"未指定 --filter-cutoff：按 fc = f_max = {fmt(fc)} Hz 校核；"
                "Butterworth 在截止点恒定衰减 29.29%，如需满足更小带内衰减请显式给出更高的截止频率"
            )
        else:
            fc = filter_cutoff_arg
        # 同时给出在当前 fc 下的最小阶数参考
        if f_s > fc:
            order_raw_alias = math.log(1.0 / (eps_s * eps_s) - 1.0) / (2.0 * math.log(f_s / fc))
            min_order_alias = max(1, _ceil_tol(order_raw_alias))
        if fc > f_p * (1.0 + 1e-12):
            order_raw_pass = math.log(C_p) / (2.0 * math.log(f_p / fc))
            min_order_pass = max(0, _ceil_tol(order_raw_pass))
            order_upper_pass = None

    # 实际指标计算（order/fc 已知时）
    alias_error_pct: Optional[float] = None
    passband_droop_pct: Optional[float] = None
    actual_atten_db: Optional[float] = None
    meets_alias: Optional[bool] = None
    meets_passband: Optional[bool] = None
    alias_mag_val: Optional[float] = None
    passband_mag_val: Optional[float] = None
    if order is not None:
        alias_mag_val = _butter_mag(f_s, fc, order)
        passband_mag_val = _butter_mag(f_p, fc, order)
        alias_error_pct = alias_mag_val * 100.0
        passband_droop_pct = (1.0 - passband_mag_val) * 100.0
        actual_atten_db = (-20.0 * math.log10(alias_mag_val)) if alias_mag_val > 0 else None
        meets_alias = alias_error_pct <= alias_budget * (1.0 + 1e-9) + 1e-12
        meets_passband = passband_droop_pct <= passband_budget * (1.0 + 1e-9) + 1e-12
        if design_mode == "evaluate_actual":
            filter_feasible = bool(meets_alias and meets_passband)
        else:
            # 推荐设计模式理论上应满足，若因数值误差略超则按满足处理并提示
            if not (meets_alias and meets_passband):
                filter_reasons.append(
                    f"数值校核未通过：混叠误差 {fmt(alias_error_pct)}%（预算 {fmt(alias_budget)}%）、"
                    f"带内衰减 {fmt(passband_droop_pct)}%（预算 {fmt(passband_budget)}%）"
                )
    if fc > fs / 2.0:
        warnings.append(
            f"滤波器截止频率 {fmt(fc)} Hz 高于奈奎斯特频率 fs/2 = {fmt(fs / 2.0)} Hz："
            "fs/2 附近的信号分量可能无衰减地混叠进第一奈奎斯特区，建议提高采样率或降低截止频率"
        )
    if order is not None and order > 8:
        warnings.append(
            f"滤波器阶数 n={order} 较高（>8 阶）：模拟抗混叠滤波器实现困难，建议提高采样率（过采样）或采用模拟+数字混合滤波"
        )
    if meets_alias is False:
        warnings.append(
            f"当前滤波器混叠误差 {fmt(alias_error_pct)}% 超过混叠预算 {fmt(alias_budget)}%"
            + (f"，建议阶数至少为 {min_order_alias}" if min_order_alias else "")
        )
    if meets_passband is False:
        warnings.append(
            f"当前滤波器带内衰减 {fmt(passband_droop_pct)}% 超过带内预算 {fmt(passband_budget)}%"
            + (f"（当前截止频率下建议阶数至少为 {min_order_pass}）" if min_order_pass else "")
        )
    if not filter_feasible:
        for r in filter_reasons:
            warnings.append("滤波器设计不可行：" + r)

    # ADC / 量化
    adc_range = _opt_pos("--adc-range", getattr(args, "adc_range", None))
    adc_bits_arg = getattr(args, "adc_bits", None)
    if adc_bits_arg is not None and (adc_bits_arg < 1 or adc_bits_arg > 32):
        raise InputError(f"--adc-bits 必须在 1..32 之间，收到 {adc_bits_arg}")
    target_snr = _opt_pos("--target-snr-db", args.target_snr_db)
    quant_error = _opt_pos("--quant-error-pct", getattr(args, "quant_error_pct", None))
    quant_mode = getattr(args, "quant_error_mode", "max") or "max"
    if quant_mode not in ("max", "rms"):
        raise InputError(f"--quant-error-mode 只能是 max 或 rms，收到 {quant_mode}")
    adc_sinad = _opt_pos("--adc-sinad-db", getattr(args, "adc_sinad_db", None))

    min_bits_snr: Optional[int] = None
    if target_snr is not None:
        raw_bits_snr = (target_snr - 1.76) / 6.02
        min_bits_snr = max(1, _ceil_tol(raw_bits_snr)) if target_snr > 1.76 else 1
    min_bits_quant: Optional[int] = None
    if quant_error is not None:
        if quant_mode == "max":
            raw_bits_q = math.log2(50.0 / quant_error)
        else:
            raw_bits_q = math.log2(100.0 / (quant_error * math.sqrt(12.0)))
        min_bits_quant = max(1, _ceil_tol(raw_bits_q))
    if adc_bits_arg is None and min_bits_snr is None and min_bits_quant is None:
        raise InputError(
            "缺少 ADC 规格：必须提供 --adc-bits，或 --target-snr-db / --quant-error-pct 之一用于推算最小位数"
        )
    min_bits_candidates = [b for b in (min_bits_snr, min_bits_quant) if b is not None]
    recommended_min_bits = max(min_bits_candidates) if min_bits_candidates else None
    bits_used: Optional[int] = int(adc_bits_arg) if adc_bits_arg is not None else recommended_min_bits
    assert bits_used is not None
    adc_meets_min: Optional[bool] = None
    if recommended_min_bits is not None:
        adc_meets_min = bits_used >= recommended_min_bits

    q_pct_fs = 100.0 / (2.0 ** bits_used)
    quant_max_pct_fs = 50.0 / (2.0 ** bits_used)
    quant_rms_pct_fs = 100.0 / ((2.0 ** bits_used) * math.sqrt(12.0))
    ideal_snr_db = 6.02 * bits_used + 1.76
    enob_from_sinad = ((adc_sinad - 1.76) / 6.02) if adc_sinad is not None else None
    lsb_volts = (adc_range / (2.0 ** bits_used)) if adc_range is not None else None
    sensor_range = _opt_pos("--sensor-range", args.sensor_range)
    lsb_eng = (sensor_range / (2.0 ** bits_used)) if sensor_range is not None else None
    if enob_from_sinad is not None and bits_used - enob_from_sinad > 0.5:
        warnings.append(
            f"由 SINAD={fmt(adc_sinad)} dB 得 ENOB={fmt(enob_from_sinad, 3)} bit，"
            f"明显低于标称位数 {bits_used} bit（噪声/失真/INL 等导致有效位数下降）"
        )
    if adc_meets_min is False:
        warnings.append(f"ADC 位数 {bits_used} bit 低于要求的最小位数 {recommended_min_bits} bit")

    # 误差合成
    full_scale_items: List[Dict[str, Any]] = []
    sensor_accuracy = _opt_pos("--sensor-accuracy-pct", args.sensor_accuracy_pct, allow_zero=True)
    sensor_count = args.sensor_count if args.sensor_count is not None else 1
    if sensor_count < 1:
        raise InputError(f"--sensor-count 必须 ≥ 1，收到 {sensor_count}")
    sensor_combine = getattr(args, "sensor_combine", "sum") or "sum"
    if sensor_combine not in ("sum", "mean"):
        raise InputError(f"--sensor-combine 只能是 sum 或 mean，收到 {sensor_combine}")
    channels = args.channels if args.channels is not None else 1
    if channels < 1:
        raise InputError(f"--channels 必须 ≥ 1，收到 {channels}")
    if sensor_count > channels:
        warnings.append(f"传感器数量 {sensor_count} 大于通道数 {channels}，请确认通道分配/多路复用是否足够（本工具未评估）")
    if sensor_accuracy is not None:
        e_s = sensor_accuracy
        if sensor_combine == "sum":
            worst_s = sensor_count * e_s
            rss_s = math.sqrt(sensor_count) * e_s
            basis = f"{sensor_count} 个相同精度传感器输出相加：最坏同向 ×{sensor_count}，独立同分布 RSS ×√{sensor_count}"
        else:
            worst_s = e_s
            rss_s = e_s / math.sqrt(sensor_count)
            basis = f"{sensor_count} 个相同精度传感器取平均：最坏同向平均 ×1，独立同分布 RSS /√{sensor_count}"
        full_scale_items.append({
            "name": "sensor_accuracy",
            "worst_case_pct_fs": worst_s,
            "rss_pct_fs": rss_s,
            "basis": basis,
        })
    else:
        not_evaluated.append("传感器精度项：未提供 --sensor-accuracy-pct，误差合成未包含传感器项")
    full_scale_items.append({
        "name": "adc_quantization",
        "worst_case_pct_fs": quant_max_pct_fs,
        "rss_pct_fs": quant_rms_pct_fs,
        "basis": "最坏情况取 ±0.5 LSB 最大误差 100/2^(N+1) %FS；RSS 取均匀量化 RMS q/√12 = 100/(2^N·√12) %FS",
    })
    extra_sources = getattr(args, "error_source", None) or []
    for raw_src in extra_sources:
        if "=" not in raw_src:
            raise InputError(f"--error-source 需为 NAME=PCT 形式（PCT 为 %FS 误差限），收到 '{raw_src}'")
        src_name, src_val = raw_src.split("=", 1)
        src_name = src_name.strip()
        if not src_name:
            raise InputError(f"--error-source 的名称不能为空：'{raw_src}'")
        try:
            src_pct = float(src_val)
        except ValueError:
            raise InputError(f"--error-source 的数值非法：'{raw_src}'")
        if not math.isfinite(src_pct) or src_pct < 0:
            raise InputError(f"--error-source 的数值必须为 ≥0 有限数：'{raw_src}'")
        full_scale_items.append({
            "name": src_name,
            "worst_case_pct_fs": src_pct,
            "rss_pct_fs": src_pct,
            "basis": "用户附加误差源（按 %FS 误差限；最坏情况按上界，RSS 按同一限值独立合成）",
        })

    fs_worst = sum(it["worst_case_pct_fs"] for it in full_scale_items)
    fs_rss = math.sqrt(sum(it["rss_pct_fs"] ** 2 for it in full_scale_items))

    signal_items: List[Dict[str, Any]] = []
    if alias_error_pct is not None:
        signal_items.append({
            "name": "aliasing",
            "error_pct_of_signal": alias_error_pct,
            "basis": "给定/推荐滤波器在镜像频率 f_img 处的幅值衰减（最坏单频干扰）",
        })
    if passband_droop_pct is not None:
        signal_items.append({
            "name": "filter_passband_droop",
            "error_pct_of_signal": passband_droop_pct,
            "basis": "Butterworth 低通在 f_max 处的带内幅值衰减",
        })
    if alias_error_pct is None or passband_droop_pct is None:
        not_evaluated.append("混叠/带内衰减项：滤波器设计不可行或未确定阶数，总误差合成无法完成")
        signal_total_available = False
    else:
        signal_total_available = True

    signal_amplitude = _opt_pos("--signal-amplitude", args.signal_amplitude)
    if sensor_range is not None and signal_amplitude is not None:
        if signal_amplitude > sensor_range * (1.0 + 1e-12):
            warnings.append(
                f"信号幅值 {fmt(signal_amplitude)} 超过传感器满量程值 {fmt(sensor_range)}，存在削顶/饱和风险"
            )
        utilization = signal_amplitude / sensor_range * 100.0
        if utilization < 10.0:
            warnings.append(
                f"信号幅值仅占满量程的 {fmt(utilization, 3)}%（<10%），量化与 %FS 误差折算到信号上会被显著放大，建议换更小量程"
            )
    else:
        utilization = None

    total_composite: Dict[str, Any]
    conversion_available = sensor_range is not None and signal_amplitude is not None and signal_total_available
    if conversion_available:
        assert sensor_range is not None and signal_amplitude is not None
        scale = sensor_range / signal_amplitude
        worst_terms = [it["worst_case_pct_fs"] * scale for it in full_scale_items]
        rss_terms = [(it["rss_pct_fs"] * scale) ** 2 for it in full_scale_items]
        sig_worst = [it["error_pct_of_signal"] for it in signal_items]
        sig_rss = [it["error_pct_of_signal"] ** 2 for it in signal_items]
        total_worst = sum(worst_terms) + sum(sig_worst)
        total_rss = math.sqrt(sum(rss_terms) + sum(sig_rss))
        within_rss = total_rss <= amp_budget * (1.0 + 1e-9) + 1e-12
        within_worst = total_worst <= amp_budget * (1.0 + 1e-9) + 1e-12
        total_composite = {
            "available": True,
            "scale_fs_to_signal": scale,
            "note": "满量程误差项按 FS/信号幅值 折算为相对信号幅值误差，再与混叠、带内衰减项合成",
            "composite_rss_pct_of_signal": jnum(total_rss, 6),
            "composite_worst_case_pct_of_signal": jnum(total_worst, 6),
            "within_budget_rss": within_rss,
            "within_budget_worst_case": within_worst,
        }
        if not within_rss:
            warnings.append(
                f"总误差 RSS={fmt(total_rss)}%（相对信号幅值）超过允许幅值误差 {fmt(amp_budget)}%"
            )
        if not within_worst:
            warnings.append(
                f"总误差最坏情况={fmt(total_worst)}%（相对信号幅值）超过允许幅值误差 {fmt(amp_budget)}%"
            )
    else:
        missing = []
        if sensor_range is None:
            missing.append("--sensor-range")
        if signal_amplitude is None:
            missing.append("--signal-amplitude")
        if not signal_total_available:
            missing.append("有效的滤波器混叠/带内衰减结果")
        reason = "缺少 " + "、".join(missing) + "，无法把 %FS 误差与混叠/带内衰减换算成相对信号幅值并判预算"
        total_composite = {
            "available": False,
            "reason": reason,
            "composite_rss_pct_of_signal": None,
            "composite_worst_case_pct_of_signal": None,
            "within_budget_rss": None,
            "within_budget_worst_case": None,
        }
        not_evaluated.append("总误差相对信号幅值的合成与预算判定：" + reason)

    if sensor_range is None:
        not_evaluated.append("误差的工程单位换算：未提供 --sensor-range（满量程值）")
    if signal_amplitude is None:
        not_evaluated.append("信号占满量程比例与削顶检查：未提供 --signal-amplitude")

    assumptions.extend([
        "抗混叠滤波器按理想 Butterworth 低通幅频特性 |H(f)| = 1/sqrt(1+(f/fc)^(2n)) 估算；只考虑最低镜像频率 f_img = fs − f_max 处的最坏单频干扰分量（折叠到 f_max）",
        "带内衰减预算与混叠误差预算默认都取允许幅值误差（滤波器独占预算为保守设计）；可用 --alias-error-pct / --passband-error-pct 单独分摊",
        "推荐设计（未给 --filter-cutoff 与 --filter-order）采用经典 Butterworth 阶数公式：通带边界 f_p=f_max 允许衰减 A_p（由带内衰减预算换算），阻带边界 f_s=f_img 要求衰减 A_s（由混叠预算换算）",
        "ADC 量化按理想均匀量化：q = FS/2^N，最大误差 ±q/2 = FS/2^(N+1)，RMS 误差 q/√12；理想满幅正弦 SNR = 6.02N + 1.76 dB，ENOB = (SINAD − 1.76)/6.02",
        "假设传感器满量程输出经调理后与 ADC 输入满量程线性对应（增益匹配），因此传感器 %FS 可直接映射到量化 %FS；未提供 --sensor-range 时仅给相对 %FS 结果",
        "满量程值 FS（--sensor-range）按传感器可测幅值上限解释：±10 V 量程填 10、0–5 V 量程填 5；%FS 误差 = 百分比 × FS，换算相对信号误差时乘以 FS / 信号幅值",
        "误差合成最坏情况：各误差源上界线性相加（传感器按同向最坏；量化取最大误差）；RSS：各误差源按独立、同置信水平平方和开方（量化取均匀分布 RMS q/√12；附加源按其误差限值）",
        "多传感器合成 --sensor-count m：sum 表示 m 个相同传感器输出相加（最坏 ×m、RSS ×√m）；mean 表示取平均（最坏 ×1、RSS /√m）",
        "允许幅值误差 --amp-error-pct 相对被关注信号分量（f_max 附近）幅值；--snr-db 按噪声 RMS 与信号幅值比定义：等效幅值误差 = 100·10^(−SNR/20) %",
    ])
    not_evaluated.extend([
        "抗混叠滤波器相位非线性、群时延、阶跃响应与带内纹波（未建模；按理想 Butterworth 幅频平坦近似）",
        "ADC 的 INL/DNL、失调误差、增益误差、温漂、码字边界与时钟抖动（未建模，仅按理想均匀量化）",
        "多通道串扰、通道间同步误差、多路复用扫描建立时间（未评估）",
        "数字滤波/抽取滤波对混叠的进一步抑制与功耗/资源开销（未评估）",
        "传感器动态带宽、谐振、量程外饱和非线性与安装误差（未评估）",
        "实际信号频谱分布与滤波器真实阻带泄漏（未评估；只按最坏单频干扰估算）",
    ])

    # 建议
    recommendations: List[str] = []
    recommendations.append(
        f"最低采样率（奈奎斯特率）：2·f_max = {fmt(nyquist_rate)} Hz；按保护系数 k={fmt(k)} 的最低采样率 = {fmt(fs_min)} Hz"
    )
    if k < 1.28:
        recommendations.append(f"FFT 频谱分析建议 fs ≥ 2.56·f_max = {fmt(2.56 * f_max)} Hz")
    if k < 2.5:
        recommendations.append(f"时域波形重建建议 fs ≥ 5~10·f_max = {fmt(5 * f_max)} ~ {fmt(10 * f_max)} Hz")
    if order is not None:
        recommendations.append(
            f"抗混叠 Butterworth 低通建议：截止频率 fc ≈ {fmt(fc, 6)} Hz，阶数 n = {order}"
            + ("（按既有截止频率推荐的最小阶数）" if design_mode == "order_from_cutoff" else "")
        )
    elif not filter_feasible:
        recommendations.append(
            "当前滤波器参数下预算不可行：请提高采样率（增大 f_img）、提高截止频率（不超过 f_img）或放宽混叠/带内预算"
        )
    recommendations.append(
        f"ADC 分辨率：{'至少 ' + str(recommended_min_bits) + ' bit' if recommended_min_bits is not None else '未指定要求'}；"
        f"按 {bits_used} bit 计算理想 SNR ≈ {fmt(ideal_snr_db, 2)} dB、量化步长 {fmt(q_pct_fs, 5)} %FS"
    )
    recommendations.append(
        "工程上建议为 ADC 选型预留 1~2 bit 余量并参考器件 SINAD/ENOB（而非仅标称位数）；若传感器占满量程不足可换小量程"
    )
    recommendations.append(
        "误差预算分配：先明确传感器精度/量化/混叠/带内衰减各自占比，再用 RSS 评估典型总误差、最坏情况评估极限；"
        "RSS 合成要求各误差源相互独立且无共同系统偏置"
    )

    units = {
        "frequency": "Hz",
        "sampling_rate": "Hz",
        "filter_cutoff": "Hz",
        "filter_order": "阶",
        "adc_bits": "bit",
        "quantization": "%FS",
        "sensor_range": "工程单位或 V（满量程幅值上限）",
        "sensor_amplitude": "工程单位或 V（信号峰值）",
        "error": "%FS 或 %（相对信号幅值，字段名注明）",
        "snr": "dB",
    }

    inputs_echo: Dict[str, Any] = {
        "f_max_hz": jnum(f_max, 9),
        "amp_error_pct": jnum(args.amp_error_pct, 9),
        "snr_db": jnum(args.snr_db, 9),
        "protection_factor": jnum(k, 9),
        "sampling_rate_hz_input": jnum(args.sampling_rate, 9),
        "sampling_rate_used_hz": jnum(fs, 9),
        "sampling_rate_source": fs_source,
        "filter_cutoff_hz_input": jnum(filter_cutoff_arg, 9),
        "filter_order_input": filter_order_arg,
        "alias_error_pct_input": jnum(args.alias_error_pct, 9),
        "passband_error_pct_input": jnum(args.passband_error_pct, 9),
        "adc_bits_input": adc_bits_arg,
        "adc_range_input": jnum(adc_range, 9),
        "adc_sinad_db_input": jnum(adc_sinad, 9),
        "target_snr_db_input": jnum(target_snr, 9),
        "quant_error_pct_input": jnum(quant_error, 9),
        "quant_error_mode": quant_mode,
        "sensor_range": jnum(sensor_range, 9),
        "signal_amplitude": jnum(signal_amplitude, 9),
        "sensor_accuracy_pct_fs": jnum(sensor_accuracy, 9),
        "sensor_count": sensor_count,
        "sensor_combine": sensor_combine,
        "channels": channels,
        "error_sources": list(extra_sources),
    }

    result: Dict[str, Any] = {
        "schema": "test-control-calc/acquisition-plan/v1",
        "tool": TOOL_NAME,
        "version": TOOL_VERSION,
        "command": "acquisition-plan",
        "model": "simplified-sampling-filter-quantization-error-budget",
        "disclaimer": DISCLAIMER,
        "metadata": {"generated_at": _utc_now()},
        "inputs": inputs_echo,
        "units": units,
        "sampling": {
            "f_max_hz": jnum(f_max, 9),
            "nyquist_rate_hz": jnum(nyquist_rate, 9),
            "protection_factor": jnum(k, 9),
            "min_sampling_rate_hz": jnum(fs_min, 9),
            "sampling_rate_hz": jnum(fs, 9),
            "sampling_rate_source": fs_source,
            "samples_per_fmax_period": jnum(fs / f_max, 9),
            "image_frequency_hz": jnum(f_s, 9),
            "formula": "fs_min = 2 · f_max · k；最低镜像频率 f_img = fs − f_max（折叠到 f_max）",
        },
        "anti_aliasing_filter": {
            "design_mode": design_mode,
            "type": "butterworth_lowpass",
            "response_formula": "|H(f)| = 1 / sqrt(1 + (f / fc)^(2n))",
            "passband_edge_hz": jnum(f_p, 9),
            "stopband_edge_hz": jnum(f_s, 9),
            "cutoff_hz": jnum(fc, 9),
            "cutoff_defaulted": cutoff_defaulted,
            "order": order,
            "order_is_recommended": order_is_recommended,
            "order_raw_design": jnum(order_raw_design, 9),
            "min_order_for_alias": min_order_alias,
            "min_order_for_passband": min_order_pass,
            "max_order_for_passband": order_upper_pass,
            "order_raw_alias": jnum(order_raw_alias, 9),
            "order_raw_passband": jnum(order_raw_pass, 9),
            "alias_budget_pct": jnum(alias_budget, 9),
            "passband_budget_pct": jnum(passband_budget, 9),
            "required_stopband_attenuation_db": jnum(A_s_db, 9),
            "required_passband_attenuation_db": jnum(A_p_db, 9),
            "actual_attenuation_db_at_stopband": jnum(actual_atten_db, 9),
            "alias_error_pct": jnum(alias_error_pct, 9),
            "passband_droop_pct": jnum(passband_droop_pct, 9),
            "meets_alias_budget": meets_alias,
            "meets_passband_budget": meets_passband,
            "feasible": bool(filter_feasible and order is not None),
            "infeasible_reasons": filter_reasons,
        },
        "adc": {
            "bits_used": bits_used,
            "bits_input": adc_bits_arg,
            "recommended_min_bits": recommended_min_bits,
            "min_bits_for_snr": min_bits_snr,
            "min_bits_for_quant_error": min_bits_quant,
            "quant_error_mode": quant_mode,
            "meets_min_bits": adc_meets_min,
            "lsb_pct_fs": jnum(q_pct_fs, 9),
            "quantization_max_error_pct_fs": jnum(quant_max_pct_fs, 9),
            "quantization_rms_error_pct_fs": jnum(quant_rms_pct_fs, 9),
            "ideal_snr_db": jnum(ideal_snr_db, 9),
            "enob_from_sinad": jnum(enob_from_sinad, 9),
            "lsb_volts": jnum(lsb_volts, 9),
            "lsb_engineering_units": jnum(lsb_eng, 9),
            "formulas": {
                "lsb": "q = FS / 2^N",
                "max_error": "|e_q|max = q / 2 → 100 / 2^(N+1) %FS",
                "rms_error": "e_q,rms = q / sqrt(12) → 100 / (2^N · sqrt(12)) %FS",
                "ideal_snr_db": "SNR_ideal = 6.02·N + 1.76 dB（满幅正弦）",
                "enob": "ENOB = (SINAD − 1.76) / 6.02",
                "min_bits_for_snr": "N ≥ (SNR − 1.76) / 6.02 向上取整",
                "min_bits_for_quant_max": "N ≥ log2(50 / ε_max%)",
                "min_bits_for_quant_rms": "N ≥ log2(100 / (ε_rms% · sqrt(12)))",
            },
        },
        "error_budget": {
            "amplitude_error_budget_pct": jnum(amp_budget, 9),
            "amplitude_error_budget_source": budget_source,
            "snr_db_input": jnum(snr_db, 9),
            "snr_equivalent_amplitude_error_pct": jnum(100.0 * 10.0 ** (-snr_db / 20.0), 9) if snr_db is not None else None,
            "alias_budget_pct": jnum(alias_budget, 9),
            "passband_budget_pct": jnum(passband_budget, 9),
            "full_scale_items": [
                {
                    "name": it["name"],
                    "worst_case_pct_fs": jnum(it["worst_case_pct_fs"], 9),
                    "rss_pct_fs": jnum(it["rss_pct_fs"], 9),
                    "basis": it["basis"],
                }
                for it in full_scale_items
            ],
            "full_scale_composite": {
                "worst_case_pct_fs": jnum(fs_worst, 9),
                "rss_pct_fs": jnum(fs_rss, 9),
                "worst_case_engineering_units": jnum(fs_worst / 100.0 * sensor_range, 9) if sensor_range is not None else None,
                "rss_engineering_units": jnum(fs_rss / 100.0 * sensor_range, 9) if sensor_range is not None else None,
                "formulas": "worst_case = Σ 各源上界；RSS = sqrt(Σ 各源²)",
            },
            "signal_relative_items": [
                {
                    "name": it["name"],
                    "error_pct_of_signal": jnum(it["error_pct_of_signal"], 9),
                    "basis": it["basis"],
                }
                for it in signal_items
            ],
            "signal_amplitude": jnum(signal_amplitude, 9),
            "sensor_range": jnum(sensor_range, 9),
            "full_scale_utilization_pct": jnum(utilization, 9),
            "total_composite": total_composite,
        },
        "recommendations": recommendations,
        "assumptions": assumptions,
        "warnings": warnings,
        "not_evaluated": not_evaluated,
    }
    md = _render_acquisition_md(result)
    return result, md


def _render_acquisition_md(res: Dict[str, Any]) -> str:
    s = res["sampling"]
    flt = res["anti_aliasing_filter"]
    adc = res["adc"]
    eb = res["error_budget"]
    inp = res["inputs"]
    L: List[str] = []
    L.append("# 采集系统参数核算报告（test-control-calc / acquisition-plan）")
    L.append("")
    L.append(f"- 工具版本：{res['tool']} {res['version']}　生成时间（UTC）：{res['metadata']['generated_at']}")
    L.append(f"- 声明：{res['disclaimer']}")
    L.append("")
    L.append("## 1. 输入回显")
    L.append("")
    L.append("| 参数 | 值 | 单位/说明 |")
    L.append("|---|---|---|")
    L.append(f"| 信号最高频率 f_max | {fmt(inp['f_max_hz'])} | Hz |")
    L.append(f"| 允许幅值误差 / 信噪比 | {fmt(inp['amp_error_pct'])} % / {fmt(inp['snr_db'])} dB | 二选一或同时给出 |")
    L.append(f"| 保护系数 k | {fmt(inp['protection_factor'])} | fs_min = 2·f_max·k |")
    L.append(f"| 采样率（输入 / 采用） | {fmt(inp['sampling_rate_hz_input'])} / {fmt(inp['sampling_rate_used_hz'])} | Hz；来源：{inp['sampling_rate_source']} |")
    L.append(f"| 滤波器截止 / 阶数（输入） | {fmt(inp['filter_cutoff_hz_input'])} / {fmt(inp['filter_order_input'])} | Hz / 阶 |")
    L.append(f"| ADC 位数 / SINAD（输入） | {fmt(inp['adc_bits_input'])} / {fmt(inp['adc_sinad_db_input'])} | bit / dB |")
    L.append(f"| 目标 SNR / 量化误差（输入） | {fmt(inp['target_snr_db_input'])} / {fmt(inp['quant_error_pct_input'])} | dB / %FS（模式 {inp['quant_error_mode']}） |")
    L.append(f"| 传感器满量程值 / 精度 | {fmt(inp['sensor_range'])} / {fmt(inp['sensor_accuracy_pct_fs'])} | 工程单位 / %FS |")
    L.append(f"| 传感器数量 / 合成方式 / 通道数 | {inp['sensor_count']} / {inp['sensor_combine']} / {inp['channels']} | - |")
    L.append(f"| 信号幅值 | {fmt(inp['signal_amplitude'])} | 工程单位（峰值） |")
    if inp["error_sources"]:
        L.append(f"| 附加误差源 | {', '.join(inp['error_sources'])} | NAME=%FS |")
    L.append("")
    L.append("## 2. 采样率需求")
    L.append("")
    L.append("| 项目 | 数值 | 单位 |")
    L.append("|---|---|---|")
    L.append(f"| 奈奎斯特率 2·f_max | {fmt(s['nyquist_rate_hz'])} | Hz |")
    L.append(f"| 按保护系数 k 的最低采样率 | {fmt(s['min_sampling_rate_hz'])} | Hz |")
    L.append(f"| 采用采样率 | {fmt(s['sampling_rate_hz'])} | Hz |")
    L.append(f"| 每 f_max 周期采样点数 | {fmt(s['samples_per_fmax_period'])} | 点 |")
    L.append(f"| 最低镜像频率 f_img | {fmt(s['image_frequency_hz'])} | Hz |")
    L.append(f"- 公式：{s['formula']}")
    L.append("")
    L.append("## 3. 抗混叠滤波器（理想 Butterworth 低通）")
    L.append("")
    L.append(f"- 设计模式：{flt['design_mode']}；{flt['response_formula']}")
    L.append(f"- 通带边界 f_p = {fmt(flt['passband_edge_hz'])} Hz，阻带边界 f_s = f_img = {fmt(flt['stopband_edge_hz'])} Hz")
    L.append("")
    L.append("| 项目 | 数值 | 单位 |")
    L.append("|---|---|---|")
    L.append(f"| 截止频率 fc | {fmt(flt['cutoff_hz'], 6)} | Hz |")
    L.append(f"| 阶数 n（推荐/采用） | {fmt(flt['order'])} | 阶 |")
    L.append(f"| 混叠预算 / 带内衰减预算 | {fmt(flt['alias_budget_pct'])} / {fmt(flt['passband_budget_pct'])} | % |")
    L.append(f"| 要求阻带衰减 A_s / 阻带要求 A_p | {fmt(flt['required_stopband_attenuation_db'])} / {fmt(flt['required_passband_attenuation_db'])} | dB |")
    L.append(f"| 实际阻带衰减（f_img 处） | {fmt(flt['actual_attenuation_db_at_stopband'])} | dB |")
    L.append(f"| 实际混叠误差 / 带内衰减 | {fmt(flt['alias_error_pct'])} / {fmt(flt['passband_droop_pct'])} | % |")
    L.append(f"| 满足混叠预算 / 带内预算 | {_fmt_bool_or_na(flt['meets_alias_budget'])} / {_fmt_bool_or_na(flt['meets_passband_budget'])} | - |")
    L.append(f"| 设计可行 | {_fmt_bool_or_na(flt['feasible'])} | - |")
    if flt["min_order_for_alias"] is not None or flt["min_order_for_passband"] is not None:
        L.append(
            f"| 分项最小阶数（混叠 / 带内） | {fmt(flt['min_order_for_alias'])} / {fmt(flt['min_order_for_passband'])} | 阶 |"
        )
    L.append("")
    L.append("## 4. ADC 分辨率与量化")
    L.append("")
    L.append("| 项目 | 数值 | 单位 |")
    L.append("|---|---|---|")
    L.append(f"| 采用位数 N | {fmt(adc['bits_used'])} | bit |")
    L.append(f"| 推荐最小位数 | {fmt(adc['recommended_min_bits'])} | bit |")
    L.append(f"| 按 SNR 推最小位数 / 按量化误差推最小位数 | {fmt(adc['min_bits_for_snr'])} / {fmt(adc['min_bits_for_quant_error'])} | bit |")
    L.append(f"| 量化步长 q | {fmt(adc['lsb_pct_fs'], 6)} | %FS |")
    L.append(f"| 量化最大误差（±q/2） | {fmt(adc['quantization_max_error_pct_fs'], 6)} | %FS |")
    L.append(f"| 量化 RMS 误差（q/√12） | {fmt(adc['quantization_rms_error_pct_fs'], 6)} | %FS |")
    L.append(f"| 理想 SNR（满幅正弦） | {fmt(adc['ideal_snr_db'], 3)} | dB |")
    L.append(f"| ENOB（由 SINAD） | {fmt(adc['enob_from_sinad'], 3)} | bit |")
    L.append(f"| 量化步长（电压 / 工程单位） | {fmt(adc['lsb_volts'])} / {fmt(adc['lsb_engineering_units'])} | V / 工程单位 |")
    L.append("")
    L.append("## 5. 误差合成（RSS 与最坏情况）")
    L.append("")
    L.append(f"- 允许幅值误差预算：{fmt(eb['amplitude_error_budget_pct'])} %（来源：{eb['amplitude_error_budget_source']}）")
    L.append(f"- 混叠预算 / 带内预算：{fmt(eb['alias_budget_pct'])} % / {fmt(eb['passband_budget_pct'])} %")
    L.append("")
    L.append("### 5.1 满量程误差项（%FS）")
    L.append("")
    L.append("| 误差源 | 最坏情况 %FS | RSS %FS | 说明 |")
    L.append("|---|---|---|---|")
    for it in eb["full_scale_items"]:
        L.append(
            f"| {it['name']} | {fmt(it['worst_case_pct_fs'], 6)} | {fmt(it['rss_pct_fs'], 6)} | {it['basis']} |"
        )
    fc = eb["full_scale_composite"]
    L.append("")
    L.append(f"- 满量程合成：最坏情况 **{fmt(fc['worst_case_pct_fs'], 6)} %FS**，RSS **{fmt(fc['rss_pct_fs'], 6)} %FS**")
    if fc["worst_case_engineering_units"] is not None:
        L.append(
            f"- 换算到工程单位：最坏情况 {fmt(fc['worst_case_engineering_units'])}，RSS {fmt(fc['rss_engineering_units'])}"
        )
    L.append("")
    L.append("### 5.2 相对信号幅值误差项")
    L.append("")
    if eb["signal_relative_items"]:
        L.append("| 误差源 | 误差 %（相对信号幅值） | 说明 |")
        L.append("|---|---|---|")
        for it in eb["signal_relative_items"]:
            L.append(f"| {it['name']} | {fmt(it['error_pct_of_signal'], 6)} | {it['basis']} |")
    else:
        L.append("- 无（滤波器设计不可行或未确定）")
    L.append("")
    tc = eb["total_composite"]
    if tc["available"]:
        L.append(
            f"- 总合成误差（相对信号幅值）：RSS **{fmt(tc['composite_rss_pct_of_signal'], 6)} %**，"
            f"最坏情况 **{fmt(tc['composite_worst_case_pct_of_signal'], 6)} %**"
        )
        L.append(
            f"- 是否在允许幅值误差 {fmt(eb['amplitude_error_budget_pct'])} % 内：RSS {_fmt_bool_or_na(tc['within_budget_rss'])}，"
            f"最坏情况 {_fmt_bool_or_na(tc['within_budget_worst_case'])}"
        )
    else:
        L.append(f"- 总合成误差：未判定（{tc['reason']}）")
    if eb["full_scale_utilization_pct"] is not None:
        L.append(f"- 信号占满量程比例：{fmt(eb['full_scale_utilization_pct'], 3)} %")
    L.append("")
    L.append("## 6. 建议设置")
    L.append("")
    for r in res["recommendations"]:
        L.append(f"- {r}")
    L.append("")
    L.append("## 7. 假设与简化")
    L.append("")
    for a in res["assumptions"]:
        L.append(f"- {a}")
    L.append("")
    L.append("## 8. 风险提示 / 警告")
    L.append("")
    if res["warnings"]:
        for w in res["warnings"]:
            L.append(f"- {w}")
    else:
        L.append("- 无")
    L.append("")
    L.append("## 9. 未评估项")
    L.append("")
    for n in res["not_evaluated"]:
        L.append(f"- {n}")
    L.append("")
    L.append("## 10. 免责声明")
    L.append("")
    L.append(res["disclaimer"])
    return "\n".join(L)


# ---------------------------------------------------------------------------
# 多项式、求根、矩阵工具
# ---------------------------------------------------------------------------
def _poly_trim(c: Sequence[float]) -> Tuple[List[float], int]:
    """去掉高次项的精确 0，返回 (裁剪后系数, 去掉个数)。"""
    out = list(c)
    removed = 0
    while len(out) > 1 and out[-1] == 0.0:
        out.pop()
        removed += 1
    return out, removed


def _poly_add(a: Sequence[float], b: Sequence[float]) -> List[float]:
    n = max(len(a), len(b))
    out = [0.0] * n
    for i in range(n):
        if i < len(a):
            out[i] += a[i]
        if i < len(b):
            out[i] += b[i]
    return out


def _poly_mul(a: Sequence[float], b: Sequence[float]) -> List[float]:
    out = [0.0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def _poly_eval(c: Sequence[float], x: complex) -> complex:
    acc = 0j
    for a in reversed(c):
        acc = acc * x + a
    return acc


def _poly_roots(coeffs: Sequence[float]) -> Tuple[List[complex], bool]:
    """Durand–Kerner 数值求根（升幂系数）。返回 (根列表, 是否收敛)。"""
    c = [float(v) for v in coeffs]
    if not c:
        return [], True
    while len(c) > 1 and c[-1] == 0.0:
        c.pop()
    roots_zero: List[complex] = []
    while len(c) > 1 and c[0] == 0.0:
        roots_zero.append(0j)
        c = c[1:]
    n = len(c) - 1
    if n <= 0:
        return roots_zero, True
    lead = c[-1]
    if lead == 0.0 or not math.isfinite(lead):
        return roots_zero, False
    a = [v / lead for v in c]  # 升幂首一多项式
    # Cauchy 半径上界：1 + max |a_i|
    radius = 1.0 + max(abs(v) for v in a[:-1])
    if not math.isfinite(radius) or radius <= 0:
        radius = 1.0
    base = complex(0.4, 0.9)
    z = [base ** k * radius for k in range(n)]
    # 若初值恰好重合则轻微扰动
    for k in range(n):
        z[k] += complex(1e-12 * (k + 1), 1e-12 * (k + 2)) * max(1.0, radius * 1e-3)

    def _p(x: complex) -> complex:
        return _poly_eval(a, x)

    def _dp(x: complex) -> complex:
        if n <= 0:
            return 0j
        acc = 0j
        for k in range(n, 0, -1):
            acc = acc * x + k * a[k]
        return acc

    tol = 1e-13 * max(1.0, radius)
    converged = False
    for _ in range(2500):
        max_delta = 0.0
        new_z = []
        for i in range(n):
            p = _p(z[i])
            denom = 1.0 + 0j
            for j in range(n):
                if i != j:
                    denom *= (z[i] - z[j])
            if abs(denom) < 1e-300:
                denom = complex(1e-300, 1e-300)
            delta = p / denom
            new_z.append(z[i] - delta)
            if abs(delta) > max_delta:
                max_delta = abs(delta)
        z = new_z
        if max_delta <= tol:
            converged = True
            break
    # Newton 精修并检查残差
    for i in range(n):
        for _ in range(4):
            p = _p(z[i])
            dp = _dp(z[i])
            if abs(dp) < 1e-300:
                break
            delta = p / dp
            if not (math.isfinite(delta.real) and math.isfinite(delta.imag)):
                break
            z[i] -= delta
            if abs(delta) <= tol * 1e-2:
                break
    # 残差检查（相对）
    scale = max(1.0, max(abs(v) for v in a))
    max_res = 0.0
    for r in z:
        res = abs(_p(r))
        if res > max_res:
            max_res = res
    if max_res > 1e-6 * scale * max(1.0, radius ** n if n <= 6 else 1e6):
        converged = False
    return roots_zero + z, converged


def _mat_identity(n: int) -> List[List[float]]:
    return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]


def _mat_mul(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    n = len(A)
    m = len(B[0]) if B else 0
    k = len(B)
    out = [[0.0] * m for _ in range(n)]
    for i in range(n):
        row = A[i]
        oi = out[i]
        for p in range(k):
            aip = row[p]
            if aip == 0.0:
                continue
            bp = B[p]
            for j in range(m):
                oi[j] += aip * bp[j]
    return out


def _mat_add(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def _mat_expm(M: List[List[float]]) -> List[List[float]]:
    """矩阵指数（缩放平方 + Taylor 级数），纯 Python 实现。"""
    n = len(M)
    if n == 0:
        return []
    norm = max(sum(abs(v) for v in row) for row in M)
    if norm == 0.0:
        return _mat_identity(n)
    s = max(0, int(math.ceil(math.log2(norm))) + 1)
    scale = 2.0 ** s
    A = [[M[i][j] / scale for j in range(n)] for i in range(n)]
    result = _mat_identity(n)
    term = _mat_identity(n)
    for k in range(1, 28):
        term = _mat_mul(term, A)
        inv = 1.0 / k
        term = [[v * inv for v in row] for row in term]
        result = _mat_add(result, term)
        max_term = max(max(abs(v) for v in row) for row in term)
        if max_term < 1e-17:
            break
    for _ in range(s):
        result = _mat_mul(result, result)
    return result


def _roots_to_json(roots: Sequence[complex]) -> List[Dict[str, float]]:
    if not roots:
        return []
    max_mag = max(1.0, max(abs(r) for r in roots))
    im_tol = 1e-8 * max_mag
    arr = []
    for r in roots:
        re_v = 0.0 if abs(r.real) < 1e-12 * max_mag else r.real
        im_v = 0.0 if abs(r.imag) < im_tol else r.imag
        arr.append({"re": jnum(re_v, 8), "im": jnum(im_v, 8)})
    arr.sort(key=lambda d: (d["re"], d["im"]))
    return arr


# ---------------------------------------------------------------------------
# 控制系统频域分析（control-frequency）
# ---------------------------------------------------------------------------
def _fmt_coeff_list(c: Sequence[float]) -> str:
    return ", ".join(fmt(v, 6) for v in c)


class TransferSystem:
    def __init__(self, num: List[float], den: List[float], delay: float, model: str,
                 model_params: Dict[str, Any]):
        self.num = num
        self.den = den
        self.delay = delay
        self.model = model
        self.model_params = model_params
        self.poles, conv_p = _poly_roots(den)
        self.zeros, conv_z = _poly_roots(num)
        self.roots_converged = bool(conv_p and conv_z)
        self._gen_phase_table: Optional[Dict[str, Any]] = None

    # --- 数值评估 ---
    def eval_rational(self, omega: float) -> Optional[complex]:
        s = complex(0.0, omega)
        try:
            nv = _poly_eval(self.num, s)
            dv = _poly_eval(self.den, s)
        except (OverflowError, ValueError):
            return None
        if not (math.isfinite(nv.real) and math.isfinite(nv.imag)):
            return None
        if not (math.isfinite(dv.real) and math.isfinite(dv.imag)):
            return None
        if dv.real == 0.0 and dv.imag == 0.0:
            return None
        try:
            return nv / dv
        except ZeroDivisionError:
            return None

    def eval_G(self, omega: float) -> Optional[complex]:
        g = self.eval_rational(omega)
        if g is None:
            return None
        if self.delay > 0.0:
            arg = -omega * self.delay
            if abs(arg) > 1e300:
                return None
            g *= complex(math.cos(arg), math.sin(arg))
        return g

    # --- 连续相位表（仅对有理部分展开，延时相位单独精确减 −ωT） ---
    def build_phase_table(self, w_lo: float, w_hi: float, n: int = 2001) -> None:
        w_lo = max(1e-15, w_lo)
        w_hi = max(w_lo * (1.0 + 1e-9), w_hi)
        grid = _log_grid(w_lo, w_hi, n)
        raw: List[Optional[float]] = []
        for w in grid:
            v = self.eval_rational(w)
            raw.append(None if v is None else cmath.phase(v))
        unwrapped: List[Optional[float]] = [None] * len(grid)
        prev_raw: Optional[float] = None
        prev_un: Optional[float] = None
        for i, p in enumerate(raw):
            if p is None:
                continue
            if prev_raw is None:
                unwrapped[i] = p
                prev_raw = p
                prev_un = p
            else:
                d = p - prev_raw
                d = (d + math.pi) % (2.0 * math.pi) - math.pi
                cur = (prev_un if prev_un is not None else p) + d
                unwrapped[i] = cur
                prev_raw = p
                prev_un = cur
        self._gen_phase_table = {
            "w_lo": w_lo, "w_hi": w_hi, "n": n, "grid": grid, "unwrapped": unwrapped
        }

    def rational_phase_rad(self, omega: float) -> Optional[float]:
        v = self.eval_rational(omega)
        if v is None:
            return None
        raw = cmath.phase(v)
        table = self._gen_phase_table
        if table is None:
            return raw
        w_lo = table["w_lo"]
        w_hi = table["w_hi"]
        n = table["n"]
        unw: List[Optional[float]] = table["unwrapped"]
        if omega <= 0:
            ref = next((x for x in unw if x is not None), raw)
            k = round((ref - raw) / (2.0 * math.pi))
            return raw + 2.0 * math.pi * k
        pos = (math.log(omega) - math.log(w_lo)) / (math.log(w_hi) - math.log(w_lo)) * (n - 1)
        if pos <= 0:
            ref = unw[0]
            if ref is None:
                ref = next((x for x in unw if x is not None), raw)
        elif pos >= n - 1:
            ref = unw[-1]
            if ref is None:
                ref = next((x for x in reversed(unw) if x is not None), raw)
        else:
            i0 = int(math.floor(pos))
            frac = pos - i0
            a = unw[i0]
            b = unw[i0 + 1]
            if a is not None and b is not None:
                ref = a * (1.0 - frac) + b * frac
            elif a is not None:
                ref = a
            elif b is not None:
                ref = b
            else:
                ref = raw
        k = round((ref - raw) / (2.0 * math.pi))
        return raw + 2.0 * math.pi * k

    def phase_rad(self, omega: float) -> Optional[float]:
        phi = self.rational_phase_rad(omega)
        if phi is None:
            return None
        return phi - omega * self.delay


def _log_grid(a: float, b: float, n: int) -> List[float]:
    if n <= 1:
        return [a]
    ratio = b / a
    return [a * (ratio ** (i / (n - 1))) for i in range(n)]


def _bisect_root(func, a: float, b: float, fa: Optional[float] = None, fb: Optional[float] = None,
                 rel_tol: float = 1e-12, max_iter: int = 120) -> float:
    if fa is None:
        fa = func(a)
    if fb is None:
        fb = func(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        fm = func(mid)
        if fm is None:
            return mid
        if abs(b - a) <= rel_tol * max(1.0, abs(mid)):
            return mid
        if fm == 0.0:
            return mid
        if (fa < 0) == (fm < 0):
            a, fa = mid, fm
        else:
            b, fb = mid, fm
    return 0.5 * (a + b)


def _magnitude_abs(sys_obj: TransferSystem, omega: float) -> Optional[float]:
    g = sys_obj.eval_G(omega)
    if g is None:
        return None
    m = abs(g)
    return m if math.isfinite(m) else None


def _closed_loop_T(sys_obj: TransferSystem, omega: float) -> Optional[complex]:
    g = sys_obj.eval_G(omega)
    if g is None:
        return None
    den = 1.0 + g
    if abs(den) < 1e-300 or not (math.isfinite(den.real) and math.isfinite(den.imag)):
        return None
    try:
        t = g / den
    except (ZeroDivisionError, OverflowError):
        return None
    if not (math.isfinite(t.real) and math.isfinite(t.imag)):
        return None
    return t


def _find_search_bounds(sys_obj: TransferSystem, warnings: List[str]) -> Tuple[float, float]:
    radii = [abs(p) for p in sys_obj.poles if abs(p) > 1e-12]
    radii += [abs(z) for z in sys_obj.zeros if abs(z) > 1e-12]
    if sys_obj.delay > 0:
        radii.append(1.0 / sys_obj.delay)
    if radii:
        lo_ref = min(radii)
        hi_ref = max(radii)
    else:
        lo_ref = 1.0
        hi_ref = 1.0
    wmin = max(1e-12, lo_ref / 1000.0)
    wmax = max(1e3, hi_ref * 1000.0)
    if sys_obj.delay > 0:
        # 限制最高角频率使延时相位跨度可控（θ·ω ≤ 300 rad，约 47 个周期）
        wmax = min(wmax, 300.0 / sys_obj.delay)
        if wmax < wmin * 10.0:
            wmax = wmin * 10.0

    # 纯比例/恒定幅值系统（无动态极点零点）不存在增益穿越，不做无意义的频段扩展
    constant_magnitude = (not sys_obj.poles and not sys_obj.zeros)

    # 低端自适应扩展：积分型对象或极小增益时，确保低频端 |G| < 1
    g_low = _magnitude_abs(sys_obj, wmin)
    extend_low = 0
    while (
        not constant_magnitude
        and g_low is not None
        and g_low >= 1.0
        and wmin > 1e-12
        and extend_low < 6
    ):
        wmin = max(1e-12, wmin * 1e-2)
        if wmin <= 1e-12:
            break
        g_low = _magnitude_abs(sys_obj, wmin)
        extend_low += 1

    # 高端自适应扩展：无延时且高频增益仍 ≥ 1 时扩展，避免漏掉增益穿越
    g_high = _magnitude_abs(sys_obj, wmax)
    extend_high = 0
    if sys_obj.delay == 0.0:
        while (
            not constant_magnitude
            and g_high is not None
            and g_high >= 1.0
            and wmax < 1e14
            and extend_high < 4
        ):
            wmax *= 100.0
            g_high = _magnitude_abs(sys_obj, wmax)
            extend_high += 1
    else:
        if g_high is not None and g_high >= 1.0:
            warnings.append(
                f"在含延时系统的频率搜索上限 {fmt(wmax / (2 * math.pi))} Hz 处开环增益仍 ≥ 0 dB，"
                "更高的增益穿越/相位穿越可能未被覆盖（延时系统搜索范围受 θ·ω 上限约束）"
            )
    return wmin, wmax


def _scan_crossovers(sys_obj: TransferSystem, wmin: float, wmax: float,
                     warnings: List[str]) -> Tuple[List[float], List[float], Dict[str, Any]]:
    """频率扫描寻找 |G|=1（增益穿越）与 Im(G)=0 且 Re(G)<0（相位穿越），二分精修。"""
    radii = [abs(p) for p in sys_obj.poles if abs(p) > 1e-12]
    radii += [abs(z) for z in sys_obj.zeros if abs(z) > 1e-12]
    if sys_obj.delay > 0:
        radii.append(1.0 / sys_obj.delay)
    deg_bound = max(1, len(sys_obj.poles) + len(sys_obj.zeros))
    n_base = 3000
    if sys_obj.delay > 0:
        ln_ratio = math.log(max(1.0 + 1e-9, wmax / wmin))
        est = sys_obj.delay * wmax * ln_ratio / 0.5
        n_scan = max(n_base, int(math.ceil(est)) + 200)
        n_scan = min(n_scan, 20000)
    else:
        n_scan = max(n_base, 200 * deg_bound)
    grid = _log_grid(wmin, wmax, n_scan)
    gvals: List[Optional[complex]] = []
    for w in grid:
        gvals.append(sys_obj.eval_G(w))

    MAX_CROSS = 20
    gain_raw: List[float] = []
    phase_raw: List[float] = []
    truncated_gain = False
    truncated_phase = False
    trivial_gain_axis = False

    # 检查恒定 |G|==1（如纯比例 K=±1 或纯延时增益 1）
    finite_mags = [abs(g) for g in gvals if g is not None]
    if finite_mags and all(abs(m - 1.0) <= 1e-9 for m in finite_mags):
        trivial_gain_axis = True

    # 增益穿越：|G| - 1 变号
    for i in range(len(grid) - 1):
        g0 = gvals[i]
        g1 = gvals[i + 1]
        if g0 is None or g1 is None:
            continue
        f0 = abs(g0) - 1.0
        f1 = abs(g1) - 1.0
        if f0 == 0.0 and not trivial_gain_axis:
            gain_raw.append(grid[i])
        if (f0 < 0.0 < f1) or (f0 > 0.0 > f1):
            def _fmag(w: float) -> float:
                m = _magnitude_abs(sys_obj, w)
                if m is None:
                    return 0.0
                return m - 1.0
            w_root = _bisect_root(_fmag, grid[i], grid[i + 1], f0, f1)
            gain_raw.append(w_root)
            if len(gain_raw) > MAX_CROSS:
                truncated_gain = True
                break
    # 去重（相邻重复）
    gain_cross: List[float] = []
    for w in sorted(gain_raw):
        if not gain_cross or abs(w - gain_cross[-1]) > 1e-6 * max(1.0, w):
            gain_cross.append(w)
    if len(gain_cross) > MAX_CROSS:
        gain_cross = gain_cross[:MAX_CROSS]
        truncated_gain = True

    # 相位穿越：Im(G) 变号且 Re(G) < 0
    for i in range(len(grid) - 1):
        g0 = gvals[i]
        g1 = gvals[i + 1]
        if g0 is None or g1 is None:
            continue
        if g0.real >= 0.0 or g1.real >= 0.0:
            continue
        if g0.imag == 0.0:
            phase_raw.append(grid[i])
        if (g0.imag < 0.0 < g1.imag) or (g0.imag > 0.0 > g1.imag):
            if g0.imag * g1.imag < 0.0:
                def _fim(w: float) -> float:
                    g = sys_obj.eval_G(w)
                    if g is None:
                        return 0.0
                    if g.real >= 0.0:
                        return 0.0
                    return g.imag
                w_root = _bisect_root(_fim, grid[i], grid[i + 1], g0.imag, g1.imag)
                g_root = sys_obj.eval_G(w_root)
                if g_root is not None and g_root.real < 0.0:
                    phase_raw.append(w_root)
                if len(phase_raw) > MAX_CROSS:
                    truncated_phase = True
                    break
    phase_cross: List[float] = []
    for w in sorted(phase_raw):
        if not phase_cross or abs(w - phase_cross[-1]) > 1e-6 * max(1.0, w):
            phase_cross.append(w)
    if len(phase_cross) > MAX_CROSS:
        phase_cross = phase_cross[:MAX_CROSS]
        truncated_phase = True

    meta = {
        "grid_points": n_scan,
        "grid_min_omega_rad_s": wmin,
        "grid_max_omega_rad_s": wmax,
        "truncated_gain_crossovers": truncated_gain,
        "truncated_phase_crossovers": truncated_phase,
        "gain_magnitude_identically_one": trivial_gain_axis,
    }
    if truncated_gain:
        warnings.append(f"增益穿越次数超过记录上限 {MAX_CROSS}，仅保留前 {MAX_CROSS} 个（典型于大延时系统）")
    if truncated_phase:
        warnings.append(f"相位穿越次数超过记录上限 {MAX_CROSS}，仅保留前 {MAX_CROSS} 个（典型于大延时系统）")
    if trivial_gain_axis:
        warnings.append("开环幅值在整个搜索频段恒为 0 dB（如纯比例 ±1 或增益为 1 的纯延时），增益穿越不唯一，相位裕度未按常规单点定义")
    return gain_cross, phase_cross, meta


def _determine_system_hints(sys_obj: TransferSystem, warnings: List[str]) -> Dict[str, Any]:
    den = sys_obj.den
    num = sys_obj.num
    order = len(den) - 1
    rel_deg = (len(den) - 1) - (len(num) - 1)
    # 积分环节阶数（s=0 极点重数）
    integ_order = 0
    for a in den:
        if abs(a) <= 0.0:
            integ_order += 1
        else:
            break
    zeros_at_origin = 0
    for a in num:
        if abs(a) <= 0.0:
            zeros_at_origin += 1
        else:
            break
    max_mag = 1.0
    for r in sys_obj.poles + sys_obj.zeros:
        if abs(r) > max_mag:
            max_mag = abs(r)
    tol = 1e-7 * max_mag
    rhp_poles = [p for p in sys_obj.poles if p.real > tol]
    imag_poles = [p for p in sys_obj.poles if abs(p.real) <= tol and abs(p.imag) > 1e-12]
    rhp_zeros = [z for z in sys_obj.zeros if z.real > tol]
    near_cancel: List[Dict[str, Any]] = []
    for p in sys_obj.poles:
        for z in sys_obj.zeros:
            scale = max(1.0, abs(p), abs(z))
            if abs(p - z) < 1e-4 * scale:
                near_cancel.append({
                    "pole": {"re": jnum(p.real, 8), "im": jnum(p.imag, 8)},
                    "zero": {"re": jnum(z.real, 8), "im": jnum(z.imag, 8)},
                    "distance": jnum(abs(p - z), 9),
                })
    # 直流增益
    v_den = 0
    for a in den:
        if a == 0.0:
            v_den += 1
        else:
            break
    if integ_order > 0:
        dc_gain = None
    else:
        dc_gain = num[0] / den[0] if den[0] != 0.0 else None
    if not sys_obj.roots_converged:
        warnings.append("零极点数值求解（Durand–Kerner）可能未完全收敛，极点/零点位置仅供参考")
    if rhp_poles:
        warnings.append(
            f"开环含 {len(rhp_poles)} 个右半平面极点（开环不稳定），经典增益/相位裕度判据需谨慎使用，"
            "ZN 闭环临界比例度法与开环反应曲线法前提不满足"
        )
    if imag_poles:
        warnings.append(
            f"开环含 {len(imag_poles)} 个虚轴极点（s = 0 除外，如无阻尼振荡极点），"
            "这些频率处频响奇异、系统临界稳定，裕度与阶跃响应需特别核查"
        )
    if rhp_zeros:
        warnings.append(
            f"含 {len(rhp_zeros)} 个右半平面零点（非最小相位）：阶跃可能出现初始反向响应、相位滞后增大、"
            "可用带宽受限；IMC（要求最小相位）不适用，ZN 整定需闭环验证"
        )
    if integ_order > 0:
        warnings.append(f"开环含 s=0 极点（积分环节，类型 {integ_order}）：直流增益为无穷，低频增益高，注意积分饱和与稳态误差")
    if near_cancel:
        warnings.append(
            f"检测到 {len(near_cancel)} 对近似零极点对消（距离 < 1e-4·尺度）：可能存在隐藏不稳定模态或可化简项，建议先化简并复核"
        )
    if sys_obj.delay > 0:
        warnings.append(
            f"含纯延时 e^(-{fmt(sys_obj.delay, 6)}·s)：闭环特征方程含超越项，闭环极点与稳定性未用多项式根判定；"
            "阶跃响应由含延时数值积分给出（近似）"
        )
    return {
        "order": order,
        "relative_degree": rel_deg,
        "integrator_order": integ_order,
        "zeros_at_origin": zeros_at_origin,
        "dc_gain": dc_gain,
        "dc_gain_db": (20.0 * math.log10(abs(dc_gain))) if (dc_gain not in (None, 0.0)) else None,
        "rhp_pole_count": len(rhp_poles),
        "rhp_zero_count": len(rhp_zeros),
        "imaginary_axis_pole_count": len(imag_poles),
        "open_loop_has_rhp_poles": len(rhp_poles) > 0,
        "open_loop_has_rhp_zeros": len(rhp_zeros) > 0,
        "near_pole_zero_cancellations": near_cancel,
    }


def _compute_closed_loop_stability(sys_obj: TransferSystem, warnings: List[str]) -> Dict[str, Any]:
    if sys_obj.delay > 0:
        return {
            "closed_loop_stable": None,
            "closed_loop_marginal": None,
            "closed_loop_poles": None,
            "closed_loop_poles_evaluated": False,
            "closed_loop_note": "含纯延时，未用多项式特征根判定闭环稳定性（见未评估项）",
        }
    char = _poly_add(sys_obj.den, sys_obj.num)
    char, removed = _poly_trim(char)
    if all(v == 0.0 for v in char):
        warnings.append("闭环特征多项式 den + num 恒为 0（单位负反馈闭环未定义/奇异）")
        return {
            "closed_loop_stable": False,
            "closed_loop_marginal": False,
            "closed_loop_poles": None,
            "closed_loop_poles_evaluated": False,
            "closed_loop_note": "特征多项式恒为 0，闭环奇异",
        }
    if removed > 0:
        warnings.append(
            f"闭环特征多项式最高次项相消（降 {removed} 阶），可能存在代数环奇异/高频直通相消含义，请复核"
        )
    roots, conv = _poly_roots(char)
    if not conv:
        warnings.append("闭环特征根数值求解可能未完全收敛，稳定性判定仅供参考")
    max_mag = max([1.0] + [abs(r) for r in roots])
    tol = 1e-7 * max_mag
    unstable = [r for r in roots if r.real > tol]
    marginal = [r for r in roots if abs(r.real) <= tol]
    if unstable:
        stable = False
        marginal_flag = False
        warnings.append(
            f"闭环特征根存在 {len(unstable)} 个正实部极点，单位负反馈闭环不稳定；裕度与阶跃响应仅作诊断参考"
        )
    elif marginal:
        stable = False
        marginal_flag = True
        warnings.append(
            f"闭环特征根含 {len(marginal)} 个虚轴/原点极点（临界稳定或结构不稳定），需核查"
        )
    else:
        stable = True
        marginal_flag = False
    return {
        "closed_loop_stable": stable,
        "closed_loop_marginal": marginal_flag,
        "closed_loop_poles": _roots_to_json(roots),
        "closed_loop_poles_evaluated": True,
        "closed_loop_note": "单位负反馈闭环特征方程 den(s) + num(s) = 0 的数值根",
    }


def _compute_closed_loop_dc(sys_obj: TransferSystem, hints: Dict[str, Any]) -> Tuple[Optional[float], Optional[str]]:
    den = sys_obj.den
    num = sys_obj.num
    v_den = 0
    for a in den:
        if a == 0.0:
            v_den += 1
        else:
            break
    v_num = 0
    for a in num:
        if a == 0.0:
            v_num += 1
        else:
            break
    if v_den > v_num:
        return 1.0, "开环含更多积分环节（|G|→∞），单位负反馈闭环直流增益 → 1"
    if v_den == v_num:
        g0 = num[v_num] / den[v_den]
        if abs(1.0 + g0) < 1e-14:
            return None, "1 + G(0) = 0，闭环直流增益奇异"
        return g0 / (1.0 + g0), "G(0) = num[0]/den[0]（同阶 s 因子），T(0)=G(0)/(1+G(0))"
    # v_den < v_num
    return 0.0, "分子零点阶数高于分母积分阶数，T(0)=0"


def _compute_bandwidth(sys_obj: TransferSystem, search_wmin: float, search_wmax: float,
                       t_dc: Optional[float], warnings: List[str]) -> Dict[str, Any]:
    if t_dc is None:
        return {"bandwidth_hz": None, "bandwidth_rad_s": None, "reason": "闭环直流增益奇异，带宽未计算"}
    if t_dc == 0.0:
        return {"bandwidth_hz": None, "bandwidth_rad_s": None, "reason": "闭环直流增益为 0（高通/微分型），−3 dB 带宽不适用"}
    target = abs(t_dc) / math.sqrt(2.0)
    n_grid = 3000 if sys_obj.delay == 0 else 6000
    grid = _log_grid(search_wmin, search_wmax, n_grid)
    vals: List[Optional[float]] = []
    for w in grid:
        t = _closed_loop_T(sys_obj, w)
        vals.append(None if t is None else abs(t))
    prev_w: Optional[float] = None
    prev_v: Optional[float] = None
    bracket: Optional[Tuple[float, float]] = None
    for w, v in zip(grid, vals):
        if v is None:
            continue
        if prev_v is not None and prev_w is not None:
            if prev_v > target and v <= target:
                bracket = (prev_w, w)
                break
        prev_w, prev_v = w, v
    if bracket is None:
        warnings.append(
            f"在搜索频率上限 {fmt(search_wmax / (2 * math.pi))} Hz 内闭环幅值未降到 −3 dB（相对直流增益），"
            "带宽未确定（可能是纯比例/直通系统或谐振未衰减）"
        )
        return {
            "bandwidth_hz": None,
            "bandwidth_rad_s": None,
            "reason": f"在搜索上限 {fmt(search_wmax / (2 * math.pi))} Hz 内未出现 −3 dB 向下穿越",
        }

    def _h(w: float) -> float:
        t = _closed_loop_T(sys_obj, w)
        if t is None:
            return -target
        return abs(t) - target

    w_bw = _bisect_root(_h, bracket[0], bracket[1])
    return {
        "bandwidth_hz": jnum(w_bw / (2.0 * math.pi), 9),
        "bandwidth_rad_s": jnum(w_bw, 9),
        "reason": None,
        "closed_loop_dc_gain": jnum(t_dc, 9),
        "target_magnitude": jnum(target, 9),
        "definition": "单位负反馈闭环 T=G/(1+G)，|T(jω)| 首次下降到 |T(0)|/√2（−3.01 dB）处的频率",
    }


def _plant_realization(num: Sequence[float], den: Sequence[float]) -> Tuple[List[List[float]], List[float], List[float], float, int]:
    """可控标准型实现 G0(s) = C(sI−A)^−1 B + D_g（den 升幂，最高次非零）。"""
    n = len(den) - 1
    if n <= 0:
        dg = num[0] / den[0] if den[0] != 0.0 else 0.0
        return [], [], [], dg, 0
    an = den[-1]
    dg = 0.0
    if len(num) - 1 == n:
        dg = num[-1] / an
    nr = [(num[i] if i < len(num) else 0.0) - dg * (den[i] if i < len(den) else 0.0) for i in range(n + 1)]
    # nr 的 n 次项理论上为 0（已消去直通）
    cvec = [nr[i] / an for i in range(n)]
    a = [den[i] / an for i in range(n)]
    A = [[0.0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = 1.0
    for j in range(n):
        A[n - 1][j] = -a[j]
    B = [0.0] * n
    B[n - 1] = 1.0
    return A, B, cvec, dg, n


def _auto_step_t_end(sys_obj: TransferSystem, cl_info: Dict[str, Any], hints: Dict[str, Any]) -> float:
    if sys_obj.delay == 0.0 and cl_info.get("closed_loop_poles_evaluated"):
        roots = _poly_roots(_poly_trim(_poly_add(sys_obj.den, sys_obj.num))[0])[0]
        if not roots:
            return 1.0
        abs_re = [abs(r.real) for r in roots if abs(r.real) > 1e-9]
        t_decay = 0.0
        if abs_re:
            t_decay = 8.0 / min(abs_re)
        osc = [2.0 * math.pi / abs(r.imag) for r in roots if abs(r.imag) > 1e-9]
        t_osc = 4.0 * max(osc) if osc else 0.0
        t_end = max(t_decay, t_osc, 1e-3)
    else:
        # 含延时：用被控对象极点时间尺度估计
        re_p = [abs(p.real) for p in sys_obj.poles if abs(p.real) > 1e-9]
        if re_p:
            tau_est = 1.0 / min(re_p)
        else:
            tau_est = 1.0 / max(1.0, 2.0 * math.pi / max(1e-9, sys_obj.delay)) if sys_obj.delay > 0 else 1.0
        t_end = 8.0 * tau_est + 4.0 * sys_obj.delay
        if not sys_obj.poles:
            t_end = max(4.0 * sys_obj.delay, 1.0)
        t_osc = 4.0 * math.pi * (1.0 / sys_obj.delay if sys_obj.delay > 0 else 0.0)
        t_end = max(t_end, min(t_osc, t_end * 2.0)) if sys_obj.delay > 0 else t_end
    if not math.isfinite(t_end) or t_end <= 0:
        t_end = 1.0
    return max(1e-6, min(t_end, 1e6))


def _simulate_step_response(sys_obj: TransferSystem, args: argparse.Namespace,
                            cl_info: Dict[str, Any], hints: Dict[str, Any],
                            warnings: List[str]) -> Dict[str, Any]:
    Nout = getattr(args, "step_points", 101)
    if Nout is None:
        Nout = 101
    if Nout < 2 or Nout > 5001:
        raise InputError(f"--step-points 必须在 2..5001 之间，收到 {Nout}")
    t_end_arg = getattr(args, "step_t_end", None)
    if t_end_arg is not None:
        if not math.isfinite(t_end_arg) or t_end_arg <= 0:
            raise InputError(f"--step-t-end 必须 > 0，收到 {t_end_arg}")
        t_end = float(t_end_arg)
        t_end_source = "user"
    else:
        t_end = _auto_step_t_end(sys_obj, cl_info, hints)
        t_end_source = "auto_heuristic"
    t_out = [t_end * k / (Nout - 1) for k in range(Nout)]

    base = {
        "t_unit": "s",
        "y_unit": "1（单位阶跃输入下的输出）",
        "model": "单位负反馈闭环 T(s)=G(s)/(1+G(s))，输入为单位阶跃 r(t)=1(t)",
        "t_end_s": jnum(t_end, 9),
        "t_end_source": t_end_source,
        "points": Nout,
        "available": True,
    }

    A, B, C, Dg, n = _plant_realization(sys_obj.num, sys_obj.den)
    if not math.isfinite(Dg):
        return dict(base, **{
            "available": False, "t": [0.0], "y": [],
            "reason": "被控对象高频直通增益非有限，无法仿真阶跃响应",
        })

    # 延时为 0：精确 ZOH 离散化
    if sys_obj.delay == 0.0:
        if abs(1.0 + Dg) < 1e-12:
            warnings.append("高频反馈回路 1 + D_g = 0（代数环奇异），阶跃响应不可仿真")
            return dict(base, **{
                "available": False, "t": [jnum(v, 8) for v in t_out], "y": [],
                "reason": "1 + D_g = 0，高频代数环奇异，闭环未定义",
            })
        dt = t_end / (Nout - 1)
        if n == 0:
            yconst = Dg / (1.0 + Dg)
            ys = [yconst for _ in t_out]
            return dict(base, **{
                "t": [jnum(v, 8) for v in t_out],
                "y": [jnum(v, 8) for v in ys],
                "method": "纯比例对象解析解 y(t)=D_g/(1+D_g)（t≥0）",
                "dt_internal_s": jnum(dt, 9),
                "substeps_per_output_interval": 1,
                "final_value": jnum(yconst, 9),
                "max_value": jnum(yconst, 9),
                "min_value": jnum(yconst, 9),
                "approximate": False,
            })
        inv_g = 1.0 / (1.0 + Dg)
        Acl = [[A[i][j] - B[i] * C[j] * inv_g for j in range(n)] for i in range(n)]
        bcl = [B[i] * inv_g for i in range(n)]
        M = [[0.0] * (n + 1) for _ in range(n + 1)]
        for i in range(n):
            for j in range(n):
                M[i][j] = Acl[i][j]
            M[i][n] = bcl[i]
        # 每个输出区间 Δt 相同：expM 只需算一次
        Mdt = [[M[i][j] * dt for j in range(n + 1)] for i in range(n + 1)]
        E = _mat_expm(Mdt)
        Ad = [[E[i][j] for j in range(n)] for i in range(n)]
        Bd = [E[i][n] for i in range(n)]
        x = [0.0] * n
        ys = []
        for k in range(Nout):
            cx = sum(C[i] * x[i] for i in range(n))
            y = Dg * inv_g + cx * inv_g
            ys.append(y)
            if k == Nout - 1:
                break
            x = [sum(Ad[i][j] * x[j] for j in range(n)) + Bd[i] for i in range(n)]
        return dict(base, **{
            "t": [jnum(v, 8) for v in t_out],
            "y": [jnum(v, 8) for v in ys],
            "method": "精确零阶保持（ZOH）矩阵指数离散化：x[k+1]=Ad·x[k]+Bd",
            "dt_internal_s": jnum(dt, 9),
            "substeps_per_output_interval": 1,
            "final_value": jnum(ys[-1], 9),
            "max_value": jnum(max(ys), 9),
            "min_value": jnum(min(ys), 9),
            "approximate": False,
        })

    # 延时 > 0：RK4 时域积分（输入延时 DDE 形式）
    theta = sys_obj.delay
    dt_out = t_end / (Nout - 1)
    lam_est = 0.0
    for r in sys_obj.poles + sys_obj.zeros:
        if abs(r) > lam_est:
            lam_est = abs(r)
    lam_est = max(lam_est, 1.0 / theta if theta > 0 else 1.0)
    sub_delay = int(math.ceil(4.0 * dt_out / theta - 1e-12))
    sub_acc = int(math.ceil(dt_out * lam_est / 0.05 - 1e-12)) if lam_est > 0 else 1
    sub = max(4, sub_delay, sub_acc)
    total_steps = sub * (Nout - 1)
    max_steps = 100000
    if total_steps > max_steps:
        sub = max(1, max_steps // (Nout - 1))
        total_steps = sub * (Nout - 1)
        warnings.append(
            f"含延时阶跃仿真内部步数达到上限（{max_steps}），内部步长可能大于 θ/4，数值精度下降；"
            "可缩短 --step-t-end 或减少 --step-points 提高分辨率"
        )
    dt = dt_out / sub

    n_dim = n
    zero_x: List[float] = [0.0] * n_dim
    hist_x: List[List[float]] = [zero_x[:]]
    hist_u: List[float] = [1.0]  # t=0: 延时尚未到达，y=0, u=1

    def _interp_delayed(tau: float) -> Tuple[List[float], float]:
        if tau <= 0.0:
            return zero_x[:], 0.0
        pos = tau / dt
        last = len(hist_u) - 1
        if pos <= 0.0:
            return hist_x[0][:], hist_u[0]
        if pos >= last:
            return hist_x[last][:], hist_u[last]
        i0 = int(math.floor(pos))
        frac = pos - i0
        if i0 >= last:
            return hist_x[last][:], hist_u[last]
        if n_dim > 0:
            xa = hist_x[i0]
            xb = hist_x[i0 + 1]
            xd = [xa[k] * (1.0 - frac) + xb[k] * frac for k in range(n_dim)]
        else:
            xd = []
        ud = hist_u[i0] * (1.0 - frac) + hist_u[i0 + 1] * frac
        return xd, ud

    def _deriv(t_stage: float, x_vec: List[float]) -> List[float]:
        # x' = A·x + B·u_ctrl(t − θ)
        _, u_del = _interp_delayed(t_stage - theta)
        out = [0.0] * n_dim
        for i in range(n_dim):
            acc = 0.0
            row = A[i]
            for j in range(n_dim):
                acc += row[j] * x_vec[j]
            out[i] = acc + B[i] * u_del
        return out

    ys = [0.0]
    for step in range(total_steps):
        t_i = step * dt
        x_i = hist_x[-1]
        k1 = _deriv(t_i, x_i)
        x2 = [x_i[k] + 0.5 * dt * k1[k] for k in range(n_dim)]
        k2 = _deriv(t_i + 0.5 * dt, x2)
        x3 = [x_i[k] + 0.5 * dt * k2[k] for k in range(n_dim)]
        k3 = _deriv(t_i + 0.5 * dt, x3)
        x4 = [x_i[k] + dt * k3[k] for k in range(n_dim)]
        k4 = _deriv(t_i + dt, x4)
        x_new = [x_i[k] + (dt / 6.0) * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k]) for k in range(n_dim)]
        t_new = (step + 1) * dt
        _, u_del_new = _interp_delayed(t_new - theta)
        cx = sum(C[i] * x_new[i] for i in range(n_dim))
        y_new = cx + Dg * u_del_new
        u_new = 1.0 - y_new  # = 1 − Cx − D_g·u(t−θ)
        hist_x.append(x_new)
        hist_u.append(u_new)
        if (step + 1) % sub == 0:
            ys.append(y_new)
    if len(ys) != Nout:
        # 对齐保护
        ys = (ys + [ys[-1]] * Nout)[:Nout]
    return dict(base, **{
        "t": [jnum(v, 8) for v in t_out],
        "y": [jnum(v, 8) for v in ys],
        "method": "RK4 时域数值积分（被控对象输入延时 DDE：x'=A·x+B·u(t−θ)，y=C·x+D_g·u(t−θ)）",
        "dt_internal_s": jnum(dt, 9),
        "substeps_per_output_interval": sub,
        "final_value": jnum(ys[-1], 9),
        "max_value": jnum(max(ys), 9),
        "min_value": jnum(min(ys), 9),
        "approximate": True,
    })


def _build_pid(sys_obj: TransferSystem, args: argparse.Namespace,
               phase_entries: List[Dict[str, Any]], hints: Dict[str, Any],
               warnings: List[str]) -> Optional[Dict[str, Any]]:
    methods_raw = getattr(args, "pid_methods", None)
    if not methods_raw:
        return None
    requested = []
    for m in re.split(r"[,;\s]+", methods_raw.strip()):
        if not m:
            continue
        ml = m.lower()
        if ml in ("zn", "ziegler-nichols", "ziegler_nichols"):
            ml = "zn"
        if ml not in ("zn", "imc"):
            raise InputError(f"--pid-methods 取值只能是 zn、imc（逗号分隔），收到 '{m}'")
        if ml not in requested:
            requested.append(ml)
    if not requested:
        raise InputError("--pid-methods 不能为空；可选 zn、imc")
    pid_type = (getattr(args, "pid_type", "pid") or "pid").lower()
    if pid_type not in ("pi", "pid"):
        raise InputError(f"--pid-type 只能是 pi 或 pid，收到 {pid_type}")

    gain_units = "控制器输出量纲 / 误差量纲（单位反馈下与对象增益量纲互为倒数；对象为无量纲增益时 Kp 无量纲）"
    base_units = {
        "Kp": gain_units,
        "Ki": "Kp/s（并联形式）",
        "Kd": "Kp·s（并联形式）",
        "Ti_s": "s",
        "Td_s": "s",
    }
    form_note = "并联（理想）形式：u(t) = Kp·e(t) + Ki·∫e dt + Kd·de/dt；Ki = Kp/Ti，Kd = Kp·Td，Ti 为积分时间、Td 为微分时间"
    notes: List[str] = []
    pid_block: Dict[str, Any] = {
        "type": pid_type,
        "form": form_note,
        "methods_requested": requested,
        "units": base_units,
    }

    K = float(sys_obj.model_params.get("gain")) if sys_obj.model_params.get("gain") is not None else None
    tau = float(sys_obj.model_params.get("tau")) if sys_obj.model_params.get("tau") is not None else None
    theta = sys_obj.delay

    if "zn" in requested:
        zn_block: Dict[str, Any] = {}
        # --- 闭环极限增益法 ---
        open_rhp = hints.get("open_loop_has_rhp_poles", False)
        if open_rhp:
            zn_cl = {
                "available": False,
                "reason": "开环含右半平面极点（开环不稳定），ZN 闭环临界比例度法前提（开环稳定）不满足",
                "controller_gain": None,
                "parameters": None,
            }
        elif not phase_entries:
            zn_cl = {
                "available": False,
                "reason": "开环相位不穿越 −180°（或未检测到穿越），不存在有限极限增益 Ku，ZN 闭环法不适用",
                "controller_gain": None,
                "parameters": None,
            }
        else:
            # 取使 Ku 最小的相位穿越点（|G| 最大处）
            best = None
            for ent in phase_entries:
                gml = ent.get("gain_margin_linear")
                if gml is None:
                    continue
                if best is None or gml < best[0]:
                    best = (gml, ent)
            if best is None:
                zn_cl = {
                    "available": False,
                    "reason": "相位穿越点处开环幅值为 0，极限增益无穷大，ZN 闭环法数值上不可用",
                    "controller_gain": None,
                    "parameters": None,
                }
            else:
                Ku, ent = best
                wu = ent["omega_rad_s"]
                Tu = 2.0 * math.pi / wu
                if pid_type == "pid":
                    Kp = 0.6 * Ku
                    Ti = 0.5 * Tu
                    Td = 0.125 * Tu
                else:
                    Kp = 0.45 * Ku
                    Ti = Tu / 1.2
                    Td = 0.0
                Ki = Kp / Ti
                Kd = Kp * Td
                zn_cl = {
                    "available": True,
                    "reason": None,
                    "parameters": {
                        "Ku": jnum(Ku, 9),
                        "Tu_s": jnum(Tu, 9),
                        "omega_u_rad_s": jnum(wu, 9),
                        "phase_crossover_hz": ent.get("freq_hz"),
                        "gain_margin_db_at_ultimate": ent.get("gain_margin_db"),
                    },
                    "controller_gain": {
                        "Kp": jnum(Kp, 9),
                        "Ki": jnum(Ki, 9),
                        "Kd": jnum(Kd, 9),
                        "Ti_s": jnum(Ti, 9),
                        "Td_s": jnum(Td, 9),
                    },
                    "formulas": {
                        "ultimate": "相位穿越处 |G(jωu)| 满足 ∠G = −180°；Ku = 1/|G(jωu)|，Tu = 2π/ωu",
                        "pid": "PID: Kp = 0.6·Ku，Ti = 0.5·Tu，Td = 0.125·Tu",
                        "pi": "PI: Kp = 0.45·Ku，Ti = Tu/1.2，Td = 0",
                    },
                    "conditions": [
                        "被控对象开环稳定且无右半平面零点（本实现允许 RHP 零点但结果需闭环验证）",
                        "需能激起持续等幅振荡（相角穿越 −180° 且 Ku 有限）",
                        "ZN 规则追求 1/4 衰减比，超调通常较大（PID 约 25%~60%），仅作初值",
                        "积分型对象无稳态余差问题，但执行器饱和/限幅需另行验证",
                    ],
                }
        zn_block["closed_loop"] = zn_cl

        # --- 开环反应曲线法（仅 FOPDT 且 θ>0）---
        if sys_obj.model != "fopdt":
            zn_rc = {
                "available": False,
                "reason": "ZN 开环反应曲线法需要一阶惯性加纯滞后（FOPDT）模型参数 K、τ、θ；当前模型为 " + sys_obj.model,
                "controller_gain": None,
                "parameters": None,
            }
        elif theta <= 0.0:
            zn_rc = {
                "available": False,
                "reason": "FOPDT 纯滞后时间 θ=0，开环阶跃无滞后拐点，反应曲线法不适用",
                "controller_gain": None,
                "parameters": None,
            }
        elif K is None or tau is None or K == 0.0:
            zn_rc = {
                "available": False,
                "reason": "FOPDT 增益 K=0 或参数缺失，无法计算反应曲线法初值",
                "controller_gain": None,
                "parameters": None,
            }
        else:
            if pid_type == "pid":
                Kp = 1.2 * tau / (K * theta)
                Ti = 2.0 * theta
                Td = 0.5 * theta
            else:
                Kp = 0.9 * tau / (K * theta)
                Ti = (10.0 / 3.0) * theta
                Td = 0.0
            Ki = Kp / Ti
            Kd = Kp * Td
            zn_rc = {
                "available": True,
                "reason": None,
                "parameters": {
                    "K": jnum(K, 9),
                    "tau_s": jnum(tau, 9),
                    "theta_s": jnum(theta, 9),
                },
                "controller_gain": {
                    "Kp": jnum(Kp, 9),
                    "Ki": jnum(Ki, 9),
                    "Kd": jnum(Kd, 9),
                    "Ti_s": jnum(Ti, 9),
                    "Td_s": jnum(Td, 9),
                },
                "formulas": {
                    "model": "G(s) = K·e^(−θs)/(τs + 1)",
                    "pid": "PID: Kp = 1.2·τ/(K·θ)，Ti = 2·θ，Td = 0.5·θ",
                    "pi": "PI: Kp = 0.9·τ/(K·θ)，Ti = 3.33·θ（本实现取 10/3·θ，教材常四舍五入为 3.33）",
                },
                "conditions": [
                    "被控对象近似为 FOPDT（S 形开环阶跃响应），且 θ > 0",
                    "参数 K、τ、θ 由开环阶跃反应曲线（切线法/两点法）获得，未在此自动辨识",
                    "K < 0 时 Kp 为负，表示反作用控制器",
                    "ZN 反应曲线法超调通常较大，仅作初值，需闭环仿真/试验修正",
                ],
            }
        zn_block["reaction_curve"] = zn_rc
        pid_block["zn"] = zn_block

    if "imc" in requested:
        lam_arg = getattr(args, "imc_lambda", None)
        if lam_arg is not None:
            if not math.isfinite(lam_arg) or lam_arg <= 0:
                raise InputError(f"--imc-lambda 必须 > 0，收到 {lam_arg}")
        if sys_obj.model != "fopdt":
            imc_block = {
                "available": False,
                "reason": "IMC-PID 初值需要 FOPDT 模型（K, τ, θ）以确定 λ 与近似；当前模型为 " + sys_obj.model,
                "controller_gain": None,
                "parameters": None,
            }
        elif K is None or tau is None or K == 0.0:
            imc_block = {
                "available": False,
                "reason": "FOPDT 增益 K=0 或参数缺失，无法计算 IMC 初值",
                "controller_gain": None,
                "parameters": None,
            }
        else:
            if lam_arg is not None:
                lam = float(lam_arg)
                lam_source = "user"
            else:
                lam = max(0.8 * theta, 0.1 * tau)
                if lam <= 0:
                    lam = 0.1 * tau
                lam_source = "default: max(0.8·θ, 0.1·τ)"
            if theta > 0 and lam < 0.8 * theta * (1.0 - 1e-9):
                warnings.append(
                    f"IMC 滤波时间常数 λ={fmt(lam, 6)} s 小于 0.8·θ={fmt(0.8 * theta, 6)} s，"
                    "闭环鲁棒性/超调风险增大，建议 λ ≥ 0.8·θ"
                )
            if pid_type == "pi":
                Kc = tau / (K * (lam + theta))
                Ti = tau
                Td = 0.0
            else:
                Kc = (tau + 0.5 * theta) / (K * (lam + 0.5 * theta))
                Ti = tau + 0.5 * theta
                Td = tau * theta / (2.0 * tau + theta) if (2.0 * tau + theta) != 0 else 0.0
            Ki = Kc / Ti
            Kd = Kc * Td
            imc_block = {
                "available": True,
                "reason": None,
                "parameters": {
                    "K": jnum(K, 9),
                    "tau_s": jnum(tau, 9),
                    "theta_s": jnum(theta, 9),
                    "lambda_s": jnum(lam, 9),
                    "lambda_source": lam_source,
                },
                "controller_gain": {
                    "Kp": jnum(Kc, 9),
                    "Ki": jnum(Ki, 9),
                    "Kd": jnum(Kd, 9),
                    "Ti_s": jnum(Ti, 9),
                    "Td_s": jnum(Td, 9),
                },
                "formulas": {
                    "model": "G(s) = K·e^(−θs)/(τs + 1)",
                    "pi": "IMC-PI: Kc = τ / [K·(λ + θ)]，Ti = τ",
                    "pid": "IMC-PID（一阶 Padé 近似）: Kc = (τ + θ/2) / [K·(λ + θ/2)]，Ti = τ + θ/2，Td = τ·θ / (2τ + θ)",
                    "lambda": "默认 λ = max(0.8·θ, 0.1·τ)；λ 越大越稳健但闭环越慢",
                },
                "conditions": [
                    "被控对象为最小相位 FOPDT 模型（无右半平面零点）",
                    "θ > 0 时仍可用（θ=0 时退化为无延时 IMC）",
                    "λ > 0 为期望闭环时间常数；推荐 λ ≥ 0.8·θ 以抑制模型误差引起的超调",
                    "PID 形式基于一阶 Padé 延时近似，不同教材的近似/滤波器阶数会给出略有差异的公式，以教材原式为准",
                    "控制器增益量纲与对象增益互为倒数；K < 0 时 Kp 为负（反作用）",
                ],
            }
        pid_block["imc"] = imc_block

    notes.append("以上 PID 参数均为经验公式/模型近似给出的初值，不含执行器限幅、采样周期、测量噪声滤波与抗积分饱和设计，必须经闭环仿真与试验修正后方可上线")
    notes.append("积分/微分时间 Ti、Td 与并联增益换算：Ki = Kp/Ti，Kd = Kp·Td；若控制器采用串联（ISA）形式需另行换算")
    pid_block["notes"] = notes
    warnings.append("已输出 PID 整定初值：经验规则可能带来较大超调/振荡，请闭环验证并检查执行器饱和与噪声放大")
    return pid_block


def compute_control_frequency(args: argparse.Namespace) -> Tuple[Dict[str, Any], str]:
    warnings: List[str] = []
    not_evaluated: List[str] = []
    assumptions: List[str] = []

    model = (getattr(args, "model", None) or "poly").lower()
    if model not in ("poly", "fopdt", "integrator-lag"):
        raise InputError(f"--model 只能是 poly、fopdt、integrator-lag，收到 {model}")

    delay = args.delay if args.delay is not None else 0.0
    if not math.isfinite(delay) or delay < 0:
        raise InputError(f"--delay 必须 ≥ 0，收到 {delay}")
    delay = float(delay)

    model_params: Dict[str, Any] = {}
    if model == "poly":
        if args.gain is not None or args.tau is not None or args.lags is not None:
            raise InputError("--model poly 时不能使用 --gain / --tau / --lags；请改用 --model fopdt 或 --model integrator-lag")
        if args.num is None or args.den is None:
            raise InputError("--model poly 需要同时提供 --num 与 --den（升幂系数，逗号/空格分隔）")
        num_raw = _parse_csv_floats("--num", args.num)
        den_raw = _parse_csv_floats("--den", args.den)
        if len(num_raw) > 21 or len(den_raw) > 21:
            raise InputError("多项式阶数过高（最多 20 阶，系数最多 21 个）")
        num, rem_n = _poly_trim(num_raw)
        den, rem_d = _poly_trim(den_raw)
        if all(v == 0.0 for v in den):
            raise InputError("分母多项式 --den 全为 0，传递函数无定义")
        if all(v == 0.0 for v in num):
            raise InputError("分子多项式 --num 全为 0（系统增益为零），无法进行频域分析")
        if rem_n > 0:
            warnings.append(f"分子 --num 最高次系数为 0，已自动去掉 {rem_n} 个高次零项")
        if rem_d > 0:
            warnings.append(f"分母 --den 最高次系数为 0，已自动去掉 {rem_d} 个高次零项")
        if (len(num) - 1) > (len(den) - 1):
            raise InputError(
                f"传递函数非真：分子阶数 {len(num) - 1} 高于分母阶数 {len(den) - 1}，高频增益发散，无法做 Bode 分析"
            )
        model_params = {}
    elif model == "fopdt":
        if args.num is not None or args.den is not None or args.lags is not None:
            raise InputError("--model fopdt 只能使用 --gain、--tau、--delay，不能同时给 --num/--den/--lags")
        if args.gain is None or args.tau is None:
            raise InputError("--model fopdt 需要 --gain（K，≠0）与 --tau（τ，>0），可选 --delay（θ，≥0）")
        if not math.isfinite(args.gain) or args.gain == 0.0:
            raise InputError(f"--gain 必须为非零有限数值（K<0 表示反作用对象），收到 {args.gain}")
        K = float(args.gain)
        tau = _require_pos("--tau", args.tau)
        num = [K]
        den = [1.0, tau]
        model_params = {"gain": K, "tau": tau, "theta": delay}
    else:  # integrator-lag: G(s) = K / (s · Π(1 + Ti s))
        if args.num is not None or args.den is not None or args.tau is not None:
            raise InputError("--model integrator-lag 使用 --gain 与 --lags，不能同时给 --num/--den/--tau")
        if args.gain is None or args.lags is None:
            raise InputError("--model integrator-lag 需要 --gain（K，≠0）与 --lags（时间常数列表 T1,T2,...，均 >0）")
        if not math.isfinite(args.gain) or args.gain == 0.0:
            raise InputError(f"--gain 必须为非零有限数值（K<0 表示反作用对象），收到 {args.gain}")
        K = float(args.gain)
        lags = _parse_csv_floats("--lags", args.lags)
        if not lags or len(lags) > 10:
            raise InputError("--lags 需要 1..10 个时间常数")
        for t_i in lags:
            if t_i <= 0:
                raise InputError(f"--lags 中的时间常数必须 > 0，收到 {t_i}")
        num = [K]
        den = [0.0, 1.0]  # s
        for t_i in lags:
            den = _poly_mul(den, [1.0, t_i])
        model_params = {"gain": K, "lags": lags}
        model = "integrator-lag"

    sys_obj = TransferSystem(num, den, delay, model, model_params)

    # 频域输出网格参数校验
    points = args.points if args.points is not None else 200
    if points < 2 or points > 20000:
        raise InputError(f"--points 必须在 2..20000 之间，收到 {points}")
    spacing = (getattr(args, "spacing", "log") or "log").lower()
    if spacing not in ("log", "lin"):
        raise InputError(f"--spacing 只能是 log 或 lin，收到 {spacing}")
    fmin_arg = _opt_pos("--freq-min", args.freq_min)
    fmax_arg = _opt_pos("--freq-max", args.freq_max)
    if fmin_arg is not None and fmax_arg is not None and fmax_arg <= fmin_arg:
        raise InputError(f"--freq-max 必须大于 --freq-min（收到 {fmax_arg} ≤ {fmin_arg}）")

    hints = _determine_system_hints(sys_obj, warnings)
    cl_info = _compute_closed_loop_stability(sys_obj, warnings)
    t_dc, t_dc_note = _compute_closed_loop_dc(sys_obj, hints)

    # 搜索范围 + 穿越
    w_smin, w_smax = _find_search_bounds(sys_obj, warnings)
    gain_cross_w, phase_cross_w, scan_meta = _scan_crossovers(sys_obj, w_smin, w_smax, warnings)

    # 自动输出频率范围
    radii = [abs(p) for p in sys_obj.poles if abs(p) > 1e-12]
    radii += [abs(z) for z in sys_obj.zeros if abs(z) > 1e-12]
    if delay > 0:
        radii.append(1.0 / delay)
    if radii:
        lo_ref = min(radii)
        hi_ref = max(radii)
        f_auto_min = lo_ref / (2.0 * math.pi * 100.0)
        f_auto_max = hi_ref / (2.0 * math.pi) * 100.0
    else:
        f_auto_min = 1e-3
        f_auto_max = 1e3
    all_cross_hz = [w / (2.0 * math.pi) for w in gain_cross_w + phase_cross_w]
    if all_cross_hz:
        f_auto_min = min(f_auto_min, min(all_cross_hz) / 5.0)
        f_auto_max = max(f_auto_max, max(all_cross_hz) * 5.0)
    f_auto_min = max(1e-9, f_auto_min)
    f_auto_max = max(f_auto_min * 10.0, f_auto_max)
    fmin = fmin_arg if fmin_arg is not None else f_auto_min
    fmax = fmax_arg if fmax_arg is not None else f_auto_max
    if fmax <= fmin:
        raise InputError(f"频率范围非法：freq_max={fmt(fmax)} Hz 必须大于 freq_min={fmt(fmin)} Hz")
    freq_source = {
        "freq_min_source": "user" if fmin_arg is not None else "auto",
        "freq_max_source": "user" if fmax_arg is not None else "auto",
    }

    if spacing == "log":
        freqs = _log_grid(fmin, fmax, points)
    else:
        step = (fmax - fmin) / (points - 1)
        freqs = [fmin + i * step for i in range(points)]

    # 相位表覆盖输出 + 搜索 + 穿越范围
    w_lo_tab = max(1e-15, min(2.0 * math.pi * fmin, w_smin) * 0.999)
    w_hi_tab = max(w_lo_tab * 1.01, max(2.0 * math.pi * fmax, w_smax) * 1.001)
    sys_obj.build_phase_table(w_lo_tab, w_hi_tab, 2401)

    # 裕度：相位穿越列表
    phase_entries: List[Dict[str, Any]] = []
    for w in phase_cross_w:
        g = sys_obj.eval_G(w)
        if g is None:
            continue
        mag = abs(g)
        if mag <= 0.0:
            gm_linear = None
            gm_db = None
            mag_db = None
        else:
            gm_linear = 1.0 / mag
            gm_db = 20.0 * math.log10(gm_linear)
            mag_db = 20.0 * math.log10(mag)
        ph = sys_obj.phase_rad(w)
        phase_entries.append({
            "freq_hz": jnum(w / (2.0 * math.pi), 9),
            "omega_rad_s": jnum(w, 9),
            "magnitude_db": jnum(mag_db, 8),
            "magnitude_linear": jnum(mag, 9),
            "gain_margin_linear": jnum(gm_linear, 9),
            "gain_margin_db": jnum(gm_db, 8),
            "phase_deg": jnum(math.degrees(ph), 8) if ph is not None else None,
        })
    primary_phase = None
    if phase_entries:
        numeric = [e for e in phase_entries if e["gain_margin_db"] is not None]
        if numeric:
            primary_phase = min(numeric, key=lambda e: e["gain_margin_db"])
    if primary_phase is not None:
        gain_margin_db = primary_phase["gain_margin_db"]
        gain_margin_linear = primary_phase["gain_margin_linear"]
        phase_crossover_hz = primary_phase["freq_hz"]
        gain_margin_infinite = False
    else:
        gain_margin_db = None
        gain_margin_linear = None
        phase_crossover_hz = None
        gain_margin_infinite = True
    if len(phase_entries) > 1:
        warnings.append(
            f"检测到 {len(phase_entries)} 个相位穿越频率（条件稳定/含延时系统）：增益裕度取各穿越中最保守（最小）值，完整列表见 margins.phase_crossover_list"
        )
    if phase_entries and gain_margin_db is not None and gain_margin_db < 0.0:
        warnings.append(f"增益裕度为负（{fmt(gain_margin_db)} dB）：存在 |G|>1 的 −180° 穿越，增益减小前闭环可能已不稳定")

    # 裕度：增益穿越列表
    gain_entries: List[Dict[str, Any]] = []
    for w in gain_cross_w:
        g = sys_obj.eval_G(w)
        mag = abs(g) if g is not None else None
        ph = sys_obj.phase_rad(w)
        pm_deg: Optional[float] = None
        dm_s: Optional[float] = None
        if ph is not None:
            pm_deg = 180.0 + math.degrees(ph)
            if pm_deg > 0.0:
                dm_s = math.radians(pm_deg) / w
            else:
                dm_s = 0.0
        gain_entries.append({
            "freq_hz": jnum(w / (2.0 * math.pi), 9),
            "omega_rad_s": jnum(w, 9),
            "magnitude_db": jnum(20.0 * math.log10(mag), 8) if (mag is not None and mag > 0) else None,
            "phase_deg": jnum(math.degrees(ph), 8) if ph is not None else None,
            "phase_margin_deg": jnum(pm_deg, 8) if pm_deg is not None else None,
            "delay_margin_s": jnum(dm_s, 9) if dm_s is not None else None,
        })
    primary_gain = None
    if gain_entries:
        with_pm = [e for e in gain_entries if e["phase_margin_deg"] is not None]
        if with_pm:
            primary_gain = min(with_pm, key=lambda e: e["phase_margin_deg"])
    if primary_gain is not None:
        phase_margin_deg = primary_gain["phase_margin_deg"]
        gain_crossover_hz = primary_gain["freq_hz"]
        dms = [e["delay_margin_s"] for e in gain_entries if e["delay_margin_s"] is not None]
        delay_margin_s = min(dms) if dms else None
        pm_reason = None
    else:
        phase_margin_deg = None
        gain_crossover_hz = None
        delay_margin_s = None
        pm_reason = "单位增益不穿越（|G(jω)| 全程不等于 1）：相位裕度与延迟裕度不适用；若低频增益一直 <0 dB 则闭环通常无振荡放大风险，但需结合稳定性判据"
    if len(gain_entries) > 1:
        warnings.append(
            f"检测到 {len(gain_entries)} 个单位增益穿越频率：相位裕度取各穿越中最保守（最小）值，完整列表见 margins.gain_crossover_list"
        )
    if phase_margin_deg is not None and phase_margin_deg < 0.0:
        warnings.append(f"相位裕度为负（{fmt(phase_margin_deg)}°）：单位增益处相角已低于 −180°，闭环可能不稳定")

    # 带宽
    bw_info = _compute_bandwidth(sys_obj, w_smin, w_smax, t_dc, warnings)
    if cl_info["closed_loop_stable"] is False and cl_info["closed_loop_poles_evaluated"]:
        pass  # 稳定性警告已在 _compute_closed_loop_stability 中给出
    if (
        cl_info["closed_loop_stable"] is True
        and phase_margin_deg is not None
        and gain_margin_db is not None
        and (phase_margin_deg < 45.0 or gain_margin_db < 6.0)
    ):
        warnings.append(
            f"裕度低于常见工程经验参考（PM≥45°、GM≥6 dB）：当前 PM={fmt(phase_margin_deg)}°，GM={fmt(gain_margin_db)} dB（经验值非标准强制要求）"
        )
    elif (
        cl_info["closed_loop_stable"] is True
        and phase_margin_deg is not None
        and phase_margin_deg < 45.0
    ):
        warnings.append(
            f"相位裕度 {fmt(phase_margin_deg)}° 低于常见工程经验参考 45°（经验值非标准强制要求）"
        )

    # Bode 采样
    freq_hz_arr: List[Optional[float]] = []
    mag_db_arr: List[Optional[float]] = []
    phase_deg_arr: List[Optional[float]] = []
    sing_count = 0
    for f in freqs:
        w = 2.0 * math.pi * f
        g = sys_obj.eval_G(w)
        if g is None:
            sing_count += 1
            freq_hz_arr.append(jnum(f, 10))
            mag_db_arr.append(None)
            phase_deg_arr.append(None)
            continue
        mag = abs(g)
        ph = sys_obj.phase_rad(w)
        freq_hz_arr.append(jnum(f, 10))
        mag_db_arr.append(jnum(20.0 * math.log10(mag), 8) if mag > 0.0 else None)
        phase_deg_arr.append(jnum(math.degrees(ph), 8) if ph is not None else None)
    if sing_count:
        warnings.append(f"Bode 采样中有 {sing_count} 个频率点位于开环极点/奇点处，幅相输出为 null")

    # 阶跃响应
    step_obj = _simulate_step_response(sys_obj, args, cl_info, hints, warnings)

    # PID
    pid_obj = _build_pid(sys_obj, args, phase_entries, hints, warnings)

    # 未评估项
    not_evaluated.extend([
        "未做闭环时域稳定性/性能指标的完整仿真验证（阶跃响应仅为给定模型下的数值近似；含延时闭环稳定性未用频域判据判定）",
        "未评估测量噪声、执行器饱和/限幅、采样保持、抗积分饱和与离散化效应对 PID 整定初值的影响",
        "未评估模型不确定性/参数摄动下的鲁棒性（灵敏度函数、μ 分析等）",
        "相位/增益穿越检测基于频率扫描与符号变化：切触式穿越（不改变符号）或极靠近虚轴的极点可能漏检/误差增大",
        "Bode 采样相位按连续相位计算；延时很大且采样点数过少时，数组在视觉上可能出现相位混叠，请增加 --points",
    ])
    if delay > 0:
        not_evaluated.append("含延时系统的闭环极点位置与闭环稳定性（特征方程含 e^(−sT) 超越项，未做 Nyquist 围线/根轨迹判定）")
    assumptions.extend([
        "传递函数采用升幂系数约定：num = [b0, b1, ..., bm] 表示 b0 + b1·s + ... + bm·s^m；den 同理；纯延时单独以 e^(−delay·s) 相乘",
        "统一负反馈闭环：T(s) = G(s)/(1 + G(s))；增益裕度 GM_dB = 20·log10(1/|G(jω_pc)|)（ω_pc 为 ∠G = −180° mod 360° 的相位穿越）；相位裕度 PM = 180° + ∠G(jω_gc)（连续相位）",
        "延迟裕度 DM = PM(rad)/ω_gc：在现有模型（已含 --delay）基础上还可额外串联的纯延时；若 PM ≤ 0 记为 0 s",
        "−3 dB 带宽（闭环）：|T(jω)| 相对闭环直流增益 |T(0)| 首次下降到 1/√2 处的频率；闭环直流增益按 G(0) 极限计算（积分型对象 → 1）",
        "存在多个穿越频率（条件稳定或含延时）时，增益裕度/相位裕度取各穿越中最保守（最小）值，并同时列出全部穿越点；穿越列表最多记录前 20 个",
        "阶跃响应为给定传递函数模型下的单位负反馈闭环响应（单位阶跃输入）；无延时模型采用精确 ZOH 矩阵指数离散化，含延时模型采用 RK4 时域数值积分（近似）",
        "PID 初值仅按经典经验公式（Ziegler–Nichols 闭环/开环反应曲线、IMC-PID）由模型参数计算，不含限幅/采样/噪声滤波设计",
        "零极点位置由 Durand–Kerner 数值求根得到（纯标准库实现），多重根附近数值精度有限，仅用于结构提示",
    ])

    margin_defs = {
        "gain_margin_db": "20·log10(1/|G(jω_pc)|)，ω_pc 为相位穿越（∠G=−180° mod 360°，Im G=0 且 Re G<0）；null 表示不穿越（视作 ∞）",
        "phase_margin_deg": "180° + ∠G(jω_gc)（连续展开相位），ω_gc 为增益穿越 |G|=1；null 表示不穿越，不适用",
        "phase_crossover_hz": "主相位穿越频率（对应最保守/最小增益裕度）",
        "gain_crossover_hz": "主增益穿越频率（对应最保守/最小相位裕度）",
        "delay_margin_s": "PM(rad)/ω_gc（额外允许纯延时）；多个增益穿越取最小值，PM≤0 时记 0",
        "bandwidth_hz": "闭环 −3 dB 带宽（相对闭环直流增益 |T(0)| 下降到 1/√2）",
    }

    system_json: Dict[str, Any] = {
        "model": sys_obj.model,
        "num_ascending": [jnum(v, 9) for v in sys_obj.num],
        "den_ascending": [jnum(v, 9) for v in sys_obj.den],
        "delay_s": jnum(sys_obj.delay, 9),
        "transfer_function": "G(s) = (num[0] + num[1]·s + ... ) / (den[0] + den[1]·s + ... ) · exp(−delay_s·s)",
        "coefficient_order": "ascending powers of s",
        "order": hints["order"],
        "relative_degree": hints["relative_degree"],
        "integrator_order": hints["integrator_order"],
        "zeros_at_origin": hints["zeros_at_origin"],
        "poles": _roots_to_json(sys_obj.poles),
        "zeros": _roots_to_json(sys_obj.zeros),
        "dc_gain": jnum(hints["dc_gain"], 9),
        "dc_gain_db": jnum(hints["dc_gain_db"], 8),
        "open_loop_has_rhp_poles": hints["open_loop_has_rhp_poles"],
        "open_loop_has_rhp_zeros": hints["open_loop_has_rhp_zeros"],
        "non_minimum_phase": hints["open_loop_has_rhp_zeros"],
        "rhp_pole_count": hints["rhp_pole_count"],
        "rhp_zero_count": hints["rhp_zero_count"],
        "imaginary_axis_pole_count": hints["imaginary_axis_pole_count"],
        "near_pole_zero_cancellations": hints["near_pole_zero_cancellations"],
        "roots_converged": sys_obj.roots_converged,
        "closed_loop_stable": cl_info["closed_loop_stable"],
        "closed_loop_marginal": cl_info["closed_loop_marginal"],
        "closed_loop_poles": cl_info["closed_loop_poles"],
        "closed_loop_poles_evaluated": cl_info["closed_loop_poles_evaluated"],
        "closed_loop_note": cl_info["closed_loop_note"],
        "closed_loop_dc_gain": jnum(t_dc, 9),
        "closed_loop_dc_gain_note": t_dc_note,
    }
    if sys_obj.model == "fopdt":
        system_json["model_parameters"] = {"K": jnum(model_params.get("gain"), 9), "tau_s": jnum(model_params.get("tau"), 9), "theta_s": jnum(sys_obj.delay, 9)}
    elif sys_obj.model == "integrator-lag":
        system_json["model_parameters"] = {"K": jnum(model_params.get("gain"), 9), "lags_s": [jnum(v, 9) for v in model_params.get("lags", [])], "delay_s": jnum(sys_obj.delay, 9)}

    margins_json: Dict[str, Any] = {
        "gain_margin_db": jnum(gain_margin_db, 8),
        "gain_margin_linear": jnum(gain_margin_linear, 9),
        "gain_margin_infinite": gain_margin_infinite,
        "phase_crossover_hz": phase_crossover_hz,
        "phase_margin_deg": jnum(phase_margin_deg, 8),
        "gain_crossover_hz": gain_crossover_hz,
        "delay_margin_s": jnum(delay_margin_s, 9),
        "bandwidth_hz": bw_info.get("bandwidth_hz"),
        "bandwidth_rad_s": bw_info.get("bandwidth_rad_s"),
        "bandwidth_reason": bw_info.get("reason"),
        "closed_loop_dc_gain": jnum(t_dc, 9),
        "closed_loop_dc_gain_db": jnum(20.0 * math.log10(abs(t_dc)), 8) if (t_dc is not None and t_dc != 0.0) else None,
        "phase_margin_undefined_reason": pm_reason,
        "phase_crossover_list": phase_entries,
        "gain_crossover_list": gain_entries,
        "definitions": margin_defs,
    }

    inputs_echo: Dict[str, Any] = {
        "model": model,
        "num_input": args.num if model != "poly" else None,
        "den_input": args.den if model != "poly" else None,
        "gain": jnum(model_params.get("gain"), 9) if model in ("fopdt", "integrator-lag") else None,
        "tau_s": jnum(model_params.get("tau"), 9) if model == "fopdt" else None,
        "lags_s": [jnum(v, 9) for v in model_params.get("lags", [])] if model == "integrator-lag" else None,
        "delay_s": jnum(delay, 9),
        "freq_min_hz": jnum(fmin, 9),
        "freq_max_hz": jnum(fmax, 9),
        "freq_min_source": freq_source["freq_min_source"],
        "freq_max_source": freq_source["freq_max_source"],
        "points": points,
        "spacing": spacing,
        "pid_methods": getattr(args, "pid_methods", None),
        "pid_type": (getattr(args, "pid_type", "pid") or "pid"),
        "imc_lambda_s": jnum(getattr(args, "imc_lambda", None), 9),
        "step_points": getattr(args, "step_points", 101) or 101,
        "step_t_end_s_input": jnum(getattr(args, "step_t_end", None), 9),
    }
    if model == "poly":
        inputs_echo["num_input"] = args.num
        inputs_echo["den_input"] = args.den

    units = {
        "frequency": "Hz",
        "omega": "rad/s",
        "magnitude": "dB（20·log10|G|）",
        "phase": "deg（连续展开相位）",
        "gain_margin": "dB（线性增益单位无量纲）",
        "phase_margin": "deg",
        "delay": "s",
        "delay_margin": "s",
        "bandwidth": "Hz",
        "time": "s",
        "Kp": "控制器输出量纲 / 误差量纲（与对象增益量纲互为倒数）",
        "Ki": "Kp/s",
        "Kd": "Kp·s",
        "Ti_s": "s",
        "Td_s": "s",
    }

    result: Dict[str, Any] = {
        "schema": "test-control-calc/control-frequency/v1",
        "tool": TOOL_NAME,
        "version": TOOL_VERSION,
        "command": "control-frequency",
        "model": "classic-frequency-response-margins-step-response-pid-initial",
        "disclaimer": DISCLAIMER,
        "metadata": {
            "generated_at": _utc_now(),
            "scan": {
                "grid_points": scan_meta["grid_points"],
                "grid_min_omega_rad_s": jnum(scan_meta["grid_min_omega_rad_s"], 9),
                "grid_max_omega_rad_s": jnum(scan_meta["grid_max_omega_rad_s"], 9),
                "truncated_gain_crossovers": scan_meta["truncated_gain_crossovers"],
                "truncated_phase_crossovers": scan_meta["truncated_phase_crossovers"],
                "gain_magnitude_identically_one": scan_meta["gain_magnitude_identically_one"],
            },
        },
        "inputs": inputs_echo,
        "units": units,
        "system": system_json,
        "freq_hz": freq_hz_arr,
        "magnitude_db": mag_db_arr,
        "phase_deg": phase_deg_arr,
        "margins": margins_json,
        "step_response": step_obj,
        "pid": pid_obj,
        "assumptions": assumptions,
        "warnings": warnings,
        "not_evaluated": not_evaluated,
    }
    md = _render_control_md(result)
    return result, md


def _render_control_md(res: Dict[str, Any]) -> str:
    sys_j = res["system"]
    m = res["margins"]
    step = res["step_response"]
    inp = res["inputs"]
    L: List[str] = []
    L.append("# 控制系统频域分析报告（test-control-calc / control-frequency）")
    L.append("")
    L.append(f"- 工具版本：{res['tool']} {res['version']}　生成时间（UTC）：{res['metadata']['generated_at']}")
    L.append(f"- 声明：{res['disclaimer']}")
    L.append("")
    L.append("## 1. 输入与模型")
    L.append("")
    L.append("| 项目 | 值 |")
    L.append("|---|---|")
    L.append(f"| 模型 | {sys_j['model']} |")
    L.append(f"| 分子系数（升幂） | {_fmt_coeff_list(sys_j['num_ascending'])} |")
    L.append(f"| 分母系数（升幂） | {_fmt_coeff_list(sys_j['den_ascending'])} |")
    L.append(f"| 纯延时 delay | {fmt(sys_j['delay_s'], 6)} s |")
    L.append(f"| 阶数 / 相对阶 | {sys_j['order']} / {sys_j['relative_degree']} |")
    L.append(f"| 积分环节阶数 | {sys_j['integrator_order']} |")
    L.append(f"| 开环极点 | {_fmt_roots(sys_j['poles'])} |")
    L.append(f"| 开环零点 | {_fmt_roots(sys_j['zeros'])} |")
    L.append(f"| 开环直流增益 | {fmt(sys_j['dc_gain'])}（{fmt(sys_j['dc_gain_db'])} dB） |")
    L.append(f"| 右半平面极点 / 零点 | {sys_j['rhp_pole_count']} / {sys_j['rhp_zero_count']} |")
    if sys_j["closed_loop_poles_evaluated"]:
        L.append(f"| 闭环极点（den+num） | {_fmt_roots(sys_j['closed_loop_poles'])} |")
        L.append(f"| 闭环稳定 / 临界 | {_fmt_bool_or_na(sys_j['closed_loop_stable'])} / {_fmt_bool_or_na(sys_j['closed_loop_marginal'])} |")
    else:
        L.append(f"| 闭环稳定性 | 未判定（{sys_j['closed_loop_note']}） |")
    L.append("")
    L.append("## 2. 频域裕度与带宽")
    L.append("")
    L.append("| 指标 | 数值 | 单位 |")
    L.append("|---|---|---|")
    L.append(f"| 增益裕度 GM | {fmt(m['gain_margin_db'])} | dB（线性 {fmt(m['gain_margin_linear'])}） |")
    L.append(f"| 相位穿越频率 | {fmt(m['phase_crossover_hz'])} | Hz |")
    L.append(f"| 相位裕度 PM | {fmt(m['phase_margin_deg'])} | deg |")
    L.append(f"| 增益穿越频率 | {fmt(m['gain_crossover_hz'])} | Hz |")
    L.append(f"| 延迟裕度 DM | {fmt(m['delay_margin_s'])} | s |")
    L.append(f"| 闭环 −3 dB 带宽 | {fmt(m['bandwidth_hz'])} | Hz（{fmt(m['bandwidth_rad_s'])} rad/s） |")
    L.append(f"| 闭环直流增益 | {fmt(m['closed_loop_dc_gain'])} | （{fmt(m['closed_loop_dc_gain_db'])} dB） |")
    L.append("")
    L.append(f"- 增益裕度不穿越（视为 ∞）：{_fmt_bool_or_na(m['gain_margin_infinite'])}")
    if m.get("phase_margin_undefined_reason"):
        L.append(f"- 相位裕度说明：{m['phase_margin_undefined_reason']}")
    if m.get("bandwidth_reason"):
        L.append(f"- 带宽说明：{m['bandwidth_reason']}")
    if len(m["phase_crossover_list"]) > 0:
        L.append("")
        L.append("### 相位穿越列表")
        L.append("")
        L.append("| # | 频率 (Hz) | ω (rad/s) | 幅值 (dB) | 增益裕度 (dB) | 相位 (°) |")
        L.append("|---|---|---|---|---|---|")
        for i, e in enumerate(m["phase_crossover_list"], 1):
            L.append(
                f"| {i} | {fmt(e['freq_hz'])} | {fmt(e['omega_rad_s'])} | {fmt(e['magnitude_db'])} | {fmt(e['gain_margin_db'])} | {fmt(e['phase_deg'])} |"
            )
    if len(m["gain_crossover_list"]) > 0:
        L.append("")
        L.append("### 增益穿越列表")
        L.append("")
        L.append("| # | 频率 (Hz) | ω (rad/s) | 幅值 (dB) | 相位 (°) | 相位裕度 (°) | 延迟裕度 (s) |")
        L.append("|---|---|---|---|---|---|---|")
        for i, e in enumerate(m["gain_crossover_list"], 1):
            L.append(
                f"| {i} | {fmt(e['freq_hz'])} | {fmt(e['omega_rad_s'])} | {fmt(e['magnitude_db'])} | {fmt(e['phase_deg'])} | {fmt(e['phase_margin_deg'])} | {fmt(e['delay_margin_s'])} |"
            )
    L.append("")
    n_pts = len(res["freq_hz"])
    L.append(f"Bode 采样：共 {n_pts} 点，频率范围 {fmt(res['freq_hz'][0])} ~ {fmt(res['freq_hz'][-1])} Hz（{inp['spacing']} 间隔）；")
    L.append("完整 `freq_hz[]` / `magnitude_db[]` / `phase_deg[]` 数组请使用 `--json` 或 `--out-json`（契约见 references/json_contract.md）。")
    L.append("")
    L.append("## 3. 闭环阶跃响应（单位负反馈，单位阶跃输入）")
    L.append("")
    if step.get("available", False):
        L.append(f"- 方法：{step['method']}")
        L.append(f"- 时间范围：0 ~ {fmt(step['t_end_s'])} s（{step['t_end_source']}），采样点 {step['points']}，稳态末值 {fmt(step['final_value'])}，最大 {fmt(step['max_value'])}，最小 {fmt(step['min_value'])}")
        L.append(f"- 内部步长：{fmt(step['dt_internal_s'])} s，每输出区间子步数 {step['substeps_per_output_interval']}；近似：{_fmt_bool_or_na(step['approximate'])}")
        L.append("- 完整 `step_response.t[]` / `step_response.y[]` 见 JSON 输出。")
    else:
        L.append(f"- 阶跃响应不可用：{step.get('reason', '未知原因')}")
    L.append("")
    L.append("## 4. PID 整定初值")
    L.append("")
    pid = res.get("pid")
    if pid is None:
        L.append("- 未请求（使用 `--pid-methods zn` 或 `--pid-methods zn,imc` 开启）")
    else:
        L.append(f"- 控制器类型：{pid['type']}；{pid['form']}")
        for group_key, group_label, sub_label in (
            ("zn", "Ziegler–Nichols", None),
        ):
            if group_key in pid:
                for sub_key, sub_title in (("closed_loop", "闭环临界比例度法"), ("reaction_curve", "开环反应曲线法（FOPDT）")):
                    blk = pid[group_key].get(sub_key)
                    if not blk:
                        continue
                    _append_pid_md(L, f"{group_label} · {sub_title}", blk)
        if "imc" in pid:
            _append_pid_md(L, "IMC-PID（FOPDT）", pid["imc"])
        L.append("")
        for note in pid.get("notes", []):
            L.append(f"- 说明：{note}")
    L.append("")
    L.append("## 5. 假设与简化")
    L.append("")
    for a in res["assumptions"]:
        L.append(f"- {a}")
    L.append("")
    L.append("## 6. 警告与边界提示")
    L.append("")
    if res["warnings"]:
        for w in res["warnings"]:
            L.append(f"- {w}")
    else:
        L.append("- 无")
    L.append("")
    L.append("## 7. 未评估项")
    L.append("")
    for n in res["not_evaluated"]:
        L.append(f"- {n}")
    L.append("")
    L.append("## 8. 免责声明")
    L.append("")
    L.append(res["disclaimer"])
    return "\n".join(L)


def _fmt_roots(roots: Optional[List[Dict[str, Any]]]) -> str:
    if roots is None:
        return "—"
    if not roots:
        return "无"
    parts = []
    for r in roots:
        re_v = r["re"]
        im_v = r["im"]
        if im_v == 0 or im_v is None:
            parts.append(f"{fmt(re_v)}")
        else:
            sign = "+" if im_v >= 0 else "−"
            parts.append(f"{fmt(re_v)}{sign}j{fmt(abs(im_v))}")
    return "; ".join(parts)


def _append_pid_md(L: List[str], title: str, blk: Dict[str, Any]) -> None:
    L.append("")
    L.append(f"### {title}")
    L.append("")
    if not blk.get("available"):
        L.append(f"- 不适用：{blk.get('reason')}")
        return
    cg = blk["controller_gain"]
    L.append(f"- **Kp = {fmt(cg['Kp'], 6)}**，Ki = {fmt(cg['Ki'], 6)}，Kd = {fmt(cg['Kd'], 6)}，Ti = {fmt(cg['Ti_s'], 6)} s，Td = {fmt(cg['Td_s'], 6)} s")
    params = blk.get("parameters") or {}
    if params:
        L.append("- 中间量：" + "，".join(f"{k}={fmt(v, 6)}" for k, v in params.items()))
    for k, v in (blk.get("formulas") or {}).items():
        L.append(f"- 公式 {k}：{v}")
    for c in blk.get("conditions", []):
        L.append(f"- 适用条件：{c}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _translate_argparse_error(msg: str) -> str:
    m = re.match(r"the following arguments are required: (.+)", msg)
    if m:
        names = m.group(1)
        if names.strip() == "command":
            names = "子命令（acquisition-plan 或 control-frequency）"
        return f"缺少必需参数：{names}"
    m = re.match(r"unrecognized arguments: (.+)", msg)
    if m:
        return f"无法识别的参数：{m.group(1)}"
    m = re.match(r"argument (.+?): expected one argument", msg)
    if m:
        return f"参数 {m.group(1)} 缺少取值"
    m = re.match(r"argument (.+?): invalid choice: '?([^' (]+)'? \(choose from (.+)\)", msg)
    if m:
        return f"参数 {m.group(1)} 取值非法：{m.group(2)}（可选：{m.group(3)}）"
    m = re.match(r"argument (.+?): invalid (\w+) value: (.+)", msg)
    if m:
        return f"参数 {m.group(1)} 的 {m.group(2)} 取值非法：{m.group(3)}"
    return f"命令行参数错误：{msg}"


class ZhArgumentParser(argparse.ArgumentParser):
    def error(self, message):  # type: ignore[override]
        self.exit(EXIT_INPUT, f"参数错误：{_translate_argparse_error(message)}\n使用 --help 查看用法。\n")


def _add_io_options(p: argparse.ArgumentParser) -> None:
    p.add_argument("--json", action="store_true", help="把完整结构化结果以 JSON 打印到标准输出（优先于 Markdown 输出）")
    p.add_argument("--out-json", metavar="PATH", help="把结构化结果写入 JSON 文件（UTF-8；目录必须已存在）")
    p.add_argument("--out-md", metavar="PATH", help="把中文 Markdown 报告写入文件（UTF-8；目录必须已存在）")
    p.add_argument("--quiet", action="store_true", help="不向标准输出打印 Markdown 报告（文件输出与 --json 不受影响）")


def build_parser() -> argparse.ArgumentParser:
    parser = ZhArgumentParser(
        prog="test_control_calc.py",
        description="test-control-calc：测试测量与控制计算（纯标准库）。子命令：acquisition-plan、control-frequency。",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_acq = sub.add_parser(
        "acquisition-plan",
        help="采集系统参数核算：采样率、抗混叠滤波、ADC 位数/量化、误差合成",
        description="采集系统参数核算：由 f_max、允许幅值误差/SNR、传感器量程精度、ADC 位数等计算最低采样率、抗混叠滤波截止/阶数与误差合成。",
    )
    p_acq.add_argument("--f-max", type=float, required=True, metavar="HZ", help="信号最高频率 f_max（Hz，>0，必需）")
    p_acq.add_argument("--amp-error-pct", type=float, metavar="PCT", help="允许幅值误差（%%，相对被关注信号分量幅值；与 --snr-db 至少给一个）")
    p_acq.add_argument("--snr-db", type=float, metavar="DB", help="允许/要求信噪比（dB）；等效幅值误差=100·10^(-SNR/20)%%")
    p_acq.add_argument("--protection-factor", type=float, default=2.0, metavar="K", help="采样保护系数 k（>1.0，fs_min=2·f_max·k；默认 2.0）")
    p_acq.add_argument("--sampling-rate", type=float, metavar="HZ", help="实际给定采样率（Hz，必须严格大于 2·f_max；缺省取最低采样率）")
    p_acq.add_argument("--filter-cutoff", type=float, metavar="HZ", help="抗混叠 Butterworth 低通截止频率 fc（Hz；缺省自动推荐）")
    p_acq.add_argument("--filter-order", type=int, metavar="N", help="抗混叠 Butterworth 阶数（1..50；缺省按预算推荐）")
    p_acq.add_argument("--alias-error-pct", type=float, metavar="PCT", help="混叠误差预算（%%；缺省取允许幅值误差预算）")
    p_acq.add_argument("--passband-error-pct", type=float, metavar="PCT", help="带内衰减预算（%%；缺省取允许幅值误差预算）")
    p_acq.add_argument("--adc-bits", type=int, metavar="N", help="ADC 位数 N（1..32）")
    p_acq.add_argument("--adc-range", type=float, metavar="V", help="ADC 输入电压量程（满量程幅值，V；可选，用于 LSB 电压换算）")
    p_acq.add_argument("--adc-sinad-db", type=float, metavar="DB", help="实测 SINAD/SNR（dB；可选，用于 ENOB=(SINAD-1.76)/6.02）")
    p_acq.add_argument("--target-snr-db", type=float, metavar="DB", help="目标 SNR（dB；用于推算最小位数 N≥(SNR-1.76)/6.02）")
    p_acq.add_argument("--quant-error-pct", type=float, metavar="PCT", help="允许量化误差（%%FS；用于推算最小位数）")
    p_acq.add_argument("--quant-error-mode", choices=["max", "rms"], default="max", help="量化误差模式：max=±q/2 最大误差，rms=q/√12")
    p_acq.add_argument("--sensor-range", type=float, metavar="FS", help="传感器满量程值（可测幅值上限；±10 V 填 10，0–5 V 填 5）")
    p_acq.add_argument("--signal-amplitude", type=float, metavar="A", help="被关注信号峰值（工程单位；用于占满量程比例与误差折算）")
    p_acq.add_argument("--sensor-accuracy-pct", type=float, metavar="PCT", help="单个传感器精度（%%FS）")
    p_acq.add_argument("--sensor-count", type=int, default=1, metavar="M", help="参与同一被测量的相同传感器数量（默认 1）")
    p_acq.add_argument("--sensor-combine", choices=["sum", "mean"], default="sum", help="多传感器合成方式：sum=输出相加（最坏×M，RSS×√M）；mean=取平均（最坏×1，RSS/√M）")
    p_acq.add_argument("--channels", type=int, default=1, metavar="C", help="采集通道数（默认 1）")
    p_acq.add_argument("--error-source", action="append", metavar="NAME=PCT", help="附加误差源（%%FS，可重复指定，如 gain_nonlin=0.05）")
    _add_io_options(p_acq)

    p_ctl = sub.add_parser(
        "control-frequency",
        help="控制系统频域分析：Bode 采样、裕度/带宽/延迟裕度、阶跃响应、PID 初值",
        description="控制系统频域分析：输入传递函数分子/分母系数（或 FOPDT/积分+惯性模型），输出 Bode 采样数组、裕度、带宽、阶跃响应与 ZN/IMC PID 初值。",
    )
    p_ctl.add_argument("--model", choices=["poly", "fopdt", "integrator-lag"], default="poly", help="模型类型：poly（默认，--num/--den）、fopdt（--gain --tau --delay）、integrator-lag（--gain --lags）")
    p_ctl.add_argument("--num", metavar="COEFFS", help="分子系数（升幂，逗号/空格分隔，如 1 或 [1,2,0]）")
    p_ctl.add_argument("--den", metavar="COEFFS", help="分母系数（升幂，如 1,2,1 表示 1+2s+s^2）")
    p_ctl.add_argument("--gain", type=float, metavar="K", help="模型增益 K（fopdt / integrator-lag 模型）")
    p_ctl.add_argument("--tau", type=float, metavar="S", help="FOPDT 时间常数 τ（s，>0）")
    p_ctl.add_argument("--lags", metavar="T1,T2", help="integrator-lag 模型时间常数列表（s，均>0，逗号分隔）")
    p_ctl.add_argument("--delay", type=float, default=0.0, metavar="S", help="纯延时 θ（s，≥0；FOPDT 的 θ 以及任意模型的额外延时）")
    p_ctl.add_argument("--freq-min", type=float, metavar="HZ", help="Bode 采样最低频率（Hz；缺省自动）")
    p_ctl.add_argument("--freq-max", type=float, metavar="HZ", help="Bode 采样最高频率（Hz；缺省自动）")
    p_ctl.add_argument("--points", type=int, default=200, metavar="N", help="Bode 采样点数（2..20000，默认 200）")
    p_ctl.add_argument("--spacing", choices=["log", "lin"], default="log", help="频率间隔：log（默认，对数）或 lin（线性）")
    p_ctl.add_argument("--pid-methods", metavar="LIST", help="请求 PID 初值的方法（逗号分隔：zn、imc，如 zn,imc）；缺省不输出 PID")
    p_ctl.add_argument("--pid-type", choices=["pi", "pid"], default="pid", help="PID 类型：pi 或 pid（默认 pid）")
    p_ctl.add_argument("--imc-lambda", type=float, metavar="S", help="IMC 期望闭环时间常数 λ（s，>0；缺省 max(0.8θ, 0.1τ)）")
    p_ctl.add_argument("--step-points", type=int, default=101, metavar="N", help="阶跃响应输出点数（2..5001，默认 101）")
    p_ctl.add_argument("--step-t-end", type=float, metavar="S", help="阶跃响应仿真时长（s，>0；缺省按闭环动态自动估计）")
    _add_io_options(p_ctl)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "acquisition-plan":
            result, md = compute_acquisition_plan(args)
        elif args.command == "control-frequency":
            result, md = compute_control_frequency(args)
        else:
            raise InputError(f"未知子命令：{args.command}")
        _emit(args, result, md)
        return EXIT_OK
    except InputError as exc:
        print(f"输入错误：{exc}", file=sys.stderr)
        return EXIT_INPUT
    except SystemExit:
        raise
    except Exception as exc:  # noqa: BLE001
        print(f"运行时错误：{type(exc).__name__}: {exc}", file=sys.stderr)
        return EXIT_RUNTIME


if __name__ == "__main__":
    raise SystemExit(main())
