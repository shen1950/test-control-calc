#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""test-control-calc 标准库 unittest 测试：手算校核、边界、JSON 契约、文件输出与退出码。"""
import contextlib
import io
import json
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS = str(ROOT / "scripts")
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)

import test_control_calc as calc  # noqa: E402


def run_cli(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = calc.main(argv)
        except SystemExit as exc:
            rc = exc.code if isinstance(exc.code, int) else 1
    return rc, out.getvalue(), err.getvalue()


def run_json(argv):
    rc, out, err = run_cli(list(argv) + ["--json"])
    if rc != 0:
        raise AssertionError(f"CLI failed rc={rc}, stderr={err!r}")
    return json.loads(out)


class TestPolynomialAndMatrix(unittest.TestCase):
    def test_poly_roots_cubic(self):
        roots, ok = calc._poly_roots([6.0, 11.0, 6.0, 1.0])  # (s+1)(s+2)(s+3)
        self.assertTrue(ok)
        self.assertEqual(len(roots), 3)
        vals = sorted(r.real for r in roots)
        self.assertAlmostEqual(vals[0], -3.0, places=7)
        self.assertAlmostEqual(vals[1], -2.0, places=7)
        self.assertAlmostEqual(vals[2], -1.0, places=7)
        for r in roots:
            self.assertLess(abs(r.imag), 1e-7)

    def test_poly_roots_complex_zero_repeated(self):
        roots, ok = calc._poly_roots([0.0, 1.0, 1.0])  # s(s+1)
        self.assertTrue(ok)
        vals = sorted(r.real for r in roots)
        self.assertAlmostEqual(vals[0], -1.0, places=8)
        self.assertAlmostEqual(vals[1], 0.0, places=8)
        roots, ok = calc._poly_roots([1.0, 0.0, 1.0])  # s^2+1
        self.assertTrue(ok)
        ims = sorted(r.imag for r in roots)
        self.assertAlmostEqual(ims[0], -1.0, places=8)
        self.assertAlmostEqual(ims[1], 1.0, places=8)
        roots, ok = calc._poly_roots([1.0, 2.0, 1.0])  # (s+1)^2
        self.assertTrue(ok)
        for r in roots:
            self.assertAlmostEqual(r.real, -1.0, places=6)
            self.assertLess(abs(r.imag), 1e-5)

    def test_mat_expm_nilpotent_and_zero(self):
        E = calc._mat_expm([[0.0, 1.0], [0.0, 0.0]])
        self.assertAlmostEqual(E[0][0], 1.0, places=12)
        self.assertAlmostEqual(E[0][1], 1.0, places=12)
        self.assertAlmostEqual(E[1][0], 0.0, places=12)
        self.assertAlmostEqual(E[1][1], 1.0, places=12)
        Z = calc._mat_expm([[0.0, 0.0], [0.0, 0.0]])
        self.assertEqual(Z, [[1.0, 0.0], [0.0, 1.0]])


class TestAcquisitionPlan(unittest.TestCase):
    def acq(self, *args):
        return run_json(["acquisition-plan", *args])

    def test_recommended_design_hand_calc(self):
        d = self.acq("--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56", "--adc-bits", "12")
        s = d["sampling"]
        self.assertEqual(d["schema"], "test-control-calc/acquisition-plan/v1")
        self.assertAlmostEqual(s["nyquist_rate_hz"], 2000.0, places=9)
        self.assertAlmostEqual(s["min_sampling_rate_hz"], 5120.0, places=9)
        self.assertAlmostEqual(s["sampling_rate_hz"], 5120.0, places=9)
        self.assertAlmostEqual(s["image_frequency_hz"], 4120.0, places=9)
        f = d["anti_aliasing_filter"]
        self.assertEqual(f["design_mode"], "recommended_design")
        # 独立手算：A_s=40 dB, A_p=-20log10(0.99)
        a_s = 40.0
        a_p = -20.0 * math.log10(0.99)
        c_s = 10.0 ** (0.1 * a_s) - 1.0
        c_p = 10.0 ** (0.1 * a_p) - 1.0
        n_raw = math.log10(c_s / c_p) / (2.0 * math.log10(4120.0 / 1000.0))
        self.assertAlmostEqual(f["order_raw_design"], n_raw, places=6)
        n = math.ceil(n_raw)
        self.assertEqual(f["order"], n)
        self.assertEqual(n, 5)
        fc = 1000.0 / (c_p ** (1.0 / (2.0 * n)))
        self.assertAlmostEqual(f["cutoff_hz"], fc, places=6)
        self.assertAlmostEqual(f["cutoff_hz"], 1476.52815, places=3)
        self.assertAlmostEqual(f["alias_error_pct"], 100.0 / math.sqrt(1.0 + (4120.0 / fc) ** (2 * n)), places=6)
        self.assertAlmostEqual(f["passband_droop_pct"], 1.0, places=5)
        self.assertTrue(f["meets_alias_budget"])
        self.assertTrue(f["meets_passband_budget"])
        self.assertTrue(f["feasible"])
        self.assertLessEqual(f["alias_error_pct"], 1.0 + 1e-6)
        self.assertGreaterEqual(f["required_stopband_attenuation_db"], 40.0)
        self.assertEqual(f["min_order_for_alias"], 5)
        self.assertEqual(f["min_order_for_passband"], 5)
        self.assertTrue(len(d["recommendations"]) >= 3)
        self.assertTrue(any("Butterworth" in a for a in d["assumptions"]))
        self.assertTrue(len(d["not_evaluated"]) >= 3)

    def test_snr_budget_equivalent_amplitude_error(self):
        d = self.acq("--f-max", "1000", "--snr-db", "40", "--adc-bits", "12")
        eb = d["error_budget"]
        self.assertAlmostEqual(eb["amplitude_error_budget_pct"], 1.0, places=9)
        self.assertIn("snr-db", eb["amplitude_error_budget_source"])
        self.assertAlmostEqual(eb["snr_equivalent_amplitude_error_pct"], 1.0, places=9)
        # 两种预算给法在相同数值下 filter 一致
        d2 = self.acq("--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12")
        self.assertAlmostEqual(d["anti_aliasing_filter"]["order"], d2["anti_aliasing_filter"]["order"])
        self.assertAlmostEqual(d["anti_aliasing_filter"]["cutoff_hz"], d2["anti_aliasing_filter"]["cutoff_hz"], places=6)

    def test_filter_order_from_cutoff_typical(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56",
            "--sampling-rate", "10000", "--filter-cutoff", "1500", "--adc-bits", "12",
        )
        f = d["anti_aliasing_filter"]
        self.assertEqual(f["design_mode"], "order_from_cutoff")
        f_img = 9000.0
        # 混叠：n >= ln(1/eps^2 - 1)/(2 ln(f_img/fc))
        raw_alias = math.log(1.0 / 0.01**2 - 1.0) / (2.0 * math.log(f_img / 1500.0))
        self.assertAlmostEqual(f["order_raw_alias"], raw_alias, places=6)
        self.assertEqual(f["min_order_for_alias"], math.ceil(raw_alias))
        # 带内：n >= ln(1/(1-eps)^2 - 1)/(2 ln(f_max/fc))
        raw_pass = math.log(1.0 / 0.99**2 - 1.0) / (2.0 * math.log(1000.0 / 1500.0))
        self.assertAlmostEqual(f["order_raw_passband"], raw_pass, places=6)
        self.assertEqual(f["min_order_for_passband"], math.ceil(raw_pass))
        self.assertEqual(f["order"], max(math.ceil(raw_alias), math.ceil(raw_pass)))
        self.assertTrue(f["feasible"])
        self.assertTrue(f["meets_alias_budget"])
        self.assertTrue(f["meets_passband_budget"])
        self.assertEqual(d["sampling"]["sampling_rate_hz"], 10000.0)
        self.assertEqual(d["sampling"]["image_frequency_hz"], 9000.0)

    def test_cutoff_equal_fmax_passband_infeasible(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56",
            "--sampling-rate", "10000", "--filter-cutoff", "1000", "--adc-bits", "12",
        )
        f = d["anti_aliasing_filter"]
        self.assertEqual(f["design_mode"], "order_from_cutoff")
        self.assertEqual(f["min_order_for_alias"], 3)  # ceil(ln(9999)/(2 ln 9)) = 3
        self.assertFalse(f["feasible"])
        self.assertIsNone(f["order"])
        self.assertTrue(any("29.29" in w or "截止频率等于 f_max" in w for w in d["warnings"]))

    def test_actual_filter_evaluation(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56",
            "--filter-cutoff", "1000", "--filter-order", "4", "--adc-bits", "12",
        )
        f = d["anti_aliasing_filter"]
        self.assertEqual(f["design_mode"], "evaluate_actual")
        self.assertEqual(f["order"], 4)
        expected_alias = 100.0 / math.sqrt(1.0 + (4120.0 / 1000.0) ** 8)
        self.assertAlmostEqual(f["alias_error_pct"], expected_alias, places=6)
        self.assertAlmostEqual(f["alias_error_pct"], 0.3471, places=3)
        self.assertTrue(f["meets_alias_budget"])
        expected_droop = (1.0 - 1.0 / math.sqrt(2.0)) * 100.0
        self.assertAlmostEqual(f["passband_droop_pct"], expected_droop, places=6)
        self.assertFalse(f["meets_passband_budget"])
        self.assertFalse(f["feasible"])
        self.assertTrue(any("带内衰减" in w for w in d["warnings"]))

    def test_order_without_cutoff_defaults_fmax_warning(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56",
            "--filter-order", "4", "--adc-bits", "12",
        )
        f = d["anti_aliasing_filter"]
        self.assertTrue(f["cutoff_defaulted"])
        self.assertAlmostEqual(f["cutoff_hz"], 1000.0, places=9)
        self.assertTrue(any("未指定 --filter-cutoff" in w for w in d["warnings"]))

    def test_adc_12bit_quantization_and_ideal_snr(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--adc-range", "10", "--sensor-range", "10",
        )
        a = d["adc"]
        q_pct = 100.0 / 4096.0
        self.assertAlmostEqual(a["lsb_pct_fs"], q_pct, places=9)
        self.assertAlmostEqual(a["quantization_max_error_pct_fs"], q_pct / 2.0, places=9)
        self.assertAlmostEqual(a["quantization_rms_error_pct_fs"], 100.0 / (4096.0 * math.sqrt(12.0)), places=9)
        self.assertAlmostEqual(a["ideal_snr_db"], 6.02 * 12 + 1.76, places=9)
        self.assertAlmostEqual(a["lsb_volts"], 10.0 / 4096.0, places=9)
        self.assertAlmostEqual(a["lsb_engineering_units"], 10.0 / 4096.0, places=9)
        self.assertIsNone(a["recommended_min_bits"])

    def test_adc_min_bits_from_target_snr_and_quant_error(self):
        # SNR -> Nmin = ceil((75 - 1.76)/6.02) = 13
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--target-snr-db", "75",
        )
        self.assertEqual(d["adc"]["min_bits_for_snr"], 13)
        self.assertEqual(d["adc"]["recommended_min_bits"], 13)
        self.assertFalse(d["adc"]["meets_min_bits"])
        self.assertTrue(any("低于要求的最小位数" in w for w in d["warnings"]))
        # 恰好 74 dB -> 12 bit
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--target-snr-db", "74",
        )
        self.assertEqual(d["adc"]["min_bits_for_snr"], 12)
        self.assertTrue(d["adc"]["meets_min_bits"])
        # 量化误差最大模式：0.01%FS -> ceil(log2(50/0.01)) = ceil(12.2877) = 13
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1",
            "--quant-error-pct", "0.01", "--quant-error-mode", "max",
        )
        self.assertEqual(d["adc"]["min_bits_for_quant_error"], 13)
        self.assertEqual(d["adc"]["bits_used"], 13)
        # RMS 模式：0.01%FS -> ceil(log2(100/(0.01*sqrt(12)))) = ceil(11.495) = 12
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1",
            "--quant-error-pct", "0.01", "--quant-error-mode", "rms",
        )
        self.assertEqual(d["adc"]["min_bits_for_quant_error"], 12)
        self.assertEqual(d["adc"]["bits_used"], 12)

    def test_enob_from_sinad(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--adc-sinad-db", "70",
        )
        enob = (70.0 - 1.76) / 6.02
        self.assertAlmostEqual(d["adc"]["enob_from_sinad"], enob, places=6)
        self.assertTrue(any("ENOB" in w for w in d["warnings"]))

    def test_sensor_composite_sum_and_mean(self):
        d_sum = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56",
            "--adc-bits", "12", "--sensor-range", "10", "--signal-amplitude", "8",
            "--sensor-accuracy-pct", "0.1", "--sensor-count", "4", "--sensor-combine", "sum",
        )
        items = {it["name"]: it for it in d_sum["error_budget"]["full_scale_items"]}
        self.assertAlmostEqual(items["sensor_accuracy"]["worst_case_pct_fs"], 0.4, places=9)
        self.assertAlmostEqual(items["sensor_accuracy"]["rss_pct_fs"], 0.2, places=9)
        q_max = 50.0 / 4096.0
        q_rms = 100.0 / (4096.0 * math.sqrt(12.0))
        self.assertAlmostEqual(items["adc_quantization"]["worst_case_pct_fs"], q_max, places=9)
        self.assertAlmostEqual(items["adc_quantization"]["rss_pct_fs"], q_rms, places=9)
        fc = d_sum["error_budget"]["full_scale_composite"]
        self.assertAlmostEqual(fc["worst_case_pct_fs"], 0.4 + q_max, places=9)
        self.assertAlmostEqual(fc["rss_pct_fs"], math.hypot(0.2, q_rms), places=9)
        # 总误差（相对信号幅值）手算
        scale = 10.0 / 8.0
        f = d_sum["anti_aliasing_filter"]
        exp_rss = math.sqrt((0.2 * scale) ** 2 + (q_rms * scale) ** 2 + f["alias_error_pct"] ** 2 + f["passband_droop_pct"] ** 2)
        exp_worst = (0.4 + q_max) * scale + f["alias_error_pct"] + f["passband_droop_pct"]
        tc = d_sum["error_budget"]["total_composite"]
        self.assertTrue(tc["available"])
        self.assertAlmostEqual(tc["composite_rss_pct_of_signal"], exp_rss, places=5)
        self.assertAlmostEqual(tc["composite_worst_case_pct_of_signal"], exp_worst, places=5)
        self.assertAlmostEqual(tc["scale_fs_to_signal"], scale, places=9)
        self.assertEqual(tc["within_budget_rss"], exp_rss <= 1.0)

        d_mean = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--protection-factor", "2.56",
            "--adc-bits", "12", "--sensor-accuracy-pct", "0.1",
            "--sensor-count", "4", "--sensor-combine", "mean",
        )
        it = {i["name"]: i for i in d_mean["error_budget"]["full_scale_items"]}["sensor_accuracy"]
        self.assertAlmostEqual(it["worst_case_pct_fs"], 0.1, places=9)
        self.assertAlmostEqual(it["rss_pct_fs"], 0.05, places=9)

    def test_extra_error_sources(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--sensor-accuracy-pct", "0.1", "--error-source", "gain_nonlin=0.05",
            "--error-source", "crosstalk=0.02",
        )
        items = {it["name"]: it for it in d["error_budget"]["full_scale_items"]}
        self.assertAlmostEqual(items["gain_nonlin"]["worst_case_pct_fs"], 0.05, places=9)
        self.assertAlmostEqual(items["crosstalk"]["rss_pct_fs"], 0.02, places=9)
        q_max = 50.0 / 4096.0
        q_rms = 100.0 / (4096.0 * math.sqrt(12.0))
        exp_worst = 0.1 + q_max + 0.05 + 0.02
        exp_rss = math.sqrt(0.1**2 + q_rms**2 + 0.05**2 + 0.02**2)
        fc = d["error_budget"]["full_scale_composite"]
        self.assertAlmostEqual(fc["worst_case_pct_fs"], exp_worst, places=9)
        self.assertAlmostEqual(fc["rss_pct_fs"], exp_rss, places=9)

    def test_signal_utilization_and_clipping_warnings(self):
        d_hi = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--sensor-range", "10", "--signal-amplitude", "12",
        )
        self.assertTrue(any("削顶" in w or "超过传感器满量程" in w for w in d_hi["warnings"]))
        d_lo = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--sensor-range", "10", "--signal-amplitude", "0.5",
        )
        self.assertAlmostEqual(d_lo["error_budget"]["full_scale_utilization_pct"], 5.0, places=6)
        self.assertTrue(any("满量程的" in w for w in d_lo["warnings"]))
        d_ok = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--sensor-range", "10", "--signal-amplitude", "8",
        )
        self.assertAlmostEqual(d_ok["error_budget"]["full_scale_utilization_pct"], 80.0, places=6)
        self.assertFalse(any("削顶" in w for w in d_ok["warnings"]))

    def test_missing_signal_amplitude_marks_total_unavailable(self):
        d = self.acq("--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12")
        tc = d["error_budget"]["total_composite"]
        self.assertFalse(tc["available"])
        self.assertIn("--signal-amplitude", tc["reason"])
        self.assertTrue(any("未评估" in x or "总误差" in x for x in d["not_evaluated"]))

    def test_high_order_filter_warning(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "0.1", "--protection-factor", "1.1",
            "--adc-bits", "12",
        )
        f = d["anti_aliasing_filter"]
        self.assertGreater(f["order"], 8)
        self.assertTrue(any("阶数" in w and "较高" in w for w in d["warnings"]))

    def test_sensor_count_exceeds_channels_warning(self):
        d = self.acq(
            "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
            "--sensor-accuracy-pct", "0.1", "--sensor-count", "4", "--channels", "2",
        )
        self.assertTrue(any("大于通道数" in w for w in d["warnings"]))

    def test_acquisition_errors(self):
        cases = [
            (["acquisition-plan", "--amp-error-pct", "1", "--adc-bits", "12"], "缺少必需参数"),
            (["acquisition-plan", "--f-max", "1000", "--adc-bits", "12"], "缺少误差预算"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1"], "缺少 ADC 规格"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
              "--protection-factor", "1.0"], "保护系数"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
              "--sampling-rate", "2000"], "奈奎斯特"),
            (["acquisition-plan", "--f-max", "-5", "--amp-error-pct", "1", "--adc-bits", "12"], "必须 > 0"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
              "--error-source", "badformat"], "NAME=PCT"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
              "--error-source", "=0.1"], "名称不能为空"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
              "--sensor-count", "0"], "sensor-count"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
              "--channels", "0"], "channels"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "0"], "adc-bits"),
            (["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "100", "--adc-bits", "12"], "amp-error-pct"),
            (["acquisition-plan"], "缺少必需参数"),
        ]
        for argv, needle in cases:
            rc, out, err = run_cli(argv)
            self.assertEqual(rc, 2, msg=f"{argv} -> rc={rc}, err={err}")
            self.assertIn(needle, err, msg=f"{argv} -> err={err}")

    def test_acquisition_cli_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            jp = os.path.join(td, "acq.json")
            mp = os.path.join(td, "acq.md")
            argv = ["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12",
                    "--out-json", jp, "--out-md", mp, "--quiet"]
            rc, out, err = run_cli(argv)
            self.assertEqual(rc, 0, msg=err)
            self.assertEqual(out.strip(), "")
            with open(jp, "r", encoding="utf-8") as fh:
                j = json.load(fh)
            self.assertEqual(j["schema"], "test-control-calc/acquisition-plan/v1")
            with open(mp, "r", encoding="utf-8") as fh:
                md = fh.read()
            self.assertIn("# 采集系统参数核算报告", md)
            self.assertIn("免责声明", md)
            # 默认 Markdown 到标准输出
            rc, out, err = run_cli(["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1", "--adc-bits", "12"])
            self.assertEqual(rc, 0)
            self.assertIn("# 采集系统参数核算报告", out)
            self.assertIn("抗混叠滤波器", out)
            # --json 优先于 Markdown
            rc, out, err = run_cli(["acquisition-plan", "--f-max", "1000", "--amp-error-pct", "1",
                                    "--adc-bits", "12", "--json"])
            self.assertEqual(rc, 0)
            self.assertTrue(out.lstrip().startswith("{"))
            self.assertNotIn("NaN", out)


class TestControlFrequency(unittest.TestCase):
    def ctl(self, *args):
        return run_json(["control-frequency", *args])

    def test_integrator_plant_second_order(self):
        d = self.ctl("--num", "1", "--den", "0,1,1")
        self.assertEqual(d["schema"], "test-control-calc/control-frequency/v1")
        m = d["margins"]
        # 手算：ω²(ω²+1)=1 -> ω_gc = sqrt((sqrt(5)-1)/2)
        w_gc = math.sqrt((math.sqrt(5.0) - 1.0) / 2.0)
        pm = 180.0 - 90.0 - math.degrees(math.atan(w_gc))
        self.assertAlmostEqual(m["gain_crossover_hz"], w_gc / (2.0 * math.pi), places=6)
        self.assertAlmostEqual(m["phase_margin_deg"], pm, places=5)
        self.assertIsNone(m["gain_margin_db"])
        self.assertTrue(m["gain_margin_infinite"])
        self.assertIsNone(m["phase_crossover_hz"])
        self.assertAlmostEqual(m["delay_margin_s"], math.radians(pm) / w_gc, places=6)
        w_bw = math.sqrt(1.0 + math.sqrt(5.0) / 2.0 + 0.5) if False else math.sqrt((1.0 + math.sqrt(5.0)) / 2.0)
        # |T|=1/sqrt((1-w^2)^2+w^2) = 1/sqrt(2) -> x^2 - x - 1 = 0 -> x=(1+sqrt5)/2
        self.assertAlmostEqual(m["bandwidth_rad_s"], w_bw, places=6)
        self.assertAlmostEqual(m["bandwidth_hz"], w_bw / (2.0 * math.pi), places=6)
        sysj = d["system"]
        self.assertTrue(sysj["closed_loop_stable"])
        self.assertEqual(sysj["integrator_order"], 1)
        self.assertEqual(len(sysj["poles"]), 2)
        self.assertEqual(len(sysj["closed_loop_poles"]), 2)
        # 阶跃解析解 ζ=0.5
        sr = d["step_response"]
        self.assertTrue(sr["available"])
        self.assertEqual(len(sr["t"]), 101)
        self.assertEqual(len(sr["y"]), 101)
        wn, zeta = 1.0, 0.5
        wd = wn * math.sqrt(1 - zeta**2)
        for idx in (0, 20, 50, 100):
            ti, yi = sr["t"][idx], sr["y"][idx]
            exact = 1.0 - math.exp(-zeta * wn * ti) * (
                math.cos(wd * ti) + (zeta / math.sqrt(1 - zeta**2)) * math.sin(wd * ti)
            )
            self.assertAlmostEqual(yi, exact, places=5)

    def test_pure_integrator(self):
        d = self.ctl("--num", "1", "--den", "0,1")
        m = d["margins"]
        self.assertAlmostEqual(m["phase_margin_deg"], 90.0, places=6)
        self.assertAlmostEqual(m["gain_crossover_hz"], 1.0 / (2.0 * math.pi), places=7)
        self.assertAlmostEqual(m["delay_margin_s"], math.pi / 2.0, places=6)
        self.assertAlmostEqual(m["bandwidth_rad_s"], 1.0, places=6)
        self.assertIsNone(m["gain_margin_db"])
        sr = d["step_response"]
        for idx in (0, 25, 50, 100):
            ti, yi = sr["t"][idx], sr["y"][idx]
            self.assertAlmostEqual(yi, 1.0 - math.exp(-ti), places=5)
        self.assertTrue(any("积分环节" in w for w in d["warnings"]))

    def test_first_order_plant_bandwidth_and_step(self):
        d = self.ctl("--num", "1", "--den", "1,1")
        m = d["margins"]
        self.assertIsNone(m["phase_margin_deg"])
        self.assertIsNone(m["gain_crossover_hz"])
        self.assertIsNone(m["delay_margin_s"])
        self.assertIn("不穿越", m["phase_margin_undefined_reason"])
        self.assertAlmostEqual(m["bandwidth_rad_s"], 2.0, places=6)
        self.assertAlmostEqual(m["bandwidth_hz"], 2.0 / (2.0 * math.pi), places=6)
        self.assertAlmostEqual(m["closed_loop_dc_gain"], 0.5, places=9)
        sr = d["step_response"]
        for idx in (0, 30, 60, 100):
            ti, yi = sr["t"][idx], sr["y"][idx]
            self.assertAlmostEqual(yi, 0.5 * (1.0 - math.exp(-2.0 * ti)), places=5)

    def test_third_order_margins_and_zn(self):
        d = self.ctl(
            "--model", "poly", "--num", "1", "--den", "0,2,3,1",
            "--pid-methods", "zn,imc", "--pid-type", "pid",
        )
        m = d["margins"]
        # 手算：相位穿越 ωu = √2，|G| = 1/6 -> GM = 20log10(6)
        self.assertAlmostEqual(m["gain_margin_linear"], 6.0, places=6)
        self.assertAlmostEqual(m["gain_margin_db"], 20.0 * math.log10(6.0), places=5)
        self.assertAlmostEqual(m["phase_crossover_hz"], math.sqrt(2.0) / (2.0 * math.pi), places=6)
        # 相位裕度：ω_gc 满足 ω²(ω²+1)(ω²+4)=1
        lo, hi = 0.1, 1.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if mid * mid * (mid * mid + 1) * (mid * mid + 4) < 1.0:
                lo = mid
            else:
                hi = mid
        w_gc = 0.5 * (lo + hi)
        pm = 180.0 - 90.0 - math.degrees(math.atan(w_gc)) - math.degrees(math.atan(w_gc / 2.0))
        self.assertAlmostEqual(m["phase_margin_deg"], pm, places=5)
        self.assertAlmostEqual(m["gain_crossover_hz"], w_gc / (2.0 * math.pi), places=5)
        self.assertAlmostEqual(m["delay_margin_s"], math.radians(pm) / w_gc, places=5)
        zn = d["pid"]["zn"]["closed_loop"]
        self.assertTrue(zn["available"])
        Ku = 6.0
        Tu = 2.0 * math.pi / math.sqrt(2.0)
        self.assertAlmostEqual(zn["parameters"]["Ku"], Ku, places=6)
        self.assertAlmostEqual(zn["parameters"]["Tu_s"], Tu, places=6)
        cg = zn["controller_gain"]
        self.assertAlmostEqual(cg["Kp"], 0.6 * Ku, places=8)
        self.assertAlmostEqual(cg["Ti_s"], 0.5 * Tu, places=8)
        self.assertAlmostEqual(cg["Td_s"], 0.125 * Tu, places=8)
        self.assertAlmostEqual(cg["Ki"], cg["Kp"] / cg["Ti_s"], places=7)
        self.assertAlmostEqual(cg["Kd"], cg["Kp"] * cg["Td_s"], places=7)
        # IMC / reaction curve not applicable for poly model
        self.assertFalse(d["pid"]["zn"]["reaction_curve"]["available"])
        self.assertFalse(d["pid"]["imc"]["available"])
        self.assertIn("FOPDT", d["pid"]["imc"]["reason"])
        self.assertTrue(any("PID 整定初值" in w for w in d["warnings"]))

    def test_zn_pi_type(self):
        d = self.ctl(
            "--model", "poly", "--num", "1", "--den", "0,2,3,1",
            "--pid-methods", "zn", "--pid-type", "pi",
        )
        Tu = 2.0 * math.pi / math.sqrt(2.0)
        cg = d["pid"]["zn"]["closed_loop"]["controller_gain"]
        self.assertAlmostEqual(cg["Kp"], 0.45 * 6.0, places=8)
        self.assertAlmostEqual(cg["Ti_s"], Tu / 1.2, places=8)
        self.assertEqual(cg["Td_s"], 0.0)
        self.assertEqual(cg["Kd"], 0.0)

    def test_fopdt_imc_and_reaction_curve(self):
        d = self.ctl(
            "--model", "fopdt", "--gain", "2", "--tau", "5", "--delay", "1",
            "--pid-methods", "zn,imc", "--pid-type", "pid", "--imc-lambda", "1",
        )
        pid = d["pid"]
        self.assertAlmostEqual(pid["imc"]["parameters"]["lambda_s"], 1.0, places=9)
        cg = pid["imc"]["controller_gain"]
        # IMC PID FOPDT: Kc=(τ+θ/2)/(K(λ+θ/2)), Ti=τ+θ/2, Td=τθ/(2τ+θ)
        self.assertAlmostEqual(cg["Kp"], (5 + 0.5) / (2 * 1.5), places=8)
        self.assertAlmostEqual(cg["Ti_s"], 5.5, places=8)
        self.assertAlmostEqual(cg["Td_s"], 5.0 / 11.0, places=8)
        self.assertAlmostEqual(cg["Ki"], cg["Kp"] / cg["Ti_s"], places=7)
        self.assertAlmostEqual(cg["Kd"], cg["Kp"] * cg["Td_s"], places=7)
        # ZN reaction curve PID
        zrc = pid["zn"]["reaction_curve"]
        self.assertTrue(zrc["available"])
        self.assertAlmostEqual(zrc["controller_gain"]["Kp"], 1.2 * 5 / (2 * 1), places=8)
        self.assertAlmostEqual(zrc["controller_gain"]["Ti_s"], 2.0, places=8)
        self.assertAlmostEqual(zrc["controller_gain"]["Td_s"], 0.5, places=8)
        # ZN closed-loop is also available because phase crosses -180
        zcl = pid["zn"]["closed_loop"]
        self.assertTrue(zcl["available"])
        wu = zcl["parameters"]["omega_u_rad_s"]
        # 独立校验 Ku = 1/|G(jωu)|, G=2e^{-s}/(1+5s)
        mag = 2.0 / math.hypot(1.0, 5.0 * wu)
        self.assertAlmostEqual(zcl["parameters"]["Ku"], 1.0 / mag, places=6)
        self.assertAlmostEqual(zcl["parameters"]["Tu_s"], 2 * math.pi / wu, places=6)


    def test_fopdt_imc_pi_and_default_lambda(self):
        d = self.ctl(
            "--model", "fopdt", "--gain", "2", "--tau", "5", "--delay", "1",
            "--pid-methods", "imc", "--pid-type", "pi",
        )
        imc = d["pid"]["imc"]
        self.assertAlmostEqual(imc["parameters"]["lambda_s"], 0.8, places=9)
        cg = imc["controller_gain"]
        # lambda=0.8: Kc = 5/(2*(0.8+1)) = 5/3.6; Ti=5
        self.assertAlmostEqual(cg["Kp"], 5.0 / (2.0 * 1.8), places=8)
        self.assertAlmostEqual(cg["Ti_s"], 5.0, places=8)
        self.assertEqual(cg["Td_s"], 0.0)
        self.assertIsNone(d["pid"].get("zn"))

    def test_fopdt_zn_reaction_pi_and_zero_delay(self):
        d = self.ctl(
            "--model", "fopdt", "--gain", "2", "--tau", "5", "--delay", "1",
            "--pid-methods", "zn", "--pid-type", "pi",
        )
        zrc = d["pid"]["zn"]["reaction_curve"]
        self.assertAlmostEqual(zrc["controller_gain"]["Kp"], 0.9 * 5.0 / (2.0 * 1.0), places=8)
        self.assertAlmostEqual(zrc["controller_gain"]["Ti_s"], 10.0 / 3.0, places=8)
        # 无延时 FOPDT: reaction curve 不适用，IMC 仍可用
        d2 = self.ctl(
            "--model", "fopdt", "--gain", "2", "--tau", "5", "--delay", "0",
            "--pid-methods", "zn,imc", "--pid-type", "pid",
        )
        self.assertFalse(d2["pid"]["zn"]["reaction_curve"]["available"])
        self.assertIn("θ=0", d2["pid"]["zn"]["reaction_curve"]["reason"])
        self.assertTrue(d2["pid"]["imc"]["available"])
        # θ=0: Kc=(τ)/(K(λ)), λ=max(0,0.5)=0.5 -> Kc=5.5/(2*0.5)
        self.assertAlmostEqual(d2["pid"]["imc"]["controller_gain"]["Kp"], 5.0 / (2 * 0.5), places=8)
        self.assertAlmostEqual(d2["pid"]["imc"]["controller_gain"]["Td_s"], 0.0, places=9)

    def test_negative_gain_fopdt(self):
        d = self.ctl(
            "--model", "fopdt", "--gain", "-2", "--tau", "5", "--delay", "1",
            "--pid-methods", "imc", "--pid-type", "pi", "--imc-lambda", "1",
        )
        self.assertLess(d["pid"]["imc"]["controller_gain"]["Kp"], 0.0)
        self.assertAlmostEqual(d["pid"]["imc"]["controller_gain"]["Kp"], 5.0 / (-2.0 * 2.0), places=8)

    def test_integrator_lag_model(self):
        d = self.ctl(
            "--model", "integrator-lag", "--gain", "2", "--lags", "0.5,0.2",
            "--pid-methods", "zn,imc",
        )
        sysj = d["system"]
        # G = 2 / [s(1+0.5s)(1+0.2s)] = 2 / (s + 0.7 s^2 + 0.1 s^3)
        self.assertEqual(sysj["num_ascending"], [2.0])
        self.assertEqual(sysj["den_ascending"], [0.0, 1.0, 0.7, 0.1])
        self.assertEqual(sysj["integrator_order"], 1)
        # 相位穿越：atan(0.5w)+atan(0.2w)=90° -> w=√10
        wu = math.sqrt(10.0)
        self.assertAlmostEqual(d["margins"]["phase_crossover_hz"], wu / (2.0 * math.pi), places=6)
        mag = 2.0 / (wu * math.hypot(1.0, 0.5 * wu) * math.hypot(1.0, 0.2 * wu))
        self.assertAlmostEqual(d["margins"]["gain_margin_linear"], 1.0 / mag, places=5)
        self.assertTrue(d["pid"]["zn"]["closed_loop"]["available"])
        self.assertFalse(d["pid"]["zn"]["reaction_curve"]["available"])
        self.assertFalse(d["pid"]["imc"]["available"])

    def test_nonminimum_phase_and_unstable_hints(self):
        d = self.ctl("--num", "1,-1", "--den", "1,2,1", "--pid-methods", "zn,imc")
        s = d["system"]
        self.assertTrue(s["non_minimum_phase"])
        self.assertEqual(s["rhp_zero_count"], 1)
        self.assertAlmostEqual(s["zeros"][0]["re"], 1.0, places=6)
        self.assertTrue(any("右半平面零点" in w for w in d["warnings"]))
        self.assertFalse(d["pid"]["imc"]["available"])
        self.assertTrue(s["closed_loop_stable"])
        # 开环不稳定 G=1/(s-1)
        d2 = self.ctl("--num", "1", "--den", "-1,1", "--pid-methods", "zn,imc")
        s2 = d2["system"]
        self.assertTrue(s2["open_loop_has_rhp_poles"])
        self.assertEqual(s2["rhp_pole_count"], 1)
        self.assertFalse(s2["closed_loop_stable"])
        self.assertTrue(s2["closed_loop_marginal"])
        self.assertTrue(any("右半平面极点" in w for w in d2["warnings"]))
        self.assertFalse(d2["pid"]["zn"]["closed_loop"]["available"])
        self.assertIn("开环不稳定", d2["pid"]["zn"]["closed_loop"]["reason"])

    def test_imaginary_axis_pole_warning(self):
        d = self.ctl("--num", "1", "--den", "1,0,1")
        s = d["system"]
        self.assertEqual(s["imaginary_axis_pole_count"], 2)
        self.assertTrue(any("虚轴极点" in w for w in d["warnings"]))
        # 结果必须是严格 JSON（无 NaN/Infinity）
        self.assertNotIn("NaN", json.dumps(d))
        self.assertNotIn("Infinity", json.dumps(d))

    def test_large_delay_multiple_crossovers(self):
        d = self.ctl("--model", "fopdt", "--gain", "1", "--tau", "1", "--delay", "2")
        m = d["margins"]
        self.assertGreater(len(m["phase_crossover_list"]), 1)
        self.assertTrue(any("相位穿越" in w or "多个" in w for w in d["warnings"]))
        # 保守增益裕度等于列表中最小值
        vals = [e["gain_margin_db"] for e in m["phase_crossover_list"] if e["gain_margin_db"] is not None]
        self.assertAlmostEqual(m["gain_margin_db"], min(vals), places=6)
        # 相位连续性：最高频相位远小于 −180°（未被折回）
        self.assertLess(d["phase_deg"][-1], -360.0)
        # 首个相位穿越相位接近 −180°
        first = m["phase_crossover_list"][0]
        self.assertAlmostEqual(first["phase_deg"], -180.0, places=1)

    def test_bode_grid_contract_and_spacing(self):
        d = self.ctl("--num", "1", "--den", "0,1,1", "--points", "120")
        self.assertEqual(len(d["freq_hz"]), 120)
        self.assertEqual(len(d["magnitude_db"]), 120)
        self.assertEqual(len(d["phase_deg"]), 120)
        freqs = d["freq_hz"]
        self.assertTrue(all(freqs[i] < freqs[i + 1] for i in range(119)))
        # 对数等距：相邻比值相同
        r0 = freqs[1] / freqs[0]
        r1 = freqs[-1] / freqs[-2]
        self.assertAlmostEqual(r0, r1, places=5)
        # 数值校验：抽查 3 点
        for idx in (0, 59, 119):
            f = freqs[idx]
            w = 2.0 * math.pi * f
            expected_db = 20.0 * math.log10(1.0 / (w * math.hypot(w, 1.0)))
            expected_phase = -90.0 - math.degrees(math.atan(w))
            self.assertAlmostEqual(d["magnitude_db"][idx], expected_db, places=5)
            self.assertAlmostEqual(d["phase_deg"][idx], expected_phase, places=5)
        # 线性间隔与自定义范围
        d2 = self.ctl(
            "--num", "1", "--den", "0,1,1", "--points", "5", "--spacing", "lin",
            "--freq-min", "0.1", "--freq-max", "0.5",
        )
        self.assertEqual(d2["freq_hz"], [0.1, 0.2, 0.3, 0.4, 0.5])
        self.assertEqual(d2["inputs"]["freq_min_source"], "user")
        self.assertEqual(d2["inputs"]["freq_max_source"], "user")

    def test_delayed_step_response(self):
        d = self.ctl(
            "--model", "fopdt", "--gain", "1", "--tau", "1", "--delay", "0.5",
            "--step-points", "101", "--step-t-end", "10",
        )
        sr = d["step_response"]
        self.assertTrue(sr["available"])
        self.assertTrue(sr["approximate"])
        t, y = sr["t"], sr["y"]
        self.assertEqual(len(t), 101)
        self.assertEqual(len(y), 101)
        self.assertEqual(y[0], 0.0)
        # t < θ 的输出应为 0（离散点 t=0.1,0.2,0.3,0.4）
        for ti, yi in zip(t, y):
            if ti < 0.5 - 1e-9:
                self.assertAlmostEqual(yi, 0.0, places=6)
        # 存在一定超调/振荡后趋近 K/(1+K)=0.5（延时反馈典型特征）
        self.assertGreater(max(y), 0.5)
        self.assertLess(max(y), 0.6)
        self.assertAlmostEqual(y[-1], 0.5, places=3)
        # 含延时闭环无多项式极点判定
        self.assertIsNone(d["system"]["closed_loop_stable"])
        self.assertTrue(any("未评估" in x or "滞后" in x or "延时" in x for x in d["not_evaluated"]))

    def test_feedthrough_biproper_step(self):
        d = self.ctl("--num", "2,1", "--den", "1,1", "--step-points", "51")
        sr = d["step_response"]
        # G=(s+2)/(s+1)，闭环 T=(s+2)/(2s+3)，y(0+)=1/2，y(∞)=2/3
        self.assertAlmostEqual(sr["y"][0], 0.5, places=6)
        self.assertAlmostEqual(sr["final_value"], 2.0 / 3.0, places=3)
        for ti, yi in zip(sr["t"], sr["y"]):
            exact = 2.0 / 3.0 + (0.5 - 2.0 / 3.0) * math.exp(-1.5 * ti)
            self.assertAlmostEqual(yi, exact, places=5)

    def test_constant_gain_and_pole_zero_cancel(self):
        d = self.ctl("--num", "2", "--den", "1")
        self.assertEqual(d["system"]["order"], 0)
        self.assertEqual(d["step_response"]["y"][0], d["step_response"]["y"][-1])
        self.assertAlmostEqual(d["step_response"]["y"][0], 2.0 / 3.0, places=8)
        self.assertIsNone(d["margins"]["gain_margin_db"])
        self.assertIsNone(d["margins"]["phase_margin_deg"])
        self.assertIsNone(d["margins"]["bandwidth_hz"])
        self.assertTrue(any("未降到" in w or "带宽未确定" in w for w in d["warnings"]))
        # 近似零极点对消提示 (s+1)/((s+1)(s+2))
        d2 = self.ctl("--num", "1,1", "--den", "2,3,1")
        self.assertTrue(len(d2["system"]["near_pole_zero_cancellations"]) >= 1)
        self.assertTrue(any("零极点对消" in w for w in d2["warnings"]))

    def test_control_json_schema_keys(self):
        d = self.ctl("--num", "1", "--den", "0,1,1")
        for key in ("schema", "tool", "version", "command", "disclaimer", "metadata", "inputs", "units",
                    "system", "freq_hz", "magnitude_db", "phase_deg", "margins", "step_response",
                    "pid", "assumptions", "warnings", "not_evaluated"):
            self.assertIn(key, d)
        self.assertIsNone(d["pid"])
        for key in ("gain_margin_db", "gain_margin_linear", "phase_crossover_hz", "phase_margin_deg",
                    "gain_crossover_hz", "delay_margin_s", "bandwidth_hz", "phase_crossover_list",
                    "gain_crossover_list"):
            self.assertIn(key, d["margins"])
        sr = d["step_response"]
        for key in ("t", "y", "t_unit", "y_unit", "method", "points", "final_value"):
            self.assertIn(key, sr)
        self.assertEqual(len(sr["t"]), len(sr["y"]))
        for key in ("num_ascending", "den_ascending", "poles", "zeros", "closed_loop_stable",
                    "non_minimum_phase", "integrator_order", "delay_s", "closed_loop_dc_gain"):
            self.assertIn(key, d["system"])
        self.assertIsInstance(d["assumptions"], list)
        self.assertIsInstance(d["warnings"], list)
        self.assertIsInstance(d["not_evaluated"], list)
        self.assertIn("units", d)
        self.assertIn("Kp", d["units"])

    def test_control_input_errors(self):
        cases = [
            (["control-frequency", "--num", "1,1,1", "--den", "1,1"], "非真"),
            (["control-frequency", "--num", "1"], "同时提供 --num 与 --den"),
            (["control-frequency", "--den", "1,1"], "同时提供 --num 与 --den"),
            (["control-frequency", "--num", "1", "--den", "0,0"], "全为 0"),
            (["control-frequency", "--num", "0", "--den", "1,1"], "全为 0"),
            (["control-frequency", "--num", "abc", "--den", "1,1"], "非法数值"),
            (["control-frequency", "--num", "1", "--den", "1,1", "--freq-min", "10", "--freq-max", "1"], "必须大于"),
            (["control-frequency", "--num", "1", "--den", "1,1", "--freq-min", "0"], "必须 > 0"),
            (["control-frequency", "--num", "1", "--den", "1,1", "--points", "1"], "points"),
            (["control-frequency", "--num", "1", "--den", "1,1", "--pid-methods", "foo"], "pid-methods"),
            (["control-frequency", "--num", "1", "--den", "1,1", "--delay", "-1"], "delay"),
            (["control-frequency", "--model", "fopdt", "--gain", "1"], "需要 --gain"),
            (["control-frequency", "--model", "fopdt", "--gain", "0", "--tau", "1"], "非零"),
            (["control-frequency", "--model", "fopdt", "--gain", "1", "--tau", "0"], "必须 > 0"),
            (["control-frequency", "--model", "fopdt", "--gain", "1", "--tau", "1", "--num", "1"], "不能同时"),
            (["control-frequency", "--model", "poly", "--num", "1", "--den", "1,1", "--gain", "2"], "不能使用"),
            (["control-frequency", "--model", "integrator-lag", "--gain", "1"], "需要 --gain"),
            (["control-frequency", "--model", "integrator-lag", "--gain", "1", "--lags", "0,1"], "必须 > 0"),
            (["control-frequency", "--num", "1", "--den", "1,1", "--imc-lambda", "0", "--pid-methods", "imc"], "imc-lambda"),
        ]
        for argv, needle in cases:
            rc, out, err = run_cli(argv)
            self.assertEqual(rc, 2, msg=f"{argv} -> rc={rc}, err={err}")
            self.assertIn(needle, err, msg=f"{argv} -> err={err}")
            self.assertIn("输入错误", err)

    def test_control_cli_errors_chinese_missing_command(self):
        rc, out, err = run_cli([])
        self.assertEqual(rc, 2)
        self.assertIn("参数错误", err)
        self.assertIn("子命令", err)
        rc, out, err = run_cli(["unknown-sub"])
        self.assertEqual(rc, 2)
        self.assertIn("参数错误", err)
        rc, out, err = run_cli(["control-frequency", "--num", "1", "--den", "1,1", "--badflag"])
        self.assertEqual(rc, 2)
        self.assertIn("参数错误", err)

    def test_control_cli_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            jp = os.path.join(td, "ctl.json")
            mp = os.path.join(td, "ctl.md")
            argv = ["control-frequency", "--num", "1", "--den", "0,1,1",
                    "--pid-methods", "zn", "--out-json", jp, "--out-md", mp, "--quiet"]
            rc, out, err = run_cli(argv)
            self.assertEqual(rc, 0, msg=err)
            self.assertEqual(out.strip(), "")
            with open(jp, "r", encoding="utf-8") as fh:
                j = json.load(fh)
            self.assertEqual(j["schema"], "test-control-calc/control-frequency/v1")
            with open(mp, "r", encoding="utf-8") as fh:
                md = fh.read()
            self.assertIn("# 控制系统频域分析报告", md)
            self.assertIn("PID 整定初值", md)
            self.assertIn("Ziegler", md)
            # 默认 Markdown
            rc, out, err = run_cli(["control-frequency", "--num", "1", "--den", "0,1,1"])
            self.assertEqual(rc, 0)
            self.assertIn("# 控制系统频域分析报告", out)
            self.assertNotIn('"schema"', out)
            # --json 到标准输出
            rc, out, err = run_cli(["control-frequency", "--num", "1", "--den", "0,1,1", "--json"])
            self.assertEqual(rc, 0)
            j = json.loads(out)
            self.assertEqual(j["command"], "control-frequency")
            # 输出目录不存在 -> 输入错误 rc=2 中文
            rc, out, err = run_cli(["control-frequency", "--num", "1", "--den", "0,1,1",
                                    "--out-json", os.path.join(td, "no_such_dir", "x.json")])
            self.assertEqual(rc, 2)
            self.assertIn("输入错误", err)

    def test_control_matrix_dimension_and_phase_continuity_with_delay(self):
        d = self.ctl("--model", "fopdt", "--gain", "2", "--tau", "5", "--delay", "1", "--points", "150")
        self.assertEqual(len(d["freq_hz"]), 150)
        freqs = d["freq_hz"]
        # 连续相位应随频率单调下降（含延时 + 滞后）
        ph = d["phase_deg"]
        for i in range(1, len(ph)):
            self.assertLessEqual(ph[i], ph[i - 1] + 1e-6)
        # 某个频点的手算相位：-atan(2πf·5) - 2πf·1
        idx = 75
        f = freqs[idx]
        w = 2.0 * math.pi * f
        expected = -math.degrees(math.atan(5.0 * w)) - math.degrees(w * 1.0)
        self.assertAlmostEqual(ph[idx], expected, places=5)
        mag_expected = 20.0 * math.log10(2.0 / math.hypot(1.0, 5.0 * w))
        self.assertAlmostEqual(d["magnitude_db"][idx], mag_expected, places=5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
