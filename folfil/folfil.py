#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
folfil
=============

固定翼飞行器翼型智能筛选与比较工具

面向 15 kg ~ 3000 kg+ 量级的固定翼飞行器，基于真实任务剖面（巡航/失速）
调用 XFOIL 快速筛选翼型

若 XFOIL 不可用，自动生成 Profili 批量比较引导文件，并提供 --post-csv 入口进行二次分析。

依赖：numpy、pandas、matplotlib、openpyxl、tqdm；XFOIL 可选。

=============
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Tuple


import numpy as np
import pandas as pd
from tqdm import tqdm

# 中文字体支持：优先 SimHei / Microsoft YaHei；使用无头 Agg 后端
# 避免在无显示器环境中初始化 Tk/Qt。
try:
    import matplotlib

    matplotlib.use("Agg", force=False)
    matplotlib.rcParams["font.sans-serif"] = [
        "SimHei",
        "Microsoft YaHei",
        "DejaVu Sans",
    ]
    matplotlib.rcParams["axes.unicode_minus"] = False
    matplotlib.rcParams["font.weight"] = "normal"
except Exception:
    pass

# 可选：复用 Aircraft_Design_Overall.py 中的标准大气模型
BASE_DIR = Path(__file__).resolve().parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))
try:
    from Aircraft_Design_Overall import Atmosphere  # type: ignore
except Exception:  # pragma: no cover
    Atmosphere = None  # type: ignore


# ========================== 配置常量 ==========================
DEFAULT_OUT_DIR = BASE_DIR / "airfoil_results"


def _find_airfoil_data_dir() -> Path:
    """返回工具目录下的翼型筛选归档目录（不存在时创建）。"""
    archive = BASE_DIR / "airfoil-db" / "AIRFOIL_DATA"
    archive.mkdir(parents=True, exist_ok=True)
    return archive


AIRFOIL_DATA_DIR = _find_airfoil_data_dir()

# 导入独立出来的翼型数据库模块（文件名含空格，使用 importlib 加载）
import importlib.util

_foil_db_path = BASE_DIR / "foilDB.py"
_spec = importlib.util.spec_from_file_location("foil_database", _foil_db_path)
_foil_db = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_foil_db)
AirfoilDB = _foil_db.AirfoilDB
find_airfoil_database_dir = _foil_db.find_airfoil_database_dir
_default_workers = _foil_db._default_workers
DEFAULT_DB_DIR = _foil_db.DEFAULT_DB_DIR


# ========================== 数据模型 ==========================

@dataclass
class AirfoilCandidate:
    """单个候选翼型的几何与气动数据容器。"""

    name: str
    filepath: Path
    camber: float = 0.0          # 最大弯度 (% chord)
    thickness: float = 0.0       # 最大厚度 (% chord)
    x_camber: float = 0.0        # 最大弯度位置 (% chord)
    x_thickness: float = 0.0     # 最大厚度位置 (% chord)

    # 气动性能
    cl_alpha: float = 0.0        # 升力线斜率 (1/rad)
    cl_max: float = 0.0
    cd_min: float = 999.0
    ld_max: float = 0.0
    cm_0: float = 0.0
    alpha_ld_max: float = 0.0
    alpha_cl_max: float = 0.0
    cl_design: float = 0.0       # 最接近目标巡航 CL 的实际 CL
    cd_design: float = 0.0       # 设计点对应的 CD
    ld_design: float = 0.0       # 设计点对应的 L/D

    # 新增指标
    cd_flatness: float = 999.0   # 阻力极曲线平坦度（ operational CL 范围内 CD 波动）
    cm_min: float = 0.0          # 力矩系数最小值
    cm_max: float = 0.0          # 力矩系数最大值
    alpha_linear_start: float = 0.0  # 线性段起始 alpha
    alpha_linear_end: float = 0.0    # 线性段终止 alpha
    alpha_range: float = 0.0         # 线性段范围 alpha_range

    # 场景评分相关指标
    cruise_flatness: float = 999.0   # 巡航区平坦度：cruise_cl ± band 内 CD 标准差
    stall_flatness: float = 999.0    # 失速前平坦度：CL 0.6~0.8 内 CD 标准差
    cl_alpha_deg: float = 0.0        # 升力线斜率 dCL/dAlpha（1/deg）
    polars: List[Dict] = field(default_factory=list)

@dataclass
class ScoreConfig:
    """翼型评分配置。"""

    name: str
    weights: Dict[str, float]
    cruise_cl: float = 0.40          # 设计巡航CL
    flatness_band: float = 0.15      # 巡航平坦度带宽 ±band
    robust_low: float = 5.0          # 鲁棒归一化下限百分位
    robust_high: float = 95.0        # 鲁棒归一化上限百分位
    hard_constraints: Optional[Dict[str, Tuple[float, float]]] = None  # 硬约束 {'col': (min, max)}


@dataclass
class MissionProfile:
    """飞行任务剖面，直接复用总体设计参数并计算工况。"""

    mtow_kg: float = 85.0
    wing_area_m2: float = 8.5
    cruise_speed_ms: float = 45.0
    stall_speed_ms: float = 28.0
    alt_cruise_m: float = 800.0
    alt_takeoff_m: float = 0.0
    ar: float = 7.5
    taper: float = 0.45

    # 翼型几何约束（新增）
    camber_min: float = 0.0
    camber_max: float = 8.0
    thickness_min: float = 10.0
    thickness_max: float = 20.0

    # 气动初筛阈值
    cl_max_min: float = 1.0  # 最大升力系数下限，0 表示不启用

    # 模式与扫描参数
    mode: str = "A"                  # S / A / M
    N_cr: float = 9.0                # e^n 转捩准则临界放大因子 Ncrit
    alpha_min: float = -4.0
    alpha_max: float = 16.0
    alpha_step: float = 0.5
    re_single: float = 1_000_000.0   # P/A 模式单点 Re
    re_min: float = 1_000_000.0      # S/M 模式 Re 范围
    re_max: float = 1_500_000.0
    re_step: float = 10_000.0
    # use_design_re 已随 P 模式移除，保留默认值避免旧签名反序列化报错
    use_design_re: bool = False

    # 派生工况
    re_cruise: float = 0.0
    re_stall: float = 0.0
    target_cl_cruise: float = 0.0
    target_cl_stall: float = 0.0
    design_target_cl_cruise: float = 0.40  # 用户指定的翼型设计巡航 CL
    mac: float = 0.0
    mach_cruise: float = 0.0

    def __post_init__(self):
        self._derive_conditions()

    def xfoil_alpha_list(self) -> List[float]:
        """根据模式生成 XFOIL 迎角序列。"""
        if self.mode in ("S",):
            amin, amax, astep = -4.0, 16.0, 0.5
        else:
            amin, amax, astep = self.alpha_min, self.alpha_max, self.alpha_step
        if astep <= 0:
            astep = 0.5
        n = max(1, int(round((amax - amin) / astep)) + 1)
        return [float(amin + i * astep) for i in range(n)]

    def xfoil_re_list(self) -> List[float]:
        """根据模式生成 XFOIL 雷诺数序列。"""
        max_points = 50  # Re 扫描上限，避免 XFOIL 调用过多
        if self.mode in ("A",):
            return [float(self.re_single)]
        # S / M
        if self.re_step <= 0:
            return [float(self.re_min)]
        vals = np.arange(self.re_min, self.re_max + self.re_step * 0.5, self.re_step)
        if len(vals) > max_points:
            vals = np.linspace(self.re_min, self.re_max, max_points)
        return [float(x) for x in vals]

    def _derive_conditions(self):
        if Atmosphere:
            rho_c, T_c, _, mu_c = Atmosphere.properties(self.alt_cruise_m)
            rho_t, T_t, _, mu_t = Atmosphere.properties(self.alt_takeoff_m)
        else:
            # 简单 ISA 降级
            rho_c, mu_c = 1.112, 1.78e-5
            rho_t, mu_t = 1.225, 1.79e-5
            T_c = 281.65
            T_t = 288.15

        # 平均气动弦长 MAC (Roskam 公式)
        span = math.sqrt(self.ar * self.wing_area_m2)
        if span > 0 and self.taper >= 0:
            self.mac = (
                (2.0 / 3.0)
                * (self.wing_area_m2 / (span * (1.0 + self.taper)))
                * ((1.0 + self.taper + self.taper ** 2) / (1.0 + self.taper))
            )
        else:
            self.mac = math.sqrt(self.wing_area_m2 / self.ar)

        self.re_cruise = rho_c * self.cruise_speed_ms * self.mac / mu_c
        self.re_stall = rho_t * self.stall_speed_ms * self.mac / mu_t

        # 马赫数（基于海平面声速近似）
        a_c = math.sqrt(1.4 * 287.05 * T_c)
        self.mach_cruise = self.cruise_speed_ms / a_c if a_c > 0 else 0.0

        q_c = 0.5 * rho_c * self.cruise_speed_ms ** 2
        self.target_cl_cruise = (
            (self.mtow_kg * 9.81 / self.wing_area_m2) / q_c if q_c > 0 else 0.5
        )
        q_s = 0.5 * rho_t * self.stall_speed_ms ** 2
        self.target_cl_stall = (
            (self.mtow_kg * 9.81 / self.wing_area_m2) / q_s if q_s > 0 else 1.5
        )

# ========================== 几何解析 ==========================

class AirfoilGeom:
    """解析翼型坐标文件并计算几何特征，保证 <2 s 处理上千个文件。"""

    @staticmethod
    def parse(filepath: Path) -> Optional[np.ndarray]:
        """解析 .dat 文件，返回 N×2 坐标数组（x, y），弦长已归一化。"""
        try:
            text = filepath.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            return None
        coords: List[List[float]] = []
        header_skipped = False
        for raw in text.splitlines():
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            # 首行标题处理：若首字符不是数字/负号/小数点，则视为标题
            if not header_skipped:
                first_char = parts[0][0]
                if not (first_char.isdigit() or first_char in "-.0"):
                    header_skipped = True
                    continue
                header_skipped = True
            try:
                x = float(parts[0])
                y = float(parts[1])
                coords.append([x, y])
            except ValueError:
                continue
        if len(coords) < 10:
            return None
        arr = np.array(coords, dtype=float)
        # 归一化弦长
        x_min, x_max = arr[:, 0].min(), arr[:, 0].max()
        chord = x_max - x_min
        if chord > 0 and abs(chord - 1.0) > 1e-6:
            arr[:, 0] = (arr[:, 0] - x_min) / chord
            arr[:, 1] = arr[:, 1] / chord
        return arr

    @staticmethod
    def analyze(arr: np.ndarray) -> Tuple[float, float, float, float]:
        """返回 (camber%, thickness%, x_camber%, x_thickness%)。

        对翼型坐标顺序具有鲁棒性：自动识别上/下表面。
        """
        if arr is None or len(arr) < 10:
            return 0.0, 0.0, 0.0, 0.0

        le_idx = int(np.argmin(arr[:, 0]))
        half1 = arr[: le_idx + 1]
        half2 = arr[le_idx:]
        if len(half1) < 3 or len(half2) < 3:
            return 0.0, 0.0, 0.0, 0.0

        # 根据平均 y 值判断哪一半是上表面
        mean1 = float(np.mean(half1[:, 1]))
        mean2 = float(np.mean(half2[:, 1]))
        upper, lower = (half1, half2) if mean1 > mean2 else (half2, half1)

        x_common = np.linspace(0.0, 1.0, 200)
        yu_i = np.interp(x_common, upper[:, 0][::-1], upper[:, 1][::-1])
        yl_i = np.interp(x_common, lower[:, 0], lower[:, 1])

        thickness = yu_i - yl_i
        camber = 0.5 * (yu_i + yl_i)

        t_max = float(np.max(thickness))
        x_t = float(x_common[np.argmax(thickness)])
        c_abs = np.abs(camber)
        c_max = float(np.max(c_abs))
        x_c = float(x_common[np.argmax(c_abs)])

        return c_max * 100, t_max * 100, x_c * 100, x_t * 100

    @staticmethod
    def analyze_batch(paths: Dict[str, Path], max_workers: int = _default_workers()) -> List[AirfoilCandidate]:
        """批量解析并分析翼型几何，返回候选对象列表。"""
        results: List[AirfoilCandidate] = []

        def _worker(item: Tuple[str, Path]) -> Optional[AirfoilCandidate]:
            name, path = item
            arr = AirfoilGeom.parse(path)
            if arr is None:
                return None
            c, t, xc, xt = AirfoilGeom.analyze(arr)
            return AirfoilCandidate(
                name=name, filepath=path,
                camber=c, thickness=t, x_camber=xc, x_thickness=xt,
            )

        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = [ex.submit(_worker, item) for item in paths.items()]
            for fut in as_completed(futs):
                cand = fut.result()
                if cand is not None:
                    results.append(cand)
        return results


# ========================== XFOIL CALLER ==========================

def default_xfoil_cmd() -> str:
    """优先从 XFOIL_DIR 环境变量解析 XFOIL 可执行文件路径。"""
    xfoil_dir = os.environ.get("XFOIL_DIR")
    if xfoil_dir:
        p = Path(xfoil_dir)
        if p.is_dir():
            for name in ("xfoil.exe", "xfoil"):
                exe = p / name
                if exe.exists():
                    return str(exe)
            return str(p / "xfoil")
        return xfoil_dir
    return "xfoil"


class XfoilCaller:
    """检测并调用 XFOIL 批量计算翼型极曲线。"""

    def __init__(self, xfoil_cmd: Optional[str] = None):
        self.xfoil_cmd = xfoil_cmd if xfoil_cmd is not None else default_xfoil_cmd()
        self.available = shutil.which(self.xfoil_cmd) is not None

    def run(
        self,
        dat_path: Path,
        re: float,
        mach: float = 0.0,
        alphas: Optional[Iterable[float]] = None,
        n_cr: float = 9.0,
        iter_count: int = 200,
        timeout: float = 120.0,
        panel_nodes: Optional[int] = None,
    ) -> List[Dict]:
        """运行 XFOIL 并返回极曲线数据列表。

        Args:
            n_cr: e^n 转捩准则临界放大因子 Ncrit（默认 9）。
            iter_count: XFOIL 迭代次数上限（默认 200）。
            timeout: 单翼型计算超时时间（秒，默认 120）。
            panel_nodes: 若指定，则通过 PPAR 设置翼型表面面板节点数。
        """
        if not self.available:
            return []
        if alphas is None:
            alphas = list(np.arange(-5.0, 16.0, 0.5))
        alphas = [float(a) for a in alphas]

        script = Path(tempfile.mktemp(suffix=".in"))
        polar = Path(tempfile.mktemp(suffix=".pol"))
        try:
            with script.open("w", encoding="utf-8") as f:
                f.write(f"LOAD {dat_path}\n")
                if panel_nodes is not None:
                    # 优化面板划分，提高几何鲁棒性
                    f.write("PPAR\n")
                    f.write(f"N {panel_nodes}\n")
                    f.write("P 1.5\n")
                    f.write("T 1.0\n")
                    f.write("\n")
                f.write("PANE\n")
                f.write("OPER\n")
                f.write(f"VISC {re:.0f} {n_cr:.2f}\n")
                if abs(mach) > 0.01:
                    f.write(f"MACH {mach:.4f}\n")
                f.write(f"ITER {iter_count}\n")
                f.write("PACC\n")
                f.write(f"{polar}\n\n")
                if len(alphas) >= 2:
                    f.write(f"ASEQ {alphas[0]:.2f} {alphas[-1]:.2f} {alphas[1]-alphas[0]:.2f}\n")
                elif len(alphas) == 1:
                    f.write(f"ALFA {alphas[0]:.2f}\n")
                f.write("PACC\n")
                f.write("QUIT\n")

            with open(os.devnull, "w") as devnull:
                subprocess.run(
                    [self.xfoil_cmd],
                    stdin=script.open("r", encoding="utf-8"),
                    stdout=devnull,
                    stderr=devnull,
                    timeout=timeout,
                )
            data = self._parse_polar(polar)
            for d in data:
                d["RE"] = float(re)
            return data
        except Exception as e:
            warnings.warn(f"XFOIL 运行失败 ({dat_path.name}): {e}")
            return []
        finally:
            script.unlink(missing_ok=True)
            polar.unlink(missing_ok=True)

    def run_multi_re(
        self,
        dat_path: Path,
        re_list: List[float],
        mach: float = 0.0,
        alphas: Optional[Iterable[float]] = None,
        n_cr: float = 9.0,
        iter_count: int = 200,
        timeout: float = 120.0,
        panel_nodes: Optional[int] = None,
    ) -> Dict[float, List[Dict]]:
        """单个 XFOIL 进程内完成多个 Re 计算，避免重复 LOAD + PANE。

        每个 Re 使用独立的极曲线临时文件，返回 {re_value: [极曲线点]}。
        """
        if not self.available or not re_list:
            return {}

        alphas = [float(a) for a in alphas] if alphas else list(np.arange(-5.0, 16.0, 0.5))
        script = Path(tempfile.mktemp(suffix=".in"))
        polar_files = [Path(tempfile.mktemp(suffix=f"_re{i}.pol")) for i in range(len(re_list))]

        try:
            with script.open("w", encoding="utf-8") as f:
                f.write(f"LOAD {dat_path}\n")
                if panel_nodes is not None:
                    # 优化面板划分，提高几何鲁棒性
                    f.write("PPAR\n")
                    f.write(f"N {panel_nodes}\n")
                    f.write("P 1.5\n")
                    f.write("T 1.0\n")
                    f.write("\n")
                f.write("PANE\n")
                f.write("OPER\n")
                for i, re in enumerate(re_list):
                    f.write(f"VISC {re:.0f} {n_cr:.2f}\n")
                    if abs(mach) > 0.01:
                        f.write(f"MACH {mach:.4f}\n")
                    f.write(f"ITER {iter_count}\n")
                    f.write("PACC\n")
                    f.write(f"{polar_files[i]}\n\n")
                    if len(alphas) >= 2:
                        f.write(f"ASEQ {alphas[0]:.2f} {alphas[-1]:.2f} {alphas[1]-alphas[0]:.2f}\n")
                    elif len(alphas) == 1:
                        f.write(f"ALFA {alphas[0]:.2f}\n")
                    f.write("PACC\n")
                f.write("QUIT\n")

            with open(os.devnull, "w") as devnull:
                subprocess.run(
                    [self.xfoil_cmd],
                    stdin=script.open("r", encoding="utf-8"),
                    stdout=devnull,
                    stderr=devnull,
                    timeout=timeout * min(1.5, 1 + 0.02 * len(re_list)),
                )

            result: Dict[float, List[Dict]] = {}
            for i, re in enumerate(re_list):
                data = self._parse_polar(polar_files[i])
                for d in data:
                    d["RE"] = float(re)
                result[re] = data
            return result
        except Exception as e:
            warnings.warn(f"XFOIL 多Re运行失败 ({dat_path.name}): {e}")
            return {}
        finally:
            script.unlink(missing_ok=True)
            for pf in polar_files:
                pf.unlink(missing_ok=True)

    @staticmethod
    def _parse_polar(path: Path) -> List[Dict]:
        if not path.exists():
            return []
        data: List[Dict] = []
        for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if not s or s.startswith(("alpha", "#", "--", "==")):
                continue
            parts = s.split()
            if len(parts) >= 6:
                try:
                    data.append(
                        {
                            "alpha": float(parts[0]),
                            "CL": float(parts[1]),
                            "CD": float(parts[2]),
                            "CDp": float(parts[3]),
                            "CM": float(parts[4]),
                            "Top_Xtr": float(parts[5]) if len(parts) > 5 else 0.0,
                            "Bot_Xtr": float(parts[6]) if len(parts) > 6 else 0.0,
                        }
                    )
                except ValueError:
                    continue
        return data

    def run_batch(
        self,
        candidates: List[AirfoilCandidate],
        mission: MissionProfile,
        max_workers: int = _default_workers(),
        alphas: Optional[Iterable[float]] = None,
    ) -> List[AirfoilCandidate]:
        """多线程批量运行 XFOIL，支持多 Re 扫描。"""
        if not self.available:
            return candidates

        alpha_list = list(alphas) if alphas is not None else mission.xfoil_alpha_list()
        re_list = mission.xfoil_re_list()
        single_re = len(re_list) == 1

        def _worker(c: AirfoilCandidate) -> AirfoilCandidate:
            all_polars: List[Dict] = []

            if not single_re:
                # 多 Re：同进程内一次性完成，避免重复 LOAD + PANE
                re_polars = self.run_multi_re(
                    c.filepath,
                    re_list=re_list,
                    mach=mission.mach_cruise,
                    alphas=alpha_list,
                    n_cr=mission.N_cr,
                )
                for re in re_list:
                    all_polars.extend(re_polars.get(re, []))
            else:
                # 单 Re：保持原逻辑
                for re in re_list:
                    polars = self.run(
                        c.filepath,
                        re=re,
                        mach=mission.mach_cruise,
                        alphas=alpha_list,
                    )
                    all_polars.extend(polars)

            if not all_polars and single_re:
                # 单 Re 模式下若巡航 Re 不收敛，尝试较高 Re（失速 Re）
                all_polars = self.run(
                    c.filepath,
                    re=max(1e5, mission.re_stall),
                    mach=0.0,
                    alphas=alpha_list,
                )

            if not all_polars:
                # 仍无结果：逐个 Re 增加面板节点数、提高迭代次数再试
                for re in re_list:
                    polars = self.run(
                        c.filepath,
                        re=re,
                        mach=mission.mach_cruise,
                        alphas=alpha_list,
                        iter_count=400,
                        timeout=180.0,
                        panel_nodes=220,
                    )
                    all_polars.extend(polars)

            c.polars = all_polars
            return c

        results = []
        total = len(candidates)
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = {ex.submit(_worker, c): c for c in candidates}
            for fut in tqdm(as_completed(futs), total=total, desc="folfiling", unit=" airfoils"):
                try:
                    results.append(fut.result())
                except Exception as e:
                    warnings.warn(f"folfiling 失败: {e}")
        return results

    def run_batch_at_re(
        self,
        candidates: List[AirfoilCandidate],
        mission: MissionProfile,
        re_value: float,
        max_workers: int = _default_workers(),
        alphas: Optional[Iterable[float]] = None,
    ) -> List[AirfoilCandidate]:
        """多线程批量运行 XFOIL，仅计算指定雷诺数点；对失败者尝试增加面板节点与迭代次数重算。"""
        if not self.available:
            return candidates

        alpha_list = list(alphas) if alphas is not None else mission.xfoil_alpha_list()

        def _worker(c: AirfoilCandidate) -> AirfoilCandidate:
            polars = self.run(
                c.filepath,
                re=re_value,
                mach=mission.mach_cruise,
                alphas=alpha_list,
            )
            if not polars:
                # 首次失败：增加面板节点数、提高迭代次数与超时再次尝试
                polars = self.run(
                    c.filepath,
                    re=re_value,
                    mach=mission.mach_cruise,
                    alphas=alpha_list,
                    iter_count=400,
                    timeout=180.0,
                    panel_nodes=240,
                )
            c.polars = polars
            return c

        results = []
        total = len(candidates)
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = {ex.submit(_worker, c): c for c in candidates}
            for fut in tqdm(as_completed(futs), total=total, desc="folfiling", unit=" airfoils"):
                try:
                    results.append(fut.result())
                except Exception as e:
                    warnings.warn(f"folfiling 失败: {e}")
        return results


# ========================== Profili Guide ==========================

class ProfiliGuide:
    """当 XFOIL 不可用时，生成 Profili 批量比较脚本与操作指南。"""

    @staticmethod
    def export_candidates(candidates: List[AirfoilCandidate], dest_dir: Path):
        """将候选翼型 .dat 复制到 Profili 批量目录。"""
        dest_dir.mkdir(parents=True, exist_ok=True)
        manifest = []
        for c in candidates:
            if c.filepath.exists():
                shutil.copy(c.filepath, dest_dir / f"{c.name}.dat")
                manifest.append(
                    {
                        "name": c.name,
                        "camber": round(c.camber, 2),
                        "thickness": round(c.thickness, 2),
                        "x_camber": round(c.x_camber, 2),
                        "x_thickness": round(c.x_thickness, 2),
                    }
                )
        (dest_dir / "profili_manifest.json").write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
        )

    @staticmethod
    def generate_guide(candidates: List[AirfoilCandidate]):
        """在输出目录生成 Profili 指引文本文件，仅列出需气动分析的翼型名称。"""
        DEFAULT_OUT_DIR.mkdir(parents=True, exist_ok=True)
        guide_path = DEFAULT_OUT_DIR / "profili analysis.txt"
        names = [c.name for c in candidates]
        text = (
            "请在 Profili 中对以下翼型进行气动分析：\n\n"
            + "\n".join(names)
            + "\n"
        )
        guide_path.write_text(text, encoding="utf-8")
        print(f"Profili 指引已生成: {guide_path}")


# ========================== CSV 二次分析器 ==========================

class PostCsvAnalyzer:
    """读取外部 CSV 极曲线（Profili / XFOIL 导出），填充候选翼型数据。"""

    @staticmethod
    def read_csv(csv_path: Path) -> Dict[str, List[Dict]]:
        """读取 CSV，返回 {翼型名: [极曲线点]}。"""
        try:
            df = pd.read_csv(csv_path)
        except Exception as e:
            warnings.warn(f"无法读取 CSV {csv_path}: {e}")
            return {}

        df.columns = [str(c).strip().lower() for c in df.columns]

        # 统一列名映射
        col_map = {
            "alpha": "alpha",
            "alfa": "alpha",
            "aoa": "alpha",
            "angle": "alpha",
            "cl": "CL",
            "lift coefficient": "CL",
            "cd": "CD",
            "drag coefficient": "CD",
            "cm": "CM",
            "moment coefficient": "CM",
            " pitching moment": "CM",
        }
        rename = {}
        for c in df.columns:
            key = c.replace("_", " ").lower()
            if key in col_map:
                rename[c] = col_map[key]
        df = df.rename(columns=rename)

        required = {"alpha", "CL", "CD"}
        if not required.issubset(set(df.columns)):
            warnings.warn(
                f"CSV 缺少必要列（alpha/CL/CD），当前列: {list(df.columns)}"
            )
            return {}

        groups: Dict[str, List[Dict]] = {}
        if "name" in df.columns or "airfoil" in df.columns:
            name_col = "name" if "name" in df.columns else "airfoil"
            for name, sub in df.groupby(name_col):
                groups[str(name)] = PostCsvAnalyzer._df_to_polars(sub)
        else:
            # 单翼型：尝试从文件名推断
            name = csv_path.stem
            groups[name] = PostCsvAnalyzer._df_to_polars(df)
        return groups

    @staticmethod
    def _df_to_polars(df: pd.DataFrame) -> List[Dict]:
        rows = []
        for _, r in df.iterrows():
            try:
                rows.append(
                    {
                        "alpha": float(r["alpha"]),
                        "CL": float(r["CL"]),
                        "CD": float(r["CD"]),
                        "CM": float(r.get("CM", 0.0)) if "CM" in r else 0.0,
                    }
                )
            except Exception:
                continue
        return rows

    @classmethod
    def attach_to_candidates(
        cls,
        csv_path: Path,
        candidates: List[AirfoilCandidate],
    ) -> List[AirfoilCandidate]:
        """将 CSV 数据附加到候选翼型。"""
        groups = cls.read_csv(csv_path)
        if not groups:
            return candidates

        # 建立名称索引，允许大小写不敏感与空格差异
        csv_names = {k.lower().replace(" ", ""): k for k in groups.keys()}
        for c in candidates:
            key = c.name.lower().replace(" ", "")
            if key in csv_names:
                c.polars = groups[csv_names[key]]
        return candidates


# ========================== Fluent Journal 扩展 ==========================

class FluentJournal:
    """生成 Fluent 批量求解脚本模板（.jou），供后续精细 CFD 验证使用。"""

    @staticmethod
    def generate(
        candidates: List[AirfoilCandidate],
        mission: MissionProfile,
        out_path: Path,
        mesh_size: float = 0.005,
    ):
        """生成示例 .jou 脚本。"""
        lines = [
            "; Fluent batch journal generated by airfoil_pi.py",
            f"; Mission: Re_cruise={mission.re_cruise:.2e}, Ma={mission.mach_cruise:.4f}",
            "",
        ]
        for c in candidates[:20]:
            dat = c.filepath.as_posix()
            lines.extend(
                [
                    f"; Airfoil: {c.name}",
                    f"/file/import-icmsf {dat}",
                    f"/mesh/scoped-sizing set {mesh_size}",
                    "/mesh/generate-fluid-mesh",
                    "/solve/initialize/hyb-initialization",
                    "/solve/iterate 500",
                    f"/report/forces {c.name}_forces.txt",
                    "",
                ]
            )
        out_path.write_text("\n".join(lines), encoding="utf-8")


# ========================== AIRFOIL FILTER ==========================

class AirfoilFilter:
    """翼型筛选、评分、可视化与输出主控类。"""

    # 设计场景配置
    SCENARIOS: Dict[str, ScoreConfig] = {
        "cruise": ScoreConfig(
            name="长航时巡航翼型",
            weights={
            # === 巡航效率核心组（合计占比 ~62%）===
                "ld_cruise": 2.50,   # 巡航升阻比 — 续航第一性指标，最高权重
                "cd_cruise": 1.80,   # 巡航阻力 — 绝对功率需求，与ld_cruise互补验证
                "cruise_flat": 1.40, # 巡航区平坦度 — 长航时包线内效率稳定性至关重要
                "cd_min": 1.60,      # 最小阻力 — 翼型效率上限，层流设计直接体现
            # === 设计点验证组（合计占比 ~12%）===
                "cl_cruise": 1.20,   # 设计点升力 — 验证巡航状态在翼型高效区内
            # === 配平代价（合计占比 ~7%）===
                "cm0_abs": 0.80,     # 零升力矩 — 力矩过大增加配平舵面偏转与配平阻力
            # === 操控品质组（合计占比 ~10%）===
                "alpha_range": 0.80, # 线性段范围 — 巡航中扰动/改出裕度
                "alpha_slope": 0.40, # 线性段斜率 — 纵向响应灵敏度
            # === 低速安全底线组（合计占比 ~9%）===
                "cl_max": 0.60,      # 最大升力 — 起降安全最低要求
                "stall_flat": 0.50,  # 失速前平坦度 — 渐进失速保护
                "ld_max": 0.40,      # 最大升阻比 — 巡航ld_cruise已覆盖大部分信息，冗余参考
                },
            cruise_cl=0.40,
            hard_constraints={
                "cd_min": (0.0, 0.015),      # Cdmin 必须 < 0.015
                "cm0_abs": (0.0, 0.1),      # |Cm0| 必须 < 0.1
                "cl_max": (1.20, float('inf')), # Clmax 必须 > 1.20（起降安全底线）
                },
        ),

        "general": ScoreConfig(
            name="多任务通用翼型",
            weights={
            # === 综合性能核心组（合计占比 ~42%）===
                "cl_max": 1.80,      # 最大升力 — 机动/起降/复飞裕度，通用飞机第一需求
                "ld_max": 1.90,      # 最大升阻比 — 综合气动效率表征
                "alpha_range": 1.50, # 线性段范围 — 多任务操控宽容度，大迎角机动空间
        
            # === 巡航性能组（合计占比 ~36%）===
                "ld_cruise": 1.40,   # 巡航升阻比 — 巡航仍为最主要任务段
                "cd_min": 1.10,      # 最小阻力 — 基础效率
                "cd_cruise": 1.10,   # 巡航阻力 — 巡航功率需求
                "cruise_flat": 1.00, # 巡航平坦度 — 巡航包线稳定性
            # === 安全操控组（合计占比 ~23%）===
                "stall_flat": 1.20,  # 失速前平坦度 — 通用飞机渐进失距保护，安全性权重提升
                "alpha_slope": 0.90, # 线性段斜率 — 操控品质/纵向静稳定性相关
                "cm0_abs": 0.80,     # 零升力矩 — 配平阻力与舵面容量
                "cl_cruise": 0.60,   # 设计点升力 — 巡航状态可行性验证
                },
            cruise_cl=0.40,
            hard_constraints={
                "cd_min": (0.0, 0.020),
                "cm0_abs": (0.0, 0.10),
                "cl_max": (1.40, float('inf')), # 通用场景Clmax要求更高（机动裕度）
            },
        ),
    }

    def __init__(
        self,
        db: AirfoilDB,
        mission: MissionProfile,
        xfoil: XfoilCaller,
    ):
        self.db = db
        self.mission = mission
        self.xfoil = xfoil
        self.candidates: List[AirfoilCandidate] = []
        self.source_filters: Dict[str, str] = {}
        # 实例级场景配置：cruise_cl 使用用户指定的设计目标巡航 CL
        self.scenarios: Dict[str, ScoreConfig] = {
            name: replace(cfg, cruise_cl=mission.design_target_cl_cruise)
            for name, cfg in self.SCENARIOS.items()
        }

    # ---------- 特征提取 ----------

    @staticmethod
    def extract_features(
        cl: np.ndarray,
        cd: np.ndarray,
        cm: Optional[np.ndarray] = None,
        alpha: Optional[np.ndarray] = None,
        cruise_cl: float = 0.40,
        flatness_band: float = 0.15,
    ) -> Dict[str, float]:
        """从单条极曲线提取全部评分指标。"""
        cl = np.asarray(cl)
        cd = np.asarray(cd)
        if len(cl) != len(cd):
            raise ValueError("CL 与 CD 长度不一致")

        mask = cd > 1e-6
        cl_f = cl[mask]
        cd_f = cd[mask]
        if len(cl_f) < 5:
            return {k: float("nan") for k in [
                "ld_max", "cl_max", "cd_min", "cm0_abs", "cl_cruise",
                "ld_cruise", "cruise_flat", "stall_flat", "alpha_slope", "alpha_range",
            ]}

        ld = cl_f / cd_f
        ld_max = float(np.percentile(ld, 99))
        cl_max = float(np.max(cl_f))
        cd_min = float(np.min(cd_f))

        if cm is not None and len(cm) == len(cl):
            cm_arr = np.asarray(cm)
            idx = np.argsort(np.abs(cl))
            cm0_abs = abs(float(np.interp(0.0, cl[idx[:10]], cm_arr[idx[:10]])))
        else:
            cm0_abs = float("nan")

        idx_cruise = int(np.argmin(np.abs(cl_f - cruise_cl)))
        cl_cruise = float(cl_f[idx_cruise])
        ld_cruise = (
            float(cl_cruise / cd_f[idx_cruise]) if cd_f[idx_cruise] > 1e-6 else 0.0
        )

        cruise_mask = (cl_f >= cruise_cl - flatness_band) & (cl_f <= cruise_cl + flatness_band)
        cruise_flat = float(np.std(cd_f[cruise_mask])) if np.sum(cruise_mask) >= 3 else float("nan")

        stall_upper = min(0.8, cl_max - 0.05)
        stall_mask = (cl_f >= 0.6) & (cl_f <= stall_upper)
        stall_flat = float(np.std(cd_f[stall_mask])) if np.sum(stall_mask) >= 3 else float("nan")

        alpha_slope = float("nan")
        alpha_range = float("nan")
        if alpha is not None and len(alpha) == len(cl):
            alpha_arr = np.asarray(alpha)
            linear_mask = (cl >= 0.2) & (cl <= min(0.8, cl_max * 0.85))
            if np.sum(linear_mask) >= 3:
                a_lin = alpha_arr[linear_mask]
                c_lin = cl[linear_mask]
                alpha_slope = float(np.polyfit(a_lin, c_lin, 1)[0])
                alpha_range = float(np.max(a_lin) - np.min(a_lin))

        return {
            "ld_max": ld_max,
            "cl_max": cl_max,
            "cd_min": cd_min,
            "cm0_abs": cm0_abs,
            "cl_cruise": cl_cruise,
            "ld_cruise": ld_cruise,
            "cruise_flat": cruise_flat,
            "stall_flat": stall_flat,
            "alpha_slope": alpha_slope,
            "alpha_range": alpha_range,
        }

    # ---------- 几何筛选 ----------

    def geometric_filter(
        self,
        airfoils: Dict[str, Path],
        max_workers: int = _default_workers(),
    ) -> List[AirfoilCandidate]:
        """按弯度/厚度几何范围初筛，返回候选列表。"""
        candidates = AirfoilGeom.analyze_batch(airfoils, max_workers=max_workers)
        passed: List[AirfoilCandidate] = []
        for c in candidates:
            if (
                self.mission.camber_min <= c.camber <= self.mission.camber_max
                and self.mission.thickness_min <= c.thickness <= self.mission.thickness_max
            ):
                passed.append(c)
        print(
            f"几何初筛: {len(passed)} / {len(airfoils)} 通过 "
            f"(弯度 {self.mission.camber_min}-{self.mission.camber_max}%, "
            f"厚度 {self.mission.thickness_min}-{self.mission.thickness_max}%)"
        )
        return passed

    # ---------- 气动指标计算 ----------

    @staticmethod
    def compute_metrics(c: AirfoilCandidate, target_cl: float):
        """从极曲线计算并填充候选翼型各项性能指标。"""
        if not c.polars:
            return
        alpha = np.array([p["alpha"] for p in c.polars])
        cl = np.array([p["CL"] for p in c.polars])
        cd = np.array([p["CD"] for p in c.polars])
        cm = np.array([p.get("CM", 0.0) for p in c.polars])

        if len(alpha) < 3:
            return

        ld = np.divide(cl, cd, out=np.zeros_like(cl), where=cd > 1e-12)
        c.cl_max = float(np.max(cl))
        c.alpha_cl_max = float(alpha[np.argmax(cl)])
        c.cd_min = float(np.min(cd))
        c.ld_max = float(np.max(ld))
        c.alpha_ld_max = float(alpha[np.argmax(ld)])
        c.cm_0 = float(np.interp(0.0, alpha, cm)) if len(alpha) > 1 else 0.0

        # 设计点（最接近目标巡航 CL）
        idx_design = int(np.argmin(np.abs(cl - target_cl)))
        c.cl_design = float(cl[idx_design])
        c.cd_design = float(cd[idx_design])
        c.ld_design = (
            float(cl[idx_design] / cd[idx_design]) if cd[idx_design] > 1e-12 else 0.0
        )

        # 升力线斜率（线性段 -2°~5°）
        mask = (alpha > -2.0) & (alpha < 5.0)
        if np.sum(mask) > 3:
            slope, intercept = np.polyfit(alpha[mask], cl[mask], 1)
            c.cl_alpha_deg = float(slope)          # dCL/dAlpha (1/deg)
            c.cl_alpha = float(slope) * 180.0 / np.pi  # dCL/dAlpha (1/rad)

            # 线性段范围：实际 CL 与线性拟合偏差 < 0.05 的连续 alpha 区间
            fitted = slope * alpha + intercept
            residual = np.abs(cl - fitted)
            linear_mask = residual < 0.05
            if np.any(linear_mask):
                c.alpha_linear_start = float(np.min(alpha[linear_mask]))
                c.alpha_linear_end = float(np.max(alpha[linear_mask]))
                c.alpha_range = c.alpha_linear_end - c.alpha_linear_start

        # 阻力极曲线平坦度：0 ~ min(0.8, cl_max-0.1) 范围内 CD 的波动
        cl_oper_max = min(0.8, max(c.cl_max - 0.1, 0.0))
        if cl_oper_max > 0.15:
            op_mask = (cl >= 0.0) & (cl <= cl_oper_max)
            if np.sum(op_mask) > 2:
                c.cd_flatness = float(np.max(cd[op_mask]) - np.min(cd[op_mask]))
            else:
                c.cd_flatness = 999.0
        else:
            c.cd_flatness = 999.0

        # 巡航区平坦度：设计巡航 CL=0.40 ± 0.15 范围内 CD 标准差
        cruise_band = 0.15
        cruise_cl = 0.40
        cruise_mask = (cl >= cruise_cl - cruise_band) & (cl <= cruise_cl + cruise_band)
        if np.sum(cruise_mask) > 2:
            c.cruise_flatness = float(np.std(cd[cruise_mask]))
        else:
            c.cruise_flatness = 999.0

        # 失速前平坦度：CL 0.6 ~ min(0.8, cl_max-0.05) 范围内 CD 标准差
        stall_upper = min(0.8, max(c.cl_max - 0.05, 0.0))
        stall_mask = (cl >= 0.6) & (cl <= stall_upper)
        if np.sum(stall_mask) > 2:
            c.stall_flatness = float(np.std(cd[stall_mask]))
        else:
            c.stall_flatness = 999.0

        # 力矩系数极值
        if len(cm) > 0:
            c.cm_min = float(np.min(cm))
            c.cm_max = float(np.max(cm))

    # ---------- 气动后筛 ----------

    def aero_filter(self, candidates: List[AirfoilCandidate]) -> List[AirfoilCandidate]:
        """按最大升力系数阈值精筛；阈值为 0 时不启用。"""
        if self.mission.cl_max_min <= 0:
            return candidates
        # 没有极曲线数据时跳过过滤，避免无 XFOIL 时全部排除
        has_aero = any(c.cl_max != 0.0 for c in candidates)
        if not has_aero:
            warnings.warn(
                f"设置了 CLmax≥{self.mission.cl_max_min}，但候选翼型缺少气动数据，跳过该过滤。"
            )
            return candidates
        passed = [c for c in candidates if c.cl_max >= self.mission.cl_max_min]
        print(f"气动后筛 (CLmax≥{self.mission.cl_max_min}): {len(passed)} / {len(candidates)} 通过")
        return passed

    def _split_by_0_10_convergence(
        self, candidates: List[AirfoilCandidate], tol: float = 0.01
    ) -> Tuple[List[AirfoilCandidate], List[AirfoilCandidate]]:
        """按 0°~10° 迎角收敛性拆分候选翼型；无极曲线数据时视为收敛。"""
        alpha_list = self.mission.xfoil_alpha_list()
        target_alphas = [a for a in alpha_list if 0.0 - tol <= a <= 10.0 + tol]
        if not target_alphas:
            return candidates, []

        thresholds = {2: 1.5, 3: 2.0, 4: 3.0}  # 缺失点数&对应的间隔阈值容限，超过则视为不收敛

        def _is_converged(c: AirfoilCandidate) -> bool:
            if not c.polars:
                return True
            converged_alphas = {float(p["alpha"]) for p in c.polars}
            missing = [
                a
                for a in target_alphas
                if not any(abs(a - ca) <= tol for ca in converged_alphas)
            ]
            n = len(missing)
            if n == 0:
                return True
            if n >= 5:
                return False
            threshold = thresholds.get(n, 0.0)
            missing_sorted = sorted(missing)
            return all(
                missing_sorted[i + 1] - missing_sorted[i] > threshold
                for i in range(n - 1)
            )

        convergent: List[AirfoilCandidate] = []
        non_convergent: List[AirfoilCandidate] = []
        for c in candidates:
            (convergent if _is_converged(c) else non_convergent).append(c)
        return convergent, non_convergent

    @staticmethod
    def _copy_candidates_to_dir(candidates: List[AirfoilCandidate], dest_dir: Path):
        """将候选翼型 .dat 文件复制到指定目录；复制前先清空目录内旧的 .dat 文件，避免残留。"""
        dest_dir.mkdir(parents=True, exist_ok=True)
        for existing in dest_dir.glob("*.dat"):
            existing.unlink()
        for c in candidates:
            if c.filepath.exists():
                shutil.copy(c.filepath, dest_dir / f"{c.name}.dat")

    # ---------- 场景评分 ----------

    def _feature_dataframe(self) -> pd.DataFrame:
        """将 self.candidates 转换为场景评分所需的特征 DataFrame。"""
        records = []
        for c in self.candidates:
            # 优先使用候选对象上已计算的指标；缺失时用 NaN
            records.append(
                {
                    "name": c.name,
                    "ld_max": c.ld_max,
                    "cl_max": c.cl_max,
                    "cd_min": c.cd_min,
                    "cm0_abs": abs(c.cm_0),
                    "cl_cruise": c.cl_design,
                    "cd_cruise": c.cd_design,
                    "ld_cruise": c.ld_design,
                    "cruise_flat": c.cruise_flatness,
                    "stall_flat": c.stall_flatness,
                    "alpha_slope": c.cl_alpha_deg,
                    "alpha_range": c.alpha_range,
                }
            )
        return pd.DataFrame(records)

    @staticmethod
    def _robust_normalize(
        values: np.ndarray,
        p_low: float,
        p_high: float,
        invert: bool = False,
    ) -> np.ndarray:
        """基于百分位的鲁棒归一化。"""
        v = np.asarray(values, dtype=float)
        if p_high - p_low < 1e-12:
            return np.full_like(v, 0.5)
        normed = (v - p_low) / (p_high - p_low)
        normed = np.clip(normed, 0.0, 1.0)
        if invert:
            normed = 1.0 - normed
        return normed

    @classmethod
    def compute_scores(cls, df: pd.DataFrame, cfg: ScoreConfig) -> pd.DataFrame:
        """对翼型特征 DataFrame 进行综合评分。"""
        df = df.copy()
        required = list(cfg.weights.keys())
        missing = [c for c in required if c not in df.columns]
        if missing:
            raise ValueError(f"缺少必要列: {missing}")

        # 权重归一化到总分=10
        w_sum = sum(cfg.weights.values())
        weights = {k: v / w_sum * 10.0 for k, v in cfg.weights.items()}

        # 硬约束淘汰
        mask = pd.Series(True, index=df.index)
        if cfg.hard_constraints:
            for col, (lo, hi) in cfg.hard_constraints.items():
                if col in df.columns:
                    mask &= (df[col] >= lo) & (df[col] <= hi)

        df["passed_constraint"] = mask

        # 逐指标鲁棒归一化
        score_cols: Dict[str, List[float]] = {}
        for col in required:
            invert = col in {"cd_min", "cd_cruise", "cruise_flat", "stall_flat", "cm0_abs"}
            valid_vals = df.loc[mask, col].replace([np.inf, -np.inf], np.nan).dropna().values
            if len(valid_vals) < 5:
                score_cols[f"score_{col}"] = [np.nan] * len(df)
                continue

            p_low = float(np.nanpercentile(valid_vals, cfg.robust_low))
            p_high = float(np.nanpercentile(valid_vals, cfg.robust_high))
            col_vals = df[col].replace([np.inf, -np.inf], np.nan).values
            normed = cls._robust_normalize(col_vals, p_low, p_high, invert=invert)
            score_cols[f"score_{col}"] = normed.tolist()

        score_df = pd.DataFrame(score_cols, index=df.index)
        total = np.zeros(len(df))
        for col, w in weights.items():
            total += score_df[f"score_{col}"].fillna(0).values * w

        df["score_total"] = total
        df["score_total"] = df["score_total"].where(mask, -np.inf)

        df = pd.concat([df, score_df.add_prefix("score_")], axis=1)
        return df.sort_values("score_total", ascending=False)

    def score_candidates(
        self,
        scenario: str = "cruise",
        custom_config: Optional[ScoreConfig] = None,
    ) -> pd.DataFrame:
        """对当前候选翼型按指定场景评分并返回带得分 DataFrame。"""
        cfg = custom_config if custom_config else self.scenarios[scenario]
        df = self._feature_dataframe()
        return self.compute_scores(df, cfg)

    def _sort_by_score_total(
        self,
        scenario: str = "cruise",
        custom_config: Optional[ScoreConfig] = None,
    ) -> None:
        """按 compute_scores() 的 score_total 对 self.candidates 排序。"""
        if not self.candidates:
            return
        df = self.score_candidates(scenario=scenario, custom_config=custom_config)
        score_map = df.set_index("name")["score_total"].to_dict()
        self.candidates.sort(
            key=lambda c: score_map.get(c.name, float("-inf")), reverse=True
        )

    # ---------- 批量评估 ----------

    def evaluate_all(
        self,
        candidates: List[AirfoilCandidate],
        max_workers: int = _default_workers(),
        post_csv: Optional[Path] = None,
    ):
        """对候选翼型进行气动评估：XFOIL、CSV 二次分析或仅几何。"""
        if post_csv is not None and post_csv.exists():
            print(f"读取外部 CSV: {post_csv}")
            candidates = PostCsvAnalyzer.attach_to_candidates(post_csv, candidates)
            for c in candidates:
                AirfoilFilter.compute_metrics(c, self.mission.design_target_cl_cruise)
            candidates = self.aero_filter(candidates)
            self.candidates = [c for c in candidates if c.polars]
            self._sort_by_score_total()
            return

        if self.xfoil.available:
            print("检测到 XFOIL，开始批量计算极曲线...")
            candidates = self.xfoil.run_batch(
                candidates, self.mission, max_workers=max_workers
            )
        else:
            warnings.warn("未检测到 XFOIL，跳过气动计算，将生成 Profili 引导。")

        for c in candidates:
            AirfoilFilter.compute_metrics(c, self.mission.design_target_cl_cruise)

        candidates = self.aero_filter(candidates)

        # 若 XFOIL 可用，仅保留有极曲线结果的；否则保留全部几何候选
        if self.xfoil.available:
            self.candidates = [c for c in candidates if c.polars]
        else:
            self.candidates = candidates
        self._sort_by_score_total()

    # ---------- Top-N 选取 ----------

    def top_by_metric(
        self,
        metric_fn: Callable[[AirfoilCandidate], float],
        reverse: bool = True,
        n: int = 10,
    ) -> List[AirfoilCandidate]:
        """按单一指标排序取 Top N。"""
        sorted_c = sorted(self.candidates, key=metric_fn, reverse=reverse)
        return sorted_c[:n]

    # ---------- 排名表格 ----------

    def build_table(
        self,
        scenario: str = "cruise",
        custom_config: Optional[ScoreConfig] = None,
        source_filters: Optional[Dict[str, str]] = None,
    ) -> pd.DataFrame:
        """构建排名表：按指定指标顺序排列，指标间空行，综合排名置于最后。"""
        metrics: Dict[str, Tuple[Callable[[AirfoilCandidate], float], bool]] = {
            "设计点升阻比 (L/D)@CLcruise": (lambda c: c.ld_design, True),
            "设计点巡航 CL": (lambda c: c.cl_design, True),
            "设计点巡航 CD": (lambda c: -c.cd_design, True),  # 越小越好，用负值反向
            "最大升阻比 (L/D)max": (lambda c: c.ld_max, True),
            "最大升力系数 CLmax": (lambda c: c.cl_max, True),
            "最小阻力系数 Cdmin": (lambda c: -c.cd_min, True),  # 越小越好，用负值反向
            "阻力极曲线平坦度": (lambda c: -c.cd_flatness, True),  # 越小越好，用负值反向
            "线性段斜率 α": (lambda c: c.cl_alpha, True),
            "线性段范围 α_range": (lambda c: c.alpha_range, True),
            "零升力矩系数 Cm0 (绝对值最小)": (lambda c: -abs(c.cm_0), True),
            "零升力矩系数 Cm0 (最小)": (lambda c: c.cm_0, False),
            "零升力矩系数 Cm0 (最大)": (lambda c: c.cm_0, True),
        }

        # 预计算每个翼型在每个指标中的排名与数值
        metric_values: Dict[str, Dict[str, float]] = {}
        metric_ranks: Dict[str, Dict[str, int]] = {}
        for metric_name, (fn, reverse) in metrics.items():
            sorted_c = sorted(self.candidates, key=fn, reverse=reverse)
            metric_values[metric_name] = {}
            metric_ranks[metric_name] = {}
            for rank, c in enumerate(sorted_c, 1):
                raw_value = fn(c)
                if "Cdmin" in metric_name or "平坦度" in metric_name or metric_name == "设计点巡航 CD":
                    value = -raw_value
                else:
                    value = raw_value
                metric_values[metric_name][c.name] = round(float(value), 4)
                metric_ranks[metric_name][c.name] = rank

        # 场景综合评分
        scored_df = self.score_candidates(scenario=scenario, custom_config=custom_config)
        overall_sorted = scored_df[scored_df["passed_constraint"]].sort_values(
            "score_total", ascending=False
        )
        overall_ranks: Dict[str, int] = {
            row["name"]: rank for rank, (_, row) in enumerate(overall_sorted.iterrows(), 1)
        }

        # 每个翼型的最佳排名（指标 Top10 + 综合）
        best_rank_per_airfoil: Dict[str, int] = {}
        # 每个翼型进入 Top5 的指标数量（用于 Excel 背景色，保持 Top5 不变）
        top5_count_per_airfoil: Dict[str, int] = {}
        for name, ranks in metric_ranks.items():
            for airfoil_name, rank in ranks.items():
                if rank <= 5:
                    best_rank_per_airfoil[airfoil_name] = min(
                        best_rank_per_airfoil.get(airfoil_name, 999), rank
                    )
                    top5_count_per_airfoil[airfoil_name] = top5_count_per_airfoil.get(airfoil_name, 0) + 1
        for airfoil_name, rank in overall_ranks.items():
            best_rank_per_airfoil[airfoil_name] = min(
                best_rank_per_airfoil.get(airfoil_name, 999), rank
            )
        self._top5_count_per_airfoil = top5_count_per_airfoil

        # 其他指标列（成对：数值 + 排名）
        other_metric_cols: List[str] = []
        for m in metrics.keys():
            other_metric_cols.extend([m, f"{m}_排名"])

        source_filters = source_filters or self.source_filters or {}
        include_source = bool(source_filters)
        base_cols = ["性能指标", "翼型名称", "排名", "数值", "弯度%", "厚度%"]
        if include_source:
            base_cols.append("来源初筛条件")

        rows: List[Dict] = []
        empty_row: Dict = {col: None for col in (base_cols + other_metric_cols)}
        empty_row["性能指标"] = ""

        def make_base_row(metric_name: str, rank: int, c: AirfoilCandidate, value: float) -> Dict:
            row = {
                "性能指标": metric_name,
                "翼型名称": c.name,
                "排名": rank,
                "数值": value,
                "弯度%": round(c.camber, 2),
                "厚度%": round(c.thickness, 2),
            }
            if include_source:
                row["来源初筛条件"] = source_filters.get(c.name, "本批次")
            return row

        def add_other_metrics(row: Dict, current_metric: str, airfoil_name: str, is_best: bool, fill_all: bool = False):
            for m in metrics.keys():
                if m == current_metric:
                    row[m] = None
                    row[f"{m}_排名"] = None
                    continue
                if (is_best or fill_all) and airfoil_name in metric_values[m]:
                    row[m] = metric_values[m][airfoil_name]
                    row[f"{m}_排名"] = metric_ranks[m][airfoil_name]
                else:
                    row[m] = None
                    row[f"{m}_排名"] = None

        # 按指定顺序输出各指标 Top10，指标间插入空行
        for metric_name in metrics.keys():
            fn, reverse = metrics[metric_name]
            sorted_c = sorted(self.candidates, key=fn, reverse=reverse)
            for rank, c in enumerate(sorted_c[:10], 1):
                value = metric_values[metric_name][c.name]
                row = make_base_row(metric_name, rank, c, value)
                is_best = best_rank_per_airfoil.get(c.name, 999) == rank
                add_other_metrics(row, metric_name, c.name, is_best)
                rows.append(row)
            rows.append(empty_row.copy())

        # 综合排名（按场景评分）置于最后
        top_overall = overall_sorted.head(10)
        for rank, (_, row) in enumerate(top_overall.iterrows(), 1):
            c = next((x for x in self.candidates if x.name == row["name"]), None)
            if c is None:
                continue
            base_row = make_base_row("综合性能", rank, c, round(float(row["score_total"]), 4))
            is_best = best_rank_per_airfoil.get(c.name, 999) == rank
            # 综合性能 Top10 翼型在综合板块显示全部指标数值与排名
            add_other_metrics(base_row, "综合性能", c.name, is_best, fill_all=True)
            rows.append(base_row)

        df = pd.DataFrame(rows, columns=base_cols + other_metric_cols)
        # 排名列使用可空整数
        rank_cols = ["排名"] + [col for col in df.columns if col.endswith("_排名")]
        for col in rank_cols:
            df[col] = df[col].astype("Int64")
        return df

    # ---------- Matplotlib 备用五合一图 ----------

    def plot_polars_png(self, save_path: Path, top_n: int = 10):
        """生成 PNG 五合一对比图（备用）。"""
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            warnings.warn("matplotlib 未安装，跳过 PNG 图表。")
            return

        fig, axes = plt.subplots(3, 2, figsize=(14, 16))
        fig.suptitle("翼型气动特性五合一对比", fontsize=14)
        axes = axes.flatten()

        subplots = [
            ("alpha", "CL", "CL-α (按 CLmax Top10)", lambda c: c.cl_max, True, "α (°)", "CL"),
            ("alpha", "CD", "CD-α (按 Cdmin Top10)", lambda c: -c.cd_min, True, "α (°)", "CD"),
            ("CD", "CL", "CL-CD (按 (L/D)max Top10)", lambda c: c.ld_max, True, "CD", "CL"),
            ("alpha", "LD", "L/D-α (按 (L/D)max Top10)", lambda c: c.ld_max, True, "α (°)", "L/D"),
            ("alpha", "CM", "Cm-α (按 |Cm0| 最小 Top10)", lambda c: -abs(c.cm_0), True, "α (°)", "Cm"),
        ]
        colors = plt.cm.tab10(np.linspace(0, 1, top_n))

        for ax_idx, (xkey, ykey, title, metric_fn, reverse, xlabel, ylabel) in enumerate(
            subplots
        ):
            ax = axes[ax_idx]
            top = self.top_by_metric(metric_fn, reverse=reverse, n=top_n)
            for i, c in enumerate(top):
                if not c.polars:
                    continue
                x = [p.get(xkey, 0.0) for p in c.polars]
                y = [
                    p.get("CL", 0.0) / max(p.get("CD", 1e-12), 1e-12)
                    if ykey == "LD"
                    else p.get(ykey, 0.0)
                    for p in c.polars
                ]
                ax.plot(x, y, label=c.name, color=colors[i], linewidth=1.2)
            if ykey == "CL":
                ax.axhline(
                    self.mission.target_cl_cruise,
                    color="k",
                    linestyle="--",
                    alpha=0.4,
                    label="目标巡航 CL",
                )
            ax.set_xlabel(xlabel)
            ax.set_ylabel(ylabel)
            ax.set_title(title)
            ax.legend(loc="best", fontsize=7)
            ax.grid(True, alpha=0.3)

        # 隐藏第 6 个子图
        axes[-1].axis("off")
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"PNG 极曲线图已保存: {save_path}")

    # ---------- 导出 ----------

    @staticmethod
    def _autofit_excel_columns(ws):
        """根据单元格内容自动调整 openpyxl 工作表列宽。"""
        try:
            from openpyxl.utils import get_column_letter
        except ImportError:
            return
        for column in ws.columns:
            max_length = 0
            column_letter = get_column_letter(column[0].column)
            for cell in column:
                try:
                    val = cell.value
                    if val is not None:
                        max_length = max(max_length, len(str(val)))
                except Exception:
                    pass
            adjusted_width = min(max_length + 2, 50)
            ws.column_dimensions[column_letter].width = adjusted_width

    @staticmethod
    def _color_empty_rows(ws, fill: str = "FFC000"):
        """将 性能指标 为空的行填充为指定颜色。"""
        try:
            from openpyxl.styles import PatternFill
        except ImportError:
            return
        fill = PatternFill(start_color=fill, end_color=fill, fill_type="solid")
        for row in ws.iter_rows(min_row=2, max_row=ws.max_row):
            if row[0].value is None or str(row[0].value).strip() == "":
                for cell in row:
                    cell.fill = fill

    @staticmethod
    def _color_top5_rows(ws, top5_count_per_airfoil: Dict[str, int]):
        """按翼型进入 Top5 的指标数填充行背景色（1~7 个分别对应灰阶）。"""
        try:
            from openpyxl.styles import PatternFill
        except ImportError:
            return
        color_map = {
            1: "EAEAEA",
            2: "DDDDDD",
            3: "C0C0C0",
            4: "B2B2B2",
            5: "969696",
            6: "808080",
            7: "777777",
        }
        fills = {
            k: PatternFill(start_color=v, end_color=v, fill_type="solid")
            for k, v in color_map.items()
        }

        # 定位"翼型名称"列
        name_col_idx = None
        header = next(ws.iter_rows(min_row=1, max_row=1))
        for idx, cell in enumerate(header):
            if cell.value == "翼型名称":
                name_col_idx = idx
                break
        if name_col_idx is None:
            return

        for row in ws.iter_rows(min_row=2, max_row=ws.max_row):
            # 跳过空行分隔符
            if row[0].value is None or str(row[0].value).strip() == "":
                continue
            airfoil_name = row[name_col_idx].value
            if airfoil_name is None:
                continue
            count = top5_count_per_airfoil.get(str(airfoil_name), 0)
            fill = fills.get(count)
            if fill:
                for cell in row:
                    cell.fill = fill

    @staticmethod
    def _set_excel_font(ws, font_name: str = "等线", font_size: int = 11):
        """设置工作表所有单元格字体；首行作为表头加粗。"""
        try:
            from openpyxl.styles import Font
        except ImportError:
            return
        normal_font = Font(name=font_name, size=font_size)
        header_font = Font(name=font_name, size=font_size, bold=True)
        for row_idx, row in enumerate(ws.iter_rows(), start=1):
            for cell in row:
                cell.font = header_font if row_idx == 1 else normal_font

    def _write_ranking_sheet(
        self,
        writer,
        sheet_name: str,
        scenario: str,
        source_filters: Optional[Dict[str, str]] = None,
    ):
        """写入单个场景的排名表工作表。"""
        df = self.build_table(scenario=scenario, source_filters=source_filters)
        df.to_excel(writer, sheet_name=sheet_name, index=False)
        ws = writer.book[sheet_name]
        self._autofit_excel_columns(ws)
        self._color_empty_rows(ws)
        self._color_top5_rows(ws, getattr(self, "_top5_count_per_airfoil", {}))
        self._set_excel_font(ws)

    def export(
        self,
        out_dir: Path,
        suffix: str = "",
        source_filters: Optional[Dict[str, str]] = None,
    ):
        """导出全部结果：表格、图表、候选文件、summary.json。

        Args:
            suffix: 文件名后缀，如 "1.00e6-0.4000-1-1"；为空时保持旧命名。
            source_filters: 翼型名称 -> 来源初筛条件标签。
        """
        out_dir.mkdir(parents=True, exist_ok=True)
        if suffix:
            suffix = f"-{suffix}"
        source_filters = source_filters or self.source_filters or {}

        # 0°~10° 迎角收敛性检查：不收敛者不入排名，复制到 NOT CONVERGED 文件夹
        if any(c.polars for c in self.candidates):
            convergent, non_convergent = self._split_by_0_10_convergence(self.candidates)
            if non_convergent:
                nc_dir = out_dir / "NOT CONVERGED"
                self._copy_candidates_to_dir(non_convergent, nc_dir)
                print(
                    f"0°~10° 不收敛翼型: {len(non_convergent)} / {len(self.candidates)} 个，"
                    f"已复制到: {nc_dir}"
                )
                for c in non_convergent:
                    source_filters.pop(c.name, None)
            self.candidates = convergent

        if not self.candidates:
            warnings.warn("无有效候选翼型，仅生成空结果文件。")
            for scenario in ("cruise", "general"):
                empty_csv = out_dir / f"RANKING-{scenario}{suffix}.csv"
                empty_csv.write_text("\ufeff无有效候选翼型\n", encoding="utf-8")
                print(f"排名表 CSV ({scenario}): {empty_csv}")
            return

        # 排名表 CSV：长航时巡航与多任务通用分别输出
        for scenario, label in (("cruise", "长航时巡航"), ("general", "多任务通用")):
            df = self.build_table(scenario=scenario, source_filters=source_filters)
            csv_path = out_dir / f"RANKING-{scenario}{suffix}.csv"
            df.to_csv(csv_path, index=False, encoding="utf-8-sig")
            print(f"排名表 CSV ({label}): {csv_path}")

        # Excel：长航时巡航与多任务通用分 sheet 存放
        xlsx_path = out_dir / f"RANKING{suffix}.xlsx"
        try:
            import openpyxl

            with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
                self._write_ranking_sheet(writer, "长航时巡航", "cruise", source_filters)
                self._write_ranking_sheet(writer, "多任务通用", "general", source_filters)
                self.plot_polars_excel(writer.book, sheet_name="极曲线对比")
            print(f"Excel 排名表+图表: {xlsx_path}")
        except Exception as e:
            warnings.warn(f"生成 Excel 失败: {e}")

        # PNG 备用图
        self.plot_polars_png(out_dir / f"polar_comparison{suffix}.png", top_n=10)

        # 候选文件 Top 20
        cand_dir = out_dir / f"airfoil candidates{suffix}"
        cand_dir.mkdir(exist_ok=True)
        for c in self.candidates[:20]:
            if c.filepath.exists():
                shutil.copy(c.filepath, cand_dir / f"{c.name}.dat")
        print(f"Top 20 候选翼型已复制到: {cand_dir}")

        # summary.json
        summary = {
            "mission": asdict(self.mission),
            "top10": [
                {k: v for k, v in asdict(c).items() if k != "polars"}
                for c in self.candidates[:10]
            ],
            "source_filters": source_filters,
            "generated_at": datetime.now().isoformat(),
        }
        (out_dir / f"summary{suffix}.json").write_text(
            json.dumps(summary, indent=2, default=str), encoding="utf-8"
        )
        print(f"参数摘要: {out_dir / f'summary{suffix}.json'}")

    def export_profili(self, out_dir: Path):
        """XFOIL 不可用时导出 Profili 引导文件。"""
        prof_dir = out_dir / "profili_batch"
        prof_dir.mkdir(parents=True, exist_ok=True)
        ProfiliGuide.export_candidates(self.candidates, prof_dir / "dat")
        ProfiliGuide.generate_guide(self.candidates)
        print(f"Profili 候选文件已导出: {prof_dir}")

    def export_fluent_journal(self, out_dir: Path):
        """导出 Fluent 批处理脚本模板。"""
        FluentJournal.generate(self.candidates, self.mission, out_dir / "fluent_batch.jou")
        print(f"Fluent 脚本模板: {out_dir / 'fluent_batch.jou'}")


    # ---------- Excel 五合一图表 ----------

    def plot_polars_excel(self, wb, sheet_name: str = "极曲线对比"):
        """在 Excel 工作簿内绘制 5 个子图，每个子图按对应单一指标取 Top 10。"""
        try:
            from openpyxl.chart import LineChart, Reference
            from openpyxl.utils import get_column_letter
        except ImportError:
            warnings.warn("openpyxl 未安装，跳过 Excel 图表。")
            return

        if sheet_name in wb.sheetnames:
            ws = wb[sheet_name]
            wb.remove(ws)
        ws = wb.create_sheet(sheet_name)

        subplots = [
            ("alpha", "CL", "CL-α (按 CLmax Top10)", lambda c: c.cl_max, True, "α (°)", "CL"),
            ("alpha", "CD", "CD-α (按 Cdmin Top10)", lambda c: -c.cd_min, True, "α (°)", "CD"),
            ("CD", "CL", "CL-CD (按 (L/D)max Top10)", lambda c: c.ld_max, True, "CD", "CL"),
            ("alpha", "LD", "L/D-α (按 (L/D)max Top10)", lambda c: c.ld_max, True, "α (°)", "L/D"),
            ("alpha", "CM", "Cm-α (按 |Cm0| 最小 Top10)", lambda c: -abs(c.cm_0), True, "α (°)", "Cm"),
        ]

        colors = [
            "1F77B4", "FF7F0E", "2CA02C", "D62728", "9467BD",
            "8C564B", "E377C2", "7F7F7F", "BCBD22", "17BECF",
        ]

        # 统一横轴网格（根据子图类型选择）
        alpha_grid = np.arange(-5.0, 16.0, 0.5)
        cd_grid = np.linspace(0.0, 0.05, 51)

        # 排列：3 行 2 列
        positions = [(1, 1), (1, 9), (17, 1), (17, 9), (33, 1)]

        for sp_idx, (xkey, ykey, title, metric_fn, reverse, xlabel, ylabel) in enumerate(
            subplots
        ):
            top = self.top_by_metric(metric_fn, reverse=reverse, n=10)
            data_ws_name = f"_data_{sp_idx}"
            if data_ws_name in wb.sheetnames:
                del wb[data_ws_name]
            dws = wb.create_sheet(data_ws_name)

            if xkey == "alpha":
                x_grid = alpha_grid
            else:
                x_grid = cd_grid

            # 表头：x, airfoil1, ..., airfoil10
            headers = [xlabel] + [c.name for c in top]
            dws.append(headers)

            # 预计算每个翼型的插值函数
            interp_funcs = []
            for c in top:
                if not c.polars:
                    interp_funcs.append(None)
                    continue
                xp = np.array([p.get(xkey, 0.0) for p in c.polars])
                if ykey == "LD":
                    yp = np.array([
                        p.get("CL", 0.0) / max(p.get("CD", 1e-12), 1e-12)
                        for p in c.polars
                    ])
                else:
                    yp = np.array([p.get(ykey, 0.0) for p in c.polars])
                # 去重并排序
                order = np.argsort(xp)
                xp, yp = xp[order], yp[order]
                uniq, idx = np.unique(xp, return_index=True)
                xp, yp = uniq, yp[idx]
                if len(xp) >= 2:
                    interp_funcs.append((xp, yp))
                else:
                    interp_funcs.append(None)

            # 写入数据行
            for xv in x_grid:
                row = [float(xv)]
                for func in interp_funcs:
                    if func is None:
                        row.append(None)
                    else:
                        xp, yp = func
                        if xp[0] <= xv <= xp[-1]:
                            row.append(float(np.interp(xv, xp, yp)))
                        else:
                            row.append(None)
                dws.append(row)

            # 目标巡航 CL 参考线（CL-α、CL-CD）
            target_col = None
            if ykey == "CL" and self.mission.target_cl_cruise > 0:
                target_col = len(top) + 2
                dws.cell(row=1, column=target_col, value="目标巡航 CL")
                for i, _ in enumerate(x_grid, start=2):
                    dws.cell(row=i, column=target_col, value=self.mission.target_cl_cruise)

            chart = LineChart()
            chart.title = title
            chart.style = 2
            chart.y_axis.title = ylabel
            chart.x_axis.title = xlabel
            chart.width = 18
            chart.height = 12
            chart.legend.position = "r"
            chart.display_blanks = "gap"

            n_rows = len(x_grid) + 1
            xvals = Reference(dws, min_col=1, min_row=2, max_row=n_rows)
            for i, c in enumerate(top):
                col = i + 2
                yvals = Reference(dws, min_col=col, min_row=1, max_row=n_rows)
                chart.add_data(yvals, titles_from_data=True)
                chart.set_categories(xvals)
                if chart.series:
                    s = chart.series[-1]
                    s.graphicalProperties.line.solidFill = colors[i % len(colors)]
                    s.graphicalProperties.line.width = 18000

            # 目标线
            if target_col is not None:
                yvals = Reference(
                    dws, min_col=target_col, min_row=1, max_row=n_rows
                )
                chart.add_data(yvals, titles_from_data=True)
                chart.set_categories(xvals)
                if chart.series:
                    s = chart.series[-1]
                    s.graphicalProperties.line.solidFill = "000000"
                    s.graphicalProperties.line.dashStyle = "dash"
                    s.graphicalProperties.line.width = 15000

            r, col = positions[sp_idx]
            ws.add_chart(chart, f"{get_column_letter(col)}{r}")

        # 隐藏数据工作表
        for sp_idx in range(len(subplots)):
            data_ws_name = f"_data_{sp_idx}"
            if data_ws_name in wb.sheetnames:
                wb[data_ws_name].sheet_state = "hidden"


# ========================== 命令行入口 ==========================

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="固定翼飞行器翼型智能筛选与比较工具",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # 任务参数
    p.add_argument("--mtow", type=float, default=85.0, help="最大起飞重量 (kg)")
    p.add_argument("--wing-area", type=float, default=8.5, help="机翼面积 (m²)")
    p.add_argument("--cruise-speed", type=float, default=45.0, help="巡航速度 (m/s)")
    p.add_argument("--stall-speed", type=float, default=28.0, help="失速速度 (m/s)")
    p.add_argument("--alt-cruise", type=float, default=800.0, help="巡航高度 (m)")
    p.add_argument("--alt-takeoff", type=float, default=0.0, help="起飞/失速高度 (m)")
    p.add_argument("--ar", type=float, default=7.5, help="展弦比")
    p.add_argument("--taper", type=float, default=0.45, help="梢根比")

    # 翼型几何约束
    p.add_argument("--camber-min", type=float, default=0.0, help="最小弯度 (%%)")
    p.add_argument("--camber-max", type=float, default=8.0, help="最大弯度 (%%)")
    p.add_argument("--thickness-min", type=float, default=10.0, help="最小厚度 (%%)")
    p.add_argument("--thickness-max", type=float, default=20.0, help="最大厚度 (%%)")
    p.add_argument(
        "--cl-max-min",
        type=float,
        default=1.0,
        help="最大升力系数阈值 CLmax ≥（默认 0 表示不过滤）",
    )

    # 模式与扫描参数
    p.add_argument(
        "--mode",
        type=str,
        default="A",
        choices=["S", "A", "M"],
    )
    p.add_argument(
        "--N-cr",
        type=float,
        default=9.0,
        help="e^n 转捩准则临界放大因子 Ncrit（默认 9）",
    )
    p.add_argument("--alpha-min", type=float, default=-4.0, help="迎角最小值 (°)")
    p.add_argument("--alpha-max", type=float, default=16.0, help="迎角最大值 (°)")
    p.add_argument("--alpha-step", type=float, default=0.5, help="迎角步长 (°)")
    p.add_argument("--re", type=float, default=1_000_000.0, help="雷诺数 (P/A模式)")
    p.add_argument("--re-min", type=float, default=1_000_000.0, help="雷诺数扫描最小值")
    p.add_argument("--re-max", type=float, default=1_500_000.0, help="雷诺数扫描最大值")
    p.add_argument("--re-step", type=float, default=10_000.0, help="雷诺数扫描步长")
    p.add_argument(
        "--design-target-cl-cruise",
        type=float,
        default=0.40,
        help="设计目标巡航 CL（翼型评分用）",
    )

    # 路径与模式
    p.add_argument(
        "--db-dir",
        type=str,
        default=str(DEFAULT_DB_DIR),
        help="翼型数据库缓存目录",
    )
    p.add_argument(
        "--out-dir",
        type=str,
        default=str(DEFAULT_OUT_DIR),
        help="结果输出目录",
    )
    p.add_argument(
        "--xfoil",
        type=str,
        default=default_xfoil_cmd(),
        help="XFOIL 命令路径（默认优先读取 XFOIL_DIR 环境变量）",
    )
    p.add_argument("--no-xfoil", action="store_true", help="禁用 XFOIL，仅几何筛选")
    p.add_argument(
        "--post-csv",
        type=str,
        default=None,
        help="导入外部 CSV 极曲线进行二次分析",
    )
    p.add_argument(
        "--max-geo",
        type=int,
        default=500,
        help="进入气动评估前的几何候选数量上限",
    )
    p.add_argument(
        "--fluent",
        action="store_true",
        help="同时生成 Fluent 批处理脚本模板",
    )
    p.add_argument(
        "--no-batch-pause",
        action="store_true",
        help="分批计算间不暂停询问（默认每 max_geo 个翼型后弹窗确认）",
    )
    return p.parse_args()


# ========================== AIRFOIL_DATA 归档与断点续传 ==========================

@dataclass
class BatchInfo:
    """已归档批次信息。"""

    folder: Path
    re_sig: str
    re_label: str
    mission_sig: str
    filter_sig: str
    batch_no: int
    filter_label: str = ""


def _mission_signature(mission: MissionProfile) -> str:
    """工况参数签名（含真实工况参数与设计目标巡航 CL，不含扫描参数与初筛条件）。"""
    key = (
        f"{mission.mtow_kg:.4f}|{mission.wing_area_m2:.4f}|"
        f"{mission.cruise_speed_ms:.4f}|{mission.stall_speed_ms:.4f}|"
        f"{mission.alt_cruise_m:.4f}|{mission.alt_takeoff_m:.4f}|"
        f"{mission.ar:.4f}|{mission.taper:.4f}|"
        f"{mission.design_target_cl_cruise:.4f}"
    )
    return hashlib.md5(key.encode("utf-8")).hexdigest()[:16]


def _filter_signature(mission: MissionProfile) -> str:
    """初筛条件签名。"""
    key = (
        f"{mission.camber_min:.4f}|{mission.camber_max:.4f}|"
        f"{mission.thickness_min:.4f}|{mission.thickness_max:.4f}|"
        f"{mission.cl_max_min:.4f}"
    )
    return hashlib.md5(key.encode("utf-8")).hexdigest()[:16]


def _filter_label(mission: MissionProfile) -> str:
    """生成人类可读的初筛条件标签。"""
    return (
        f"弯{mission.camber_min:.1f}-{mission.camber_max:.1f}_"
        f"厚{mission.thickness_min:.1f}-{mission.thickness_max:.1f}_"
        f"CLmax{mission.cl_max_min:.2f}"
    )


def _re_values(mission: MissionProfile) -> List[float]:
    """返回需要单独签名的雷诺数列表。

    A 模式为单点 Re；S/M 模式为 xfoil_re_list() 中的每一个 Re 点。
    """
    if mission.mode in ("A",):
        return [float(mission.re_single)]
    return mission.xfoil_re_list()


def _re_signature(re_value: float) -> str:
    """单个雷诺数点的签名。"""
    key = f"{re_value:.6e}"
    return hashlib.md5(key.encode("utf-8")).hexdigest()[:16]


def _re_label(re_value: float) -> str:
    """生成文件系统安全的雷诺数科学计数法标签。

    例如 1.0e6、1.50e5。为兼容目录名，负指数中的 '-' 替换为 'm'。
    """
    label = f"{re_value:.2e}"
    label = label.replace("+", "").replace("-", "m")
    return label


def _candidate_to_dict(c: AirfoilCandidate) -> Dict:
    """将 AirfoilCandidate 序列化为可 JSON 的字典。"""
    d = asdict(c)
    d["filepath"] = str(c.filepath)
    return d


def _candidate_from_dict(d: Dict) -> AirfoilCandidate:
    """从字典恢复 AirfoilCandidate。"""
    d = dict(d)
    d["filepath"] = Path(d["filepath"])
    return AirfoilCandidate(**d)


def _save_batch_state(
    batch_dir: Path,
    candidates: List[AirfoilCandidate],
    mission: MissionProfile,
    args: argparse.Namespace,
    batch_no: int,
    re_sig: str,
    re_label: str,
    re_idx: int,
    mission_idx: int,
    filter_idx: int,
):
    """保存批次签名与候选翼型完整状态（含极曲线），用于断点续传与汇总。

    同一 filter 目录下多个内部批次会合并为同一归档，candidates.json 按翼型名去重，
    后写入的覆盖先写入的。
    """
    signature = {
        "re_sig": re_sig,
        "re_label": re_label,
        "re_idx": re_idx,
        "mission_sig": _mission_signature(mission),
        "mission_idx": mission_idx,
        "filter_sig": _filter_signature(mission),
        "filter_idx": filter_idx,
        "filter_label": _filter_label(mission),
        "batch_no": 1,
        "mission": asdict(mission),
        "filter": {
            "camber_min": mission.camber_min,
            "camber_max": mission.camber_max,
            "thickness_min": mission.thickness_min,
            "thickness_max": mission.thickness_max,
            "cl_max_min": mission.cl_max_min,
        },
    }
    (batch_dir / "signature.json").write_text(
        json.dumps(signature, indent=2, default=str), encoding="utf-8"
    )

    cand_file = batch_dir / "candidates.json"
    merged: Dict[str, Dict] = {}
    if cand_file.exists():
        try:
            merged = {d["name"]: d for d in json.loads(cand_file.read_text(encoding="utf-8"))}
        except Exception:
            pass
    for c in candidates:
        merged[c.name] = _candidate_to_dict(c)
    cand_file.write_text(
        json.dumps(list(merged.values()), indent=2, default=str),
        encoding="utf-8",
    )


def _load_batch_candidates(batch_dir: Path) -> List[AirfoilCandidate]:
    """从批次目录加载已保存的候选翼型。"""
    cand_file = batch_dir / "candidates.json"
    if not cand_file.exists():
        return []
    try:
        data = json.loads(cand_file.read_text(encoding="utf-8"))
        return [_candidate_from_dict(d) for d in data]
    except Exception as e:
        warnings.warn(f"加载批次数据失败 {batch_dir}: {e}")
        return []


def _scan_batches(base_dir: Path) -> List[BatchInfo]:
    """扫描 AIRFOIL_DATA 下所有已归档批次（递归查找 signature.json，兼容新旧目录结构）。"""
    batches: List[BatchInfo] = []
    if not base_dir.exists():
        return batches
    for sig_file in base_dir.rglob("signature.json"):
        folder = sig_file.parent
        try:
            sig = json.loads(sig_file.read_text(encoding="utf-8"))
            re_sig = sig.get("re_sig", "")
            # 忽略旧版无 re_sig 的目录，避免占用新索引
            if not re_sig:
                continue
            batches.append(
                BatchInfo(
                    folder=folder,
                    re_sig=re_sig,
                    re_label=sig.get("re_label", ""),
                    mission_sig=sig["mission_sig"],
                    filter_sig=sig["filter_sig"],
                    filter_label=sig.get("filter_label", ""),
                    batch_no=sig.get("batch_no", 0),
                )
            )
        except Exception:
            continue
    return batches


def _assign_indices(
    known_batches: List[BatchInfo],
    current_re_sig: str,
    current_mission_sig: str,
    current_filter_sig: str,
) -> Tuple[int, int, int]:
    """分配雷诺数序号 i、工况序号 j、初筛条件序号 k（均从 1 开始）。"""
    sorted_batches = sorted(
        known_batches, key=lambda b: (b.re_label, b.mission_sig, b.filter_sig, str(b.folder))
    )

    re_groups: Dict[str, List[BatchInfo]] = {}
    for b in sorted_batches:
        re_groups.setdefault(b.re_sig, []).append(b)
    re_sigs = [
        sig for sig, _ in sorted(
            re_groups.items(),
            key=lambda kv: min(
                (b.re_label, b.mission_sig, b.filter_sig, str(b.folder)) for b in kv[1]
            ),
        )
    ]
    re_idx = (
        re_sigs.index(current_re_sig) + 1
        if current_re_sig in re_sigs
        else len(re_sigs) + 1
    )

    mission_groups: Dict[str, List[BatchInfo]] = {}
    for b in re_groups.get(current_re_sig, []):
        mission_groups.setdefault(b.mission_sig, []).append(b)
    mission_sigs = [
        sig for sig, _ in sorted(
            mission_groups.items(),
            key=lambda kv: min(
                (b.re_label, b.mission_sig, b.filter_sig, str(b.folder)) for b in kv[1]
            ),
        )
    ]
    mission_idx = (
        mission_sigs.index(current_mission_sig) + 1
        if current_mission_sig in mission_sigs
        else len(mission_sigs) + 1
    )

    filter_groups: Dict[str, List[BatchInfo]] = {}
    for b in mission_groups.get(current_mission_sig, []):
        filter_groups.setdefault(b.filter_sig, []).append(b)
    filter_sigs = [
        sig for sig, _ in sorted(
            filter_groups.items(),
            key=lambda kv: min(
                (b.re_label, b.mission_sig, b.filter_sig, str(b.folder)) for b in kv[1]
            ),
        )
    ]
    filter_idx = (
        filter_sigs.index(current_filter_sig) + 1
        if current_filter_sig in filter_sigs
        else len(filter_sigs) + 1
    )

    return re_idx, mission_idx, filter_idx


def _filter_index_map(
    known_batches: List[BatchInfo], re_sig: str, mission_sig: str
) -> Dict[str, int]:
    """返回同一雷诺数+同一工况下各 filter_sig 对应的初筛条件序号 k。"""
    sorted_batches = sorted(
        known_batches, key=lambda b: (b.re_label, b.mission_sig, b.filter_sig, str(b.folder))
    )
    filter_groups: Dict[str, List[BatchInfo]] = {}
    for b in sorted_batches:
        if b.re_sig == re_sig and b.mission_sig == mission_sig:
            filter_groups.setdefault(b.filter_sig, []).append(b)
    filter_sigs = [
        sig for sig, _ in sorted(
            filter_groups.items(),
            key=lambda kv: min(
                (b.re_label, b.mission_sig, b.filter_sig, str(b.folder)) for b in kv[1]
            ),
        )
    ]
    return {sig: idx + 1 for idx, sig in enumerate(filter_sigs)}


def _find_batch_dir(
    base_dir: Path,
    re_sig: str,
    mission_sig: str,
    filter_sig: str,
    batch_no: int = 1,
) -> Optional[Path]:
    """查找已存在的同签名批次目录，用于断点续传（忽略内部 batch_no）。"""
    for b in _scan_batches(base_dir):
        if (
            b.re_sig == re_sig
            and b.mission_sig == mission_sig
            and b.filter_sig == filter_sig
        ):
            return b.folder
    return None


def _get_or_create_batch_dir(
    base_dir: Path,
    re_sig: str,
    re_label: str,
    mission_sig: str,
    mission_idx: int,
    filter_sig: str,
    filter_idx: int,
    batch_no: int,
    design_target_cl_cruise: float = 0.40,
) -> Path:
    """获取同签名批次目录；若不存在则创建新的 Re_label-CL-工况序号/初筛序号/1 目录。

    同一 Re+工况+初筛条件下的所有内部批次合并归档到同一目录。
    """
    existing = _find_batch_dir(base_dir, re_sig, mission_sig, filter_sig)
    if existing:
        return existing
    input_dir = base_dir / f"{re_label}-{design_target_cl_cruise:.4f}-{mission_idx}"
    filter_dir = input_dir / f"{filter_idx}"
    batch_dir = filter_dir / "1"
    batch_dir.mkdir(parents=True, exist_ok=True)
    return batch_dir


def _load_airfoil_cache(
    base_dir: Path,
    re_sig: str,
    mission_sig: str,
    filter_sig: str,
) -> Dict[str, AirfoilCandidate]:
    """从 AIRFOIL_DATA 加载指定 Re+工况+初筛条件下的所有已保存翼型（按翼型名索引）。

    包含成功与失败的记录：有极曲线的直接复用，无数据的避免重复调用 XFOIL。
    """
    cache: Dict[str, AirfoilCandidate] = {}
    if not base_dir.exists():
        return cache
    for b in _scan_batches(base_dir):
        if b.re_sig != re_sig or b.mission_sig != mission_sig or b.filter_sig != filter_sig:
            continue
        for c in _load_batch_candidates(b.folder):
            if c.name not in cache:
                cache[c.name] = c
    return cache


def _archive_batch(
    batch_dir: Path,
    candidates: List[AirfoilCandidate],
    mission: MissionProfile,
    args: argparse.Namespace,
    batch_no: int,
    re_label: str,
    re_idx: int,
    mission_idx: int,
    filter_idx: int,
):
    """将一个批次的翼型数据归档到指定目录；同一 filter 目录下汇总表按翼型名去重追加。"""
    batch_dir.mkdir(parents=True, exist_ok=True)

    for c in candidates:
        if c.filepath.exists():
            shutil.copy(c.filepath, batch_dir / f"{c.name}.dat")

    _write_input_txt(
        batch_dir / "INPUT.txt",
        mission, args, batch_no, len(candidates),
        re_label, re_idx, mission_idx, filter_idx,
    )

    summary_path = batch_dir / "batch_summary.csv"
    existing: Dict[str, Dict] = {}
    if summary_path.exists():
        try:
            existing = {
                row["name"]: dict(row)
                for row in pd.read_csv(summary_path, encoding="utf-8-sig").to_dict("records")
            }
        except Exception:
            pass
    for c in candidates:
        existing[c.name] = {
            "name": c.name,
            "camber": c.camber,
            "thickness": c.thickness,
            "cl_max": c.cl_max,
            "cd_min": c.cd_min,
            "ld_max": c.ld_max,
            "cm_0": c.cm_0,
            "cl_design": c.cl_design,
            "ld_design": c.ld_design,
            "alpha_range": c.alpha_range,
        }
    if existing:
        pd.DataFrame(list(existing.values())).to_csv(
            summary_path, index=False, encoding="utf-8-sig"
        )


def _write_input_txt(
    path: Path,
    mission: MissionProfile,
    args: argparse.Namespace,
    batch_no: int,
    batch_size: int,
    re_label: str,
    re_idx: int,
    mission_idx: int,
    filter_idx: int,
):
    """写入批次设置文档 INPUT.txt。"""
    lines = [
        "翼型筛选批次设置",
        f"生成时间: {datetime.now().isoformat()}",
        f"批次编号: 第 {batch_no} 批",
        f"本批翼型数: {batch_size}",
        f"雷诺数序号 i: {re_idx} ({re_label})",
        f"工况序号 j: {mission_idx}",
        f"初筛条件序号 k: {filter_idx}",
        "",
        "【扫描参数】",
        f"模式: {mission.mode}",
        f"N_cr: {mission.N_cr}",
        f"迎角 α: {mission.alpha_min} ~ {mission.alpha_max} °, 步长 {mission.alpha_step} °",
        f"雷诺数 Re: {mission.re_single if mission.mode in ('A',) else f'{mission.re_min} ~ {mission.re_max}'} "
        f"(步长 {mission.re_step})",
        f"当前 Re 标签: {re_label}",
        "",
        "【工况参数】",
        f"最大起飞重量 MTOW (kg): {mission.mtow_kg}",
        f"机翼面积 Wing Area (m²): {mission.wing_area_m2}",
        f"巡航速度 Cruise Speed (m/s): {mission.cruise_speed_ms}",
        f"失速速度 Stall Speed (m/s): {mission.stall_speed_ms}",
        f"巡航高度 Cruise Altitude (m): {mission.alt_cruise_m}",
        f"起飞高度 Takeoff Altitude (m): {mission.alt_takeoff_m}",
        f"展弦比 AR: {mission.ar}",
        f"梢根比 Taper: {mission.taper}",
        f"巡航雷诺数 Re_cruise: {mission.re_cruise:.2e}",
        f"失速雷诺数 Re_stall: {mission.re_stall:.2e}",
        f"目标巡航 CL: {mission.target_cl_cruise:.4f}",
        f"设计目标巡航 CL: {mission.design_target_cl_cruise:.4f}",
        f"目标失速 CL: {mission.target_cl_stall:.4f}",
        f"MAC (m): {mission.mac:.4f}",
        f"巡航马赫数 Ma: {mission.mach_cruise:.4f}",
        "",
        "【初筛条件】",
        f"最小弯度 Camber Min (%): {mission.camber_min}",
        f"最大弯度 Camber Max (%): {mission.camber_max}",
        f"最小厚度 Thickness Min (%): {mission.thickness_min}",
        f"最大厚度 Thickness Max (%): {mission.thickness_max}",
        f"最大升力系数阈值 CLmax ≥: {mission.cl_max_min}",
        "",
        "【高级选项】",
        f"XFOIL 命令路径: {args.xfoil}",
        f"输出目录 Out Dir: {args.out_dir}",
        f"几何候选上限 Max Geo: {args.max_geo}",
        f"禁用 XFOIL: {args.no_xfoil}",
        f"生成 Fluent 脚本: {args.fluent}",
        f"翼型库主目录 DB Dir: {args.db_dir}",
        f"外部 CSV 二次分析: {args.post_csv or '无'}",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def _ask_continue_batch(batch_no: int, batch_size: int) -> bool:
    """每批计算完成后询问用户是否继续下一批。

    在终端环境使用命令行 input；无终端（如 GUI 启动）时尝试 tkinter 弹窗。
    无法初始化 GUI 时仍回退到命令行 input。
    """
    msg = f"第 {batch_no} 批（{batch_size} 个翼型）已完成。\n是否继续计算下一批？"
    cli_msg = f"第 {batch_no} 批（{batch_size} 个翼型）已完成。是否继续计算下一批？ [y/n]: "

    use_cli = sys.stdin.isatty()
    if not use_cli:
        try:
            import tkinter as tk
            from tkinter import messagebox

            # 若 GUI 已存在主窗口，则复用，避免创建第二个 Tk 实例导致阻塞或崩溃
            root = getattr(tk, "_default_root", None)
            created = False
            if root is None:
                root = tk.Tk()
                root.withdraw()
                created = True
            result = messagebox.askyesno("分批计算暂停", msg, parent=root)
            if created:
                root.destroy()
            return bool(result)
        except Exception:
            use_cli = True

    if use_cli:
        try:
            ans = input(cli_msg)
            return ans.strip().lower() in ("y", "yes", "是")
        except EOFError:
            return False
    return False


# ========================== 主流程 ==========================


def run_pipeline(args: argparse.Namespace):
    """执行翼型筛选的完整流程（CLI 与 GUI 共用）。"""
    mission = build_mission(args)
    print(f"任务工况: Re_cruise={mission.re_cruise:.2e}, Re_stall={mission.re_stall:.2e}")
    print(f"目标 CL_cruise={mission.target_cl_cruise:.3f}, CL_stall={mission.target_cl_stall:.3f}, 设计目标 CL_cruise={mission.design_target_cl_cruise:.3f}")
    print(f"MAC={mission.mac:.4f} m, Ma_cruise={mission.mach_cruise:.4f}")

    db = AirfoilDB(cache_dir=Path(args.db_dir))
    airfoils = db.load_local()
    local_count = db.count_local()

    print(f"翼型库主目录: {db.cache_dir}")
    print(f"本地翼型数量 {local_count}，使用本地文件。")

    if len(airfoils) == 0:
        warnings.warn("本地翼型库为空，将仅生成空结果。")

    xfoil = XfoilCaller(args.xfoil) if not args.no_xfoil else XfoilCaller("")
    airfoil_filter = AirfoilFilter(db, mission, xfoil)
    candidates = airfoil_filter.geometric_filter(airfoils)

    post_csv = Path(args.post_csv) if args.post_csv else None

    # 计算签名
    mission_sig = _mission_signature(mission)
    filter_sig = _filter_signature(mission)
    filter_label = _filter_label(mission)
    all_batches = _scan_batches(AIRFOIL_DATA_DIR)
    known_batches = all_batches

    # 非 XFOIL 模式：沿用旧流程，但输出后缀扩展为三位索引
    if not xfoil.available or post_csv is not None:
        default_re = _re_values(mission)[0]
        re_sig = _re_signature(default_re)
        re_label = _re_label(default_re)
        re_idx, mission_idx, filter_idx = _assign_indices(
            known_batches, re_sig, mission_sig, filter_sig
        )
        suffix = f"{re_label}-{mission.design_target_cl_cruise:.4f}-{mission_idx}-{filter_idx}"
        out_dir = (
            Path(args.out_dir)
            / f"{re_label}-{mission.design_target_cl_cruise:.4f}-{mission_idx}"
            / f"{filter_idx}"
        )
        print(
            f"本运行编号: Re {re_label} / 设计目标 CL {mission.design_target_cl_cruise:.4f} / "
            f"工况 {mission_idx} / 初筛条件 {filter_idx}, 输出后缀: {suffix}, 输出目录: {out_dir}"
        )

        if len(candidates) > args.max_geo and post_csv is None:
            print(f"几何候选过多，按厚度居中排序截取前 {args.max_geo} 个。")
            target_t = (mission.thickness_min + mission.thickness_max) / 2.0
            candidates.sort(key=lambda c: abs(c.thickness - target_t))
            candidates = candidates[: args.max_geo]
        airfoil_filter.evaluate_all(candidates, post_csv=post_csv)

        if not xfoil.available and post_csv is None:
            airfoil_filter.export_profili(out_dir)
            if args.fluent:
                airfoil_filter.export_fluent_journal(out_dir)
            print(f"XFOIL 不可用，已生成 Profili 引导: {out_dir / 'profili_batch'}")
        else:
            airfoil_filter.export(out_dir, suffix=suffix)
            if args.fluent:
                airfoil_filter.export_fluent_journal(out_dir)
            print(f"完成！结果输出至: {out_dir}")
        return

    # XFOIL 模式：按 Re 点分块计算 + 按翼型断点续传 + 跨初筛条件合并
    target_t = (mission.thickness_min + mission.thickness_max) / 2.0
    candidates_sorted = sorted(candidates, key=lambda c: abs(c.thickness - target_t))

    re_values = _re_values(mission)
    alpha_list = mission.xfoil_alpha_list()
    print(
        f"模式 {mission.mode}: α={alpha_list[0]:.1f}~{alpha_list[-1]:.1f}° "
        f"步长{(alpha_list[-1]-alpha_list[0])/max(1,len(alpha_list)-1):.2f}°, "
        f"共 {len(re_values)} 个 Re 点"
    )

    user_aborted = False
    for re_value in re_values:
        re_sig = _re_signature(re_value)
        re_label = _re_label(re_value)
        re_idx, mission_idx, filter_idx = _assign_indices(
            known_batches, re_sig, mission_sig, filter_sig
        )
        suffix = f"{re_label}-{mission.design_target_cl_cruise:.4f}-{mission_idx}-{filter_idx}"
        out_dir = (
            Path(args.out_dir)
            / f"{re_label}-{mission.design_target_cl_cruise:.4f}-{mission_idx}"
            / f"{filter_idx}"
        )
        print(
            f"\n*** Re 点 {re_idx}/{len(re_values)}: {re_label} "
            f"(设计目标 CL {mission.design_target_cl_cruise:.4f} / 工况 {mission_idx} / 初筛条件 {filter_idx})，"
            f"输出后缀: {suffix}, 输出目录: {out_dir} ***"
        )

        # 快速扫描 AIRFOIL_DATA，建立同 Re+同工况+同初筛条件的翼型缓存
        print("扫描 AIRFOIL_DATA 缓存...")
        airfoil_cache = _load_airfoil_cache(
            AIRFOIL_DATA_DIR, re_sig, mission_sig, filter_sig
        )
        for c in airfoil_cache.values():
            AirfoilFilter.compute_metrics(c, mission.design_target_cl_cruise)
        print(f"缓存命中: {len(airfoil_cache)} 个翼型")

        all_evaluated_re: List[AirfoilCandidate] = []
        failed_candidates: List[AirfoilCandidate] = []
        failed_names: set = set()
        failed_dir = out_dir / "FAILED"

        batch_count = math.ceil(len(candidates_sorted) / args.max_geo)
        for batch_no, start in enumerate(range(0, len(candidates_sorted), args.max_geo), 1):
            batch = candidates_sorted[start:start + args.max_geo]
            missing = [c for c in batch if c.name not in airfoil_cache]

            if missing:
                print(
                    f"\n===== Re {re_label} | 第 {batch_no}/{batch_count} 批计算 "
                    f"({len(batch)} 个翼型，其中 {len(missing)} 个需调用 XFOIL) ====="
                )
                computed = xfoil.run_batch_at_re(missing, mission, re_value, max_workers=_default_workers())
                for c in computed:
                    AirfoilFilter.compute_metrics(c, mission.design_target_cl_cruise)
                    airfoil_cache[c.name] = c
                    if not c.polars and c.name not in failed_names:
                        failed_candidates.append(c)
                        failed_names.add(c.name)
            else:
                print(
                    f"\n===== Re {re_label} | 第 {batch_no}/{batch_count} 批 "
                    f"({len(batch)} 个翼型) 全部来自缓存 ====="
                )

            evaluated = [airfoil_cache[c.name] for c in batch]
            all_evaluated_re.extend(evaluated)

            # 分批暂停询问前置：先让用户决定是否继续，再进行归档；最后一批不询问
            if not args.no_batch_pause and batch_no < batch_count:
                if not _ask_continue_batch(batch_no, len(evaluated)):
                    print("用户中止分批计算。")
                    user_aborted = True
                    # 仍归档/保存已完成的当前批次，并复制失败翼型
                    abort_batch_dir = _get_or_create_batch_dir(
                        AIRFOIL_DATA_DIR, re_sig, re_label, mission_sig, mission_idx,
                        filter_sig, filter_idx, batch_no,
                        mission.design_target_cl_cruise,
                    )
                    _archive_batch(
                        abort_batch_dir, evaluated, mission, args, batch_no,
                        re_label, re_idx, mission_idx, filter_idx,
                    )
                    _save_batch_state(
                        abort_batch_dir, evaluated, mission, args, batch_no,
                        re_sig, re_label, re_idx, mission_idx, filter_idx,
                    )
                    if failed_candidates:
                        AirfoilFilter._copy_candidates_to_dir(failed_candidates, failed_dir)
                        print(f"运行失败翼型: {len(failed_candidates)} 个，已复制到: {failed_dir}")
                    break

            # 归档并保存完整状态到对应批次目录
            batch_dir = _get_or_create_batch_dir(
                AIRFOIL_DATA_DIR, re_sig, re_label, mission_sig, mission_idx,
                filter_sig, filter_idx, batch_no,
                mission.design_target_cl_cruise,
            )
            _archive_batch(
                batch_dir, evaluated, mission, args, batch_no,
                re_label, re_idx, mission_idx, filter_idx,
            )
            _save_batch_state(
                batch_dir, evaluated, mission, args, batch_no,
                re_sig, re_label, re_idx, mission_idx, filter_idx,
            )

        # Re 点计算结束后，统一复制本 Re 点下运行失败的翼型到 FAILED
        if failed_candidates:
            AirfoilFilter._copy_candidates_to_dir(failed_candidates, failed_dir)
            print(f"运行失败翼型: {len(failed_candidates)} 个，已复制到: {failed_dir}")

        candidates_re = airfoil_filter.aero_filter(all_evaluated_re)
        airfoil_filter.candidates = [c for c in candidates_re if c.polars]
        airfoil_filter._sort_by_score_total()

        # 合并同 Re + 同工况不同初筛条件的历史结果
        merged: Dict[str, AirfoilCandidate] = {
            c.name: c for c in airfoil_filter.candidates
        }
        source_filters: Dict[str, str] = {}
        for c in airfoil_filter.candidates:
            source_filters[c.name] = (
                f"Re{re_label}-工况{mission_idx}-初筛{filter_idx} ({filter_label})"
            )

        filter_index_map = _filter_index_map(known_batches, re_sig, mission_sig)
        for b in all_batches:
            if (
                b.re_sig != re_sig
                or b.mission_sig != mission_sig
                or b.filter_sig == filter_sig
            ):
                continue
            if not b.folder.exists():
                continue
            historical = _load_batch_candidates(b.folder)
            if not historical:
                continue
            hist_k = filter_index_map.get(b.filter_sig, "?")
            hist_label = b.filter_label or f"初筛{hist_k}"
            for c in historical:
                if c.name not in merged:
                    AirfoilFilter.compute_metrics(c, mission.design_target_cl_cruise)
                    if not c.polars:
                        continue
                    merged[c.name] = c
                    source_filters[c.name] = (
                        f"Re{re_label}-工况{mission_idx}-初筛{hist_k} ({hist_label})"
                    )

        if len(merged) > len(airfoil_filter.candidates):
            print(
                f"合并同 Re 同工况不同初筛条件结果: "
                f"本批次 {len(airfoil_filter.candidates)} 个，历史补充 "
                f"{len(merged) - len(airfoil_filter.candidates)} 个，"
                f"合计 {len(merged)} 个"
            )
            airfoil_filter.candidates = list(merged.values())
            airfoil_filter._sort_by_score_total()
            airfoil_filter.source_filters = source_filters

        airfoil_filter.export(out_dir, suffix=suffix, source_filters=source_filters)
        if args.fluent:
            airfoil_filter.export_fluent_journal(out_dir)
        print(f"Re {re_label} 完成！结果输出至: {out_dir}")

        if user_aborted:
            break

    print(f"全部 Re 点计算完成！结果输出至: {out_dir}")


def launch_gui() -> Optional[argparse.Namespace]:
    """使用 tkinter 弹出参数输入窗口，返回构造好的 argparse.Namespace。"""
    try:
        import tkinter as tk
        from tkinter import messagebox, ttk
    except ImportError as e:
        warnings.warn(f"无法导入 tkinter，将回退到命令行模式: {e}")
        return parse_args()

    root = tk.Tk()
    root.title("AIRFOIL FILTER")
    root.geometry("520x750")
    root.minsize(480, 400)
    root.resizable(True, True)

    # 默认值
    defaults = {
        "mtow": "85.0",
        "wing_area": "8.5",
        "cruise_speed": "45.0",
        "stall_speed": "28.0",
        "alt_cruise": "800.0",
        "alt_takeoff": "0.0",
        "ar": "7.5",
        "taper": "0.45",
        "camber_min": "0.0",
        "camber_max": "8.0",
        "thickness_min": "10.0",
        "thickness_max": "20.0",
        "cl_max_min": "1.0",
        "N_cr": "9",
        "alpha_min": "-4.0",
        "alpha_max": "16.0",
        "alpha_step": "0.5",
        "re": "1000000",
        "re_min": "1000000",
        "re_max": "1500000",
        "re_step": "10000",
        "design_target_cl_cruise": "0.40",
        "xfoil": default_xfoil_cmd(),
        "out_dir": str(DEFAULT_OUT_DIR),
        "max_geo": "500",
        "no_batch_pause": "False",
    }

    entries: dict = {}
    rows: dict = {}
    booleans: dict = {}
    labels: dict = {}
    target_cl_var = tk.StringVar(value="自动计算")
    mode_var = tk.StringVar(value="A")

    def add_section(parent, title):
        frame = ttk.LabelFrame(parent, text=title, padding=8)
        frame.pack(fill=tk.X, padx=10, pady=5)
        return frame

    def add_row(parent, label_text, key, default="", width=12):
        row = ttk.Frame(parent, padding=(0, 0, 5, 0))
        row.pack(fill=tk.X, pady=2)
        lbl = ttk.Label(row, text=label_text, width=24, anchor="e")
        lbl.pack(side=tk.LEFT, padx=(5, 0))
        ent = ttk.Entry(row, width=width)
        ent.insert(0, default)
        ent.pack(side=tk.LEFT, padx=(1, 1))
        entries[key] = ent
        rows[key] = row
        labels[key] = lbl
        return ent

    def add_triple_row(parent, label_text, keys, defaults_list, widths=(8, 8, 8)):
        row = ttk.Frame(parent, padding=(0, 0, 5, 0))
        row.pack(fill=tk.X, pady=2)
        ttk.Label(row, text=label_text, width=24, anchor="e").pack(side=tk.LEFT, padx=(5, 0))
        for k, d, w in zip(keys, defaults_list, widths):
            ent = ttk.Entry(row, width=w)
            ent.insert(0, d)
            ent.pack(side=tk.LEFT, padx=(1, 1))
            entries[k] = ent
            rows[k] = row
        return row

    # ===== 带滚动条的外层容器 =====
    outer_container = ttk.Frame(root)
    outer_container.pack(fill=tk.BOTH, expand=True)

    canvas = tk.Canvas(outer_container, highlightthickness=0)
    scrollbar = ttk.Scrollbar(
        outer_container, orient="vertical", command=canvas.yview
    )
    scrollable_frame = ttk.Frame(canvas)

    scrollable_frame.bind(
        "<Configure>",
        lambda e: canvas.configure(scrollregion=canvas.bbox("all")),
    )
    canvas.configure(yscrollcommand=scrollbar.set)

    canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
    scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

    # 鼠标滚轮ON
    def _on_mousewheel(event):
        canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")

    canvas.bind_all("<MouseWheel>", _on_mousewheel)

    scrollable_frame_window = canvas.create_window(
        (0, 0), window=scrollable_frame, anchor="nw", width=canvas.winfo_width()
    )

    # 画布尺寸变化时，同步内部框架宽度
    def _on_canvas_configure(event):
        canvas.itemconfig(scrollable_frame_window, width=event.width)

    canvas.bind("<Configure>", _on_canvas_configure)

    container = scrollable_frame

    # ===== 波点装饰 =====
    dots_canvas = tk.Canvas(
        container, highlightthickness=0, bg=root.cget("bg"), height=64
    )
    dots_canvas.pack(fill=tk.X, pady=(0, 5))

    def _draw_polka_dots(event=None):
        dots_canvas.delete("dot")
        canvas_width = max(1, dots_canvas.winfo_width())
        r0 = 4
        d = -0.8
        gap = 4
        hoz_0 = 16
        gap_0 = -4
        n_rows = 6

        # 第一行圆心纵坐标：gap_0 为负时圆点顶部超出画布
        y = gap_0
        for i in range(n_rows):
            r = max(1, r0 + i * d)
            cy = y + r
            # 第 i 行基准横向偏移：每行相对上一行偏移 hoz_0/2
            base_x = r0 + i * (hoz_0 / 2)
            # 计算覆盖画布宽度所需的最小/最大列号，允许左右边缘被裁切
            j_min = int(math.floor((-r - base_x) / hoz_0)) + 1
            j_max = int(math.ceil((canvas_width + r - base_x) / hoz_0)) - 1
            for j in range(j_min, j_max + 1):
                x = base_x + j * hoz_0
                dots_canvas.create_oval(
                    x - r, cy - r, x + r, cy + r,
                    fill="#001AFF", outline="", tags="dot"
                )
            y += 2 * r + gap
        dots_canvas.config(height=y - gap)

    dots_canvas.update_idletasks()
    _draw_polka_dots()
    dots_canvas.bind("<Configure>", lambda e: _draw_polka_dots())

    # ===== 模式切换 =====
    mode_frame = ttk.Frame(container)
    mode_frame.pack(fill=tk.X, pady=(5, 0))
    ttk.Label(mode_frame, text="模式:").pack(side=tk.LEFT, padx=5)
    for m, tip in [("S", "S"), ("A", "A"), ("M", "M")]:
        ttk.Radiobutton(
            mode_frame, text=tip, variable=mode_var, value=m,
            command=lambda _m=m: update_mode(_m)
        ).pack(side=tk.LEFT, padx=5)

    # ===== 扫描参数 =====
    sec_scan = add_section(container, "扫描参数")
    add_triple_row(sec_scan, "迎角 α 范围 (°)", ["alpha_min", "alpha_max", "alpha_step"],
                   [defaults["alpha_min"], defaults["alpha_max"], defaults["alpha_step"]])
    add_row(sec_scan, "临界放大因子 Ncrit", "N_cr", defaults["N_cr"], width=12)
    add_row(sec_scan, "雷诺数 Re", "re", defaults["re"], width=14)
    add_triple_row(sec_scan, "雷诺数 Re 范围", ["re_min", "re_max", "re_step"],
                   [defaults["re_min"], defaults["re_max"], defaults["re_step"]], widths=(10, 10, 10))

    # ===== 工况参数 =====
    sec1 = add_section(container, "工况参数")
    add_row(sec1, "最大起飞重量 MTOW (kg)", "mtow", defaults["mtow"])
    add_row(sec1, "机翼面积 Wing Area (m²)", "wing_area", defaults["wing_area"])
    add_row(sec1, "巡航速度 Cruise Speed (m/s)", "cruise_speed", defaults["cruise_speed"])
    add_row(sec1, "失速速度 Stall Speed (m/s)", "stall_speed", defaults["stall_speed"])
    add_row(sec1, "巡航高度 Cruise Altitude (m)", "alt_cruise", defaults["alt_cruise"])
    add_row(sec1, "起飞高度 Takeoff Altitude (m)", "alt_takeoff", defaults["alt_takeoff"])
    add_row(sec1, "展弦比 AR", "ar", defaults["ar"])
    add_row(sec1, "梢根比 Taper", "taper", defaults["taper"])

    # ===== 目标参数 =====
    sec2 = add_section(container, "目标参数")
    tgt_row = ttk.Frame(sec2)
    tgt_row.pack(fill=tk.X, pady=2)
    ttk.Label(tgt_row, text="（建议）目标巡航 CL", width=24, anchor="e").pack(side=tk.LEFT, padx=1)
    ttk.Label(tgt_row, textvariable=target_cl_var, width=12, relief="sunken", anchor="center").pack(side=tk.LEFT, padx=4)

    add_row(sec2, "（设计）目标巡航 CL'", "design_target_cl_cruise", defaults["design_target_cl_cruise"], width=12)

    def update_target_cl(*_):
        try:
            m = MissionProfile(
                mtow_kg=float(entries["mtow"].get() or defaults["mtow"]),
                wing_area_m2=float(entries["wing_area"].get() or defaults["wing_area"]),
                cruise_speed_ms=float(entries["cruise_speed"].get() or defaults["cruise_speed"]),
                stall_speed_ms=float(entries["stall_speed"].get() or defaults["stall_speed"]),
                alt_cruise_m=float(entries["alt_cruise"].get() or defaults["alt_cruise"]),
                alt_takeoff_m=float(entries["alt_takeoff"].get() or defaults["alt_takeoff"]),
                ar=float(entries["ar"].get() or defaults["ar"]),
                taper=float(entries["taper"].get() or defaults["taper"]),
                camber_min=0.0,
                camber_max=5.0,
                thickness_min=12.0,
                thickness_max=20.0,
            )
            target_cl_var.set(f"{m.target_cl_cruise:.4f}")
        except Exception:
            target_cl_var.set("自动计算")

    for k in ["mtow", "wing_area", "cruise_speed", "stall_speed", "alt_cruise", "alt_takeoff"]:
        entries[k].bind("<KeyRelease>", update_target_cl)
        entries[k].bind("<FocusOut>", update_target_cl)

    # ===== 初筛条件 =====
    sec3 = add_section(container, "初筛条件")
    add_row(sec3, "最小弯度 Camber Min (%)", "camber_min", defaults["camber_min"])
    add_row(sec3, "最大弯度 Camber Max (%)", "camber_max", defaults["camber_max"])
    add_row(sec3, "最小厚度 Thickness Min (%)", "thickness_min", defaults["thickness_min"])
    add_row(sec3, "最大厚度 Thickness Max (%)", "thickness_max", defaults["thickness_max"])
    add_row(sec3, "最大升力系数阈值 CLmax ≥", "cl_max_min", defaults["cl_max_min"])

    # ===== 高级选项 =====
    sec4 = add_section(container, "高级选项")
    add_row(sec4, "XFOIL 命令路径", "xfoil", defaults["xfoil"], width=28)
    add_row(sec4, "输出目录 Out Dir", "out_dir", defaults["out_dir"], width=28)
    add_row(sec4, "几何候选上限 Max Geo", "max_geo", defaults["max_geo"])

    cb_frame = ttk.Frame(sec4)
    cb_frame.pack(fill=tk.X, pady=4)
    for key, text in [
        ("no_xfoil", "禁用 XFOIL"),
        ("no_batch_pause", "批量计算间不暂停"),
        ("fluent", "生成 Fluent 脚本"),
    ]:
        var = tk.BooleanVar(value=False)
        ttk.Checkbutton(cb_frame, text=text, variable=var).pack(side=tk.LEFT, padx=5)
        booleans[key] = var

    def set_state(key, state):
        if key in entries:
            entries[key].configure(state=state)

    def update_mode(mode=None):
        if mode is None:
            mode = mode_var.get()
        else:
            mode_var.set(mode)

        # 先全部显示，后续按模式隐藏/禁用
        for k in ["alpha_min", "alpha_max", "alpha_step", "N_cr", "re", "re_min", "re_max", "re_step"]:
            rows[k].pack(fill=tk.X, pady=2)
            set_state(k, "normal")

        if mode == "S":
            for k in ["alpha_min", "alpha_max", "alpha_step"]:
                entries[k].delete(0, tk.END)
                entries[k].insert(0, {"alpha_min": "-4.0", "alpha_max": "16.0", "alpha_step": "0.5"}[k])
                set_state(k, "disabled")
            rows["re"].pack_forget()
            for k in ["re_min", "re_max", "re_step", "N_cr"]:
                set_state(k, "normal")

        elif mode == "A":
            rows["re_min"].pack_forget()
            rows["re_max"].pack_forget()
            rows["re_step"].pack_forget()
            for k in ["alpha_min", "alpha_max", "alpha_step", "re", "N_cr"]:
                set_state(k, "normal")

        elif mode == "M":
            rows["re"].pack_forget()
            for k in ["alpha_min", "alpha_max", "alpha_step", "re_min", "re_max", "re_step", "N_cr"]:
                set_state(k, "normal")

        # 窗口已支持滚动和缩放，无需动态调整高度
        pass

    result: list = [None]

    def on_submit():
        try:
            values = {}
            numeric_keys = [
                "mtow", "wing_area", "cruise_speed", "stall_speed",
                "alt_cruise", "alt_takeoff", "ar", "taper",
                "camber_min", "camber_max", "thickness_min", "thickness_max",
                "cl_max_min", "design_target_cl_cruise",
            ]
            for k in numeric_keys:
                v = entries[k].get().strip()
                if not v:
                    raise ValueError(f"字段不能为空: {k}")
                values[k] = float(v)
                if "speed" in k and values[k] <= 0:
                    raise ValueError(f"速度必须大于 0: {k}")

            max_geo = int(entries["max_geo"].get().strip())
            if max_geo <= 0:
                raise ValueError("几何候选上限必须大于 0")

            mode = mode_var.get()
            N_cr = float(entries["N_cr"].get().strip()) if rows["N_cr"].winfo_manager() else 9.0
            alpha_min = float(entries["alpha_min"].get().strip()) if rows["alpha_min"].winfo_manager() else -4.0
            alpha_max = float(entries["alpha_max"].get().strip()) if rows["alpha_max"].winfo_manager() else 16.0
            alpha_step = float(entries["alpha_step"].get().strip()) if rows["alpha_step"].winfo_manager() else 0.5
            re_single = float(entries["re"].get().strip()) if rows["re"].winfo_manager() else 1_000_000.0
            re_min = float(entries["re_min"].get().strip()) if rows["re_min"].winfo_manager() else 1_000_000.0
            re_max = float(entries["re_max"].get().strip()) if rows["re_max"].winfo_manager() else 1_500_000.0
            re_step = float(entries["re_step"].get().strip()) if rows["re_step"].winfo_manager() else 10_000.0

            ns = argparse.Namespace(
                mtow=values["mtow"],
                wing_area=values["wing_area"],
                cruise_speed=values["cruise_speed"],
                stall_speed=values["stall_speed"],
                alt_cruise=values["alt_cruise"],
                alt_takeoff=values["alt_takeoff"],
                ar=values["ar"],
                taper=values["taper"],
                camber_min=values["camber_min"],
                camber_max=values["camber_max"],
                thickness_min=values["thickness_min"],
                thickness_max=values["thickness_max"],
                cl_max_min=values["cl_max_min"],
                mode=mode,
                N_cr=N_cr,
                alpha_min=alpha_min,
                alpha_max=alpha_max,
                alpha_step=alpha_step,
                re=re_single,
                re_min=re_min,
                re_max=re_max,
                re_step=re_step,
                design_target_cl_cruise=values["design_target_cl_cruise"],
                db_dir=defaults["db_dir"] if "db_dir" in defaults else str(DEFAULT_DB_DIR),
                out_dir=entries["out_dir"].get().strip(),
                xfoil=entries["xfoil"].get().strip(),
                no_xfoil=booleans["no_xfoil"].get(),
                post_csv=None,
                max_geo=max_geo,
                fluent=booleans["fluent"].get(),
                no_batch_pause=booleans["no_batch_pause"].get(),
            )
            result[0] = ns
            try:
                canvas.unbind_all("<MouseWheel>")
            except Exception:
                pass
            root.destroy()
        except ValueError as e:
            messagebox.showerror("输入错误", str(e))

    def on_cancel():
        try:
            canvas.unbind_all("<MouseWheel>")
        except Exception:
            pass
        root.destroy()
        sys.exit(0)

    btn_frame = ttk.Frame(root)
    btn_frame.pack(fill=tk.X, padx=10, pady=10)
    ttk.Button(btn_frame, text="开始筛选", command=on_submit).pack(side=tk.RIGHT, padx=5)
    ttk.Button(btn_frame, text="取消", command=on_cancel).pack(side=tk.RIGHT, padx=5)

    update_mode("A")
    update_target_cl()

    # 窗口居中（以任务栏上方的工作区为参考）
    root.update_idletasks()
    win_width = root.winfo_width()
    win_height = root.winfo_height()

    def _get_work_area():
        """返回屏幕工作区 (left, top, right, bottom)，排除任务栏。"""
        try:
            import ctypes
            from ctypes import wintypes

            rect = wintypes.RECT()
            SPI_GETWORKAREA = 0x0030
            ctypes.windll.user32.SystemParametersInfoW(
                SPI_GETWORKAREA, 0, ctypes.byref(rect), 0
            )
            return rect.left, rect.top, rect.right, rect.bottom
        except Exception:
            # 降级：使用全屏高度，底部留出任务栏估算空间
            sw = root.winfo_screenwidth()
            sh = root.winfo_screenheight()
            return 0, 0, sw, int(sh * 0.92)

    work_left, work_top, work_right, work_bottom = _get_work_area()
    work_width = work_right - work_left
    work_height = work_bottom - work_top
    x = work_left + max(0, (work_width - win_width) // 2)
    y = work_top + max(0, (work_height - win_height) // 2)
    root.geometry(f"{win_width}x{win_height}+{x}+{y}")

    root.protocol("WM_DELETE_WINDOW", on_cancel)
    root.mainloop()
    return result[0]


def build_mission(args: argparse.Namespace) -> MissionProfile:
    """根据命令行参数构建任务剖面。"""
    mode = getattr(args, "mode", "A")
    N_cr = float(getattr(args, "N_cr", 9.0))
    alpha_min = getattr(args, "alpha_min", -4.0)
    alpha_max = getattr(args, "alpha_max", 16.0)
    alpha_step = getattr(args, "alpha_step", 0.5)
    re_single = getattr(args, "re", 1_000_000.0)
    re_min = getattr(args, "re_min", 1_000_000.0)
    re_max = getattr(args, "re_max", 1_500_000.0)
    re_step = getattr(args, "re_step", 10_000.0)
    design_target_cl_cruise = getattr(args, "design_target_cl_cruise", 0.40)

    return MissionProfile(
        mtow_kg=args.mtow,
        wing_area_m2=args.wing_area,
        cruise_speed_ms=args.cruise_speed,
        stall_speed_ms=args.stall_speed,
        alt_cruise_m=args.alt_cruise,
        alt_takeoff_m=args.alt_takeoff,
        ar=args.ar,
        taper=args.taper,
        camber_min=args.camber_min,
        camber_max=args.camber_max,
        thickness_min=args.thickness_min,
        thickness_max=args.thickness_max,
        cl_max_min=args.cl_max_min,
        mode=mode,
        N_cr=N_cr,
        alpha_min=alpha_min,
        alpha_max=alpha_max,
        alpha_step=alpha_step,
        re_single=re_single,
        re_min=re_min,
        re_max=re_max,
        re_step=re_step,
        design_target_cl_cruise=design_target_cl_cruise,
    )


def main():
    # 在 Windows 中文终端中，强制 stdout/stderr 使用 UTF-8，避免 GBK 编码错误
    try:
        import io
        sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
        sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8")
    except Exception:
        pass

    # 无命令行参数时弹出交互窗口
    if len(sys.argv) <= 1:
        args = launch_gui()
        if args is None:
            return
    else:
        args = parse_args()

    run_pipeline(args)


# Python API 入口
def filter_airfoils(
    mission: MissionProfile,
    db_dir: Optional[Path] = None,
    out_dir: Optional[Path] = None,
    xfoil_cmd: str = default_xfoil_cmd(),
    max_geo: int = 500,
    post_csv: Optional[Path] = None,
) -> AirfoilFilter:
    """Python API：给定任务剖面，执行完整筛选流程并返回 airfoil_filter。"""
    db = AirfoilDB(cache_dir=db_dir)
    airfoils = db.load_local()

    xfoil = XfoilCaller(xfoil_cmd)
    airfoil_filter = AirfoilFilter(db, mission, xfoil)
    candidates = airfoil_filter.geometric_filter(airfoils)
    if len(candidates) > max_geo:
        target_t = (mission.thickness_min + mission.thickness_max) / 2.0
        candidates.sort(key=lambda c: abs(c.thickness - target_t))
        candidates = candidates[:max_geo]

    airfoil_filter.evaluate_all(candidates, post_csv=post_csv)
    if out_dir:
        out_dir = Path(out_dir)
        if not xfoil.available and post_csv is None:
            airfoil_filter.export_profili(out_dir)
        else:
            airfoil_filter.export(out_dir)
    return airfoil_filter


if __name__ == "__main__":
    main()
