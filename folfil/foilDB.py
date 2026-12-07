#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
foilDB
================

在线翼型库爬取与本地翼型库管理

- 查找/创建本地翼型数据库目录
- 从 AirfoilTools / BigFoil 在线爬取翼型坐标文件
- 管理本地缓存与编号更新目录

@Leoxygen
"""

from __future__ import annotations

import json
import os
import re
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def _default_workers() -> int:
    """默认工作线程数：使用物理 CPU 核心数，避免超线程资源争抢。

    优先通过 psutil 获取物理核心数；未安装时按逻辑线程数的一半估算。
    """
    try:
        import psutil

        cores = psutil.cpu_count(logical=False)
        if cores:
            return max(1, cores)
    except Exception:
        pass
    # 无 psutil 时，按逻辑线程数的一半估算物理核心
    return max(1, (os.cpu_count() or 1) // 2)


def find_airfoil_database_dir() -> Path:
    """返回工具目录下的本地翼型库目录（airfoil-db/airfoil database）。"""
    return Path(__file__).resolve().parent / "airfoil-db" / "airfoil database"


DEFAULT_DB_DIR = find_airfoil_database_dir()
DEFAULT_UPDATE_BASE_DIR = Path(__file__).resolve().parent / "airfoil-db"

AIRFOILTOOLS_BASE_URL = "http://airfoiltools.com"
AIRFOILTOOLS_INDEX_URL = f"{AIRFOILTOOLS_BASE_URL}/search/airfoils"
AIRFOILTOOLS_DAT_URL = f"{AIRFOILTOOLS_BASE_URL}/airfoil/seligdatfile"

BIGFOIL_BASE_URL = "https://www.bigfoil.com"
BIGFOIL_INDEX_URL = f"{BIGFOIL_BASE_URL}/bigtable2.php"
BIGFOIL_INFO_URL = f"{BIGFOIL_BASE_URL}/D"

# 允许用户把自定义 .dat 文件直接放到缓存目录；程序启动时自动扫描。
CUSTOM_DAT_HINT = "（可将自定义 .dat 文件直接放入本目录）"


class AirfoilDB:
    r"""管理 AirfoilTools / BigFoil 在线翼型库本地缓存与下载，同时支持用户自定义翼型。

    维护规则：
    - 主缓存目录 "airfoil database" 位于工具目录的 airfoil-db/ 下。
    - 在线爬取到的新翼型（主缓存目录及已有编号目录中均不存在的）存入
      "airfoil database n"（n 从 1 开始，每次爬取使用下一个编号）。
    - 用户亦可把自定义 .dat 文件直接放入主缓存目录，由 load_local() 统一加载。
    """

    def __init__(
        self,
        cache_dir: Optional[Path] = None,
        update_base_dir: Optional[Path] = None,
    ):
        self.cache_dir = Path(cache_dir) if cache_dir else find_airfoil_database_dir()
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.update_base_dir = (
            Path(update_base_dir) if update_base_dir else DEFAULT_UPDATE_BASE_DIR
        )
        self.update_base_dir.mkdir(parents=True, exist_ok=True)
        # 本次爬取批次使用的编号目录，懒创建。
        self._update_dir: Optional[Path] = None
        # 写入提示文件，方便用户放置自定义翼型
        hint_file = self.cache_dir / "README.txt"
        if not hint_file.exists():
            hint_file.write_text(
                f"翼型数据库缓存目录。{CUSTOM_DAT_HINT}\n"
                f"AirfoilTools 索引：{AIRFOILTOOLS_INDEX_URL}\n"
                f"BigFoil 索引：{BIGFOIL_INDEX_URL}\n"
                f"在线爬取的新翼型会存入：{self.update_base_dir / (self.cache_dir.name + ' n')}\n",
                encoding="utf-8",
            )
        self._paths: Dict[str, Path] = {}

    def _all_cache_dirs(self) -> List[Path]:
        """返回主缓存目录及所有已存在的编号更新目录。"""
        dirs = [self.cache_dir]
        for n in range(1, 100):  # 最多 99 个编号目录
            d = self.update_base_dir / f"{self.cache_dir.name} {n}"
            if d.exists():
                dirs.append(d)
            else:
                break
        return dirs

    def count_local(self) -> int:
        """统计主缓存目录及所有编号更新目录中的 .dat 翼型文件数量。"""
        return len({p.stem for d in self._all_cache_dirs() for p in d.glob("*.dat")})

    def _find_existing(self, name: str) -> Optional[Path]:
        """在主缓存目录及所有编号更新目录中查找已存在的同名翼型文件。"""
        for d in self._all_cache_dirs():
            p = d / f"{name}.dat"
            if p.exists() and p.stat().st_size > 20:
                return p
        return None

    def _ensure_update_dir(self) -> Path:
        """为本次爬取批次创建下一个编号目录（如 airfoil database 1）。"""
        if self._update_dir is not None:
            return self._update_dir
        n = 1
        while True:
            d = self.update_base_dir / f"{self.cache_dir.name} {n}"
            if not d.exists():
                break
            n += 1
        d.mkdir(parents=True, exist_ok=True)
        self._update_dir = d
        return d

    def fetch_index(self, force: bool = False) -> List[str]:
        """下载或读取 AirfoilTools 翼型索引。"""
        idx_file = self.cache_dir / "airfoiltools_index.json"
        if not force and idx_file.exists():
            try:
                return json.loads(idx_file.read_text(encoding="utf-8"))
            except Exception:
                pass
        try:
            import urllib.request

            with urllib.request.urlopen(AIRFOILTOOLS_INDEX_URL, timeout=20) as resp:
                html = resp.read().decode("utf-8", errors="ignore")
        except Exception as e:
            warnings.warn(f"无法下载 AirfoilTools 索引: {e}")
            if idx_file.exists():
                return json.loads(idx_file.read_text(encoding="utf-8"))
            return []

        names = re.findall(r'href="/airfoil/details\?airfoil=([^"]+)"', html)
        clean = sorted(set(n.strip() for n in names if n.strip()))
        idx_file.write_text(json.dumps(clean, indent=2), encoding="utf-8")
        return clean

    def fetch_index_bigfoil(self, force: bool = False) -> Dict[str, str]:
        """下载或读取 BigFoil 翼型索引，返回 {名称: uuid}。"""
        idx_file = self.cache_dir / "bigfoil_index.json"
        if not force and idx_file.exists():
            try:
                return json.loads(idx_file.read_text(encoding="utf-8"))
            except Exception:
                pass
        try:
            import urllib.request

            with urllib.request.urlopen(BIGFOIL_INDEX_URL, timeout=30) as resp:
                html = resp.read().decode("utf-8", errors="ignore")
        except Exception as e:
            warnings.warn(f"无法下载 BigFoil 索引: {e}")
            if idx_file.exists():
                return json.loads(idx_file.read_text(encoding="utf-8"))
            return {}

        # 解析 bigtable2.php 中的 airfoil 链接
        pairs = re.findall(
            r'<A HREF="/([0-9a-fA-F-]+)_info\.php">([^<]+)</A>', html
        )
        idx: Dict[str, str] = {}
        for uuid, name in pairs:
            name = name.strip()
            if name and uuid:
                idx[name] = uuid
        idx_file.write_text(json.dumps(idx, indent=2), encoding="utf-8")
        return idx

    def fetch_airfoil(self, name: str) -> Optional[Path]:
        """从 AirfoilTools 下载单个翼型坐标文件到缓存。"""
        import urllib.parse

        existing = self._find_existing(name)
        if existing is not None:
            return existing

        dest = self._ensure_update_dir() / f"{name}.dat"
        slug = urllib.parse.quote(name, safe="")
        url = f"{AIRFOILTOOLS_DAT_URL}?airfoil={slug}"
        try:
            import urllib.request

            with urllib.request.urlopen(url, timeout=15) as resp:
                data = resp.read()
            if len(data) >= 20:
                dest.write_bytes(data)
                return dest
            return None
        except Exception:
            return None

    def fetch_airfoil_bigfoil(self, uuid: str, name: str) -> Optional[Path]:
        """尝试从 BigFoil 下载单个翼型坐标文件（Selig-format DAT）。"""
        existing = self._find_existing(name)
        if existing is not None:
            return existing

        dest = self._ensure_update_dir() / f"{name}.dat"
        candidate_urls = [
            f"{BIGFOIL_INFO_URL}/{uuid}",
            f"{BIGFOIL_INFO_URL}/{uuid}.dat",
            f"https://bigfoil.com/D/{uuid}",
            f"https://bigfoil.com/D/{uuid}.dat",
        ]
        try:
            import urllib.request

            for url in candidate_urls:
                try:
                    with urllib.request.urlopen(url, timeout=15) as resp:
                        data = resp.read()
                    text = data.decode("utf-8", errors="ignore")
                    coords = self._extract_bigfoil_coords(text)
                    if coords:
                        dest.write_text(coords, encoding="utf-8")
                        return dest
                except Exception:
                    continue
            return None
        except Exception:
            return None

    @staticmethod
    def _extract_bigfoil_coords(text: str) -> Optional[str]:
        """从 BigFoil 响应中提取类似 Selig DAT 的坐标文本。"""
        lines = text.splitlines()
        coord_lines: List[str] = []
        header: Optional[str] = None
        for line in lines:
            line = line.strip()
            if not line or line.startswith("<"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                try:
                    x = float(parts[0])
                    y = float(parts[1])
                    if 0.0 <= x <= 1.0 and abs(y) <= 1.0:
                        coord_lines.append(f"  {x:.6f}  {y:.6f}")
                except ValueError:
                    if not coord_lines:
                        header = line
        if len(coord_lines) < 10:
            return None
        return (header or "BigFoil airfoil") + "\n" + "\n".join(coord_lines)

    def fetch_all(self, max_workers: int = _default_workers(), progress_every: int = 200) -> Dict[str, Path]:
        """多线程批量下载 AirfoilTools + BigFoil 翼型库，新翼型存入编号更新目录。"""
        self._update_dir = None
        all_results: Dict[str, Path] = {}

        def _download_airfoiltools() -> Dict[str, Path]:
            names = self.fetch_index()
            results: Dict[str, Path] = {}
            if not names:
                return results
            with ThreadPoolExecutor(max_workers=max_workers) as ex:
                futs = {ex.submit(self.fetch_airfoil, n): n for n in names}
                for i, fut in enumerate(as_completed(futs), 1):
                    n = futs[fut]
                    try:
                        p = fut.result()
                        if p:
                            results[n] = p
                    except Exception as e:
                        warnings.warn(f"AirfoilTools 下载 {n} 失败: {e}")
                    if i % progress_every == 0:
                        print(f"  AirfoilTools 已处理 {i}/{len(names)} 个翼型...")
            return results

        def _download_bigfoil() -> Dict[str, Path]:
            idx = self.fetch_index_bigfoil()
            results: Dict[str, Path] = {}
            if not idx:
                return results
            with ThreadPoolExecutor(max_workers=max_workers) as ex:
                futs = {
                    ex.submit(self.fetch_airfoil_bigfoil, uuid, name): name
                    for name, uuid in idx.items()
                }
                for i, fut in enumerate(as_completed(futs), 1):
                    name = futs[fut]
                    try:
                        p = fut.result()
                        if p:
                            results[name] = p
                    except Exception as e:
                        warnings.warn(f"BigFoil 下载 {name} 失败: {e}")
                    if i % progress_every == 0:
                        print(f"  BigFoil 已处理 {i}/{len(idx)} 个翼型...")
            return results

        print("开始从 AirfoilTools 下载...")
        all_results.update(_download_airfoiltools())
        print("开始从 BigFoil 下载...")
        all_results.update(_download_bigfoil())

        self._paths = {**self.load_local(), **all_results}
        return self._paths

    def load_local(self) -> Dict[str, Path]:
        """加载主缓存目录及所有编号更新目录中的 .dat 文件（含用户自定义翼型）。

        若主缓存与更新目录存在同名翼型，主缓存优先。
        """
        all_dirs = self._all_cache_dirs()
        merged: Dict[str, Path] = {}
        for d in all_dirs:
            for p in d.glob("*.dat"):
                if p.stem not in merged:
                    merged[p.stem] = p
        self._paths = merged
        return self._paths

    def fetch_airfoiltools(self, name: str, url_slug: Optional[str] = None) -> Optional[Path]:
        """已弃用：AirfoilTools 已作为默认源，请直接使用 fetch_airfoil()。"""
        return self.fetch_airfoil(url_slug or name)

    def fetch_afnoise(self, name: str) -> Optional[Path]:
        """轻量接口：尝试从 afnoise 站点下载（作为用户自定义补充）。"""
        # afnoise 没有统一 REST 接口，这里仅做占位接口并提示用户手动下载。
        warnings.warn(
            f"afnoise 站点暂不支持自动批量下载，请将 {name} 的 .dat 文件放入 {self.cache_dir}。"
        )
        return None