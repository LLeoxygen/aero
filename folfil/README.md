# folfil — 固定翼翼型智能筛选工具 / Fixed-Wing Airfoil Screening Tool

基于任务剖面（巡航/失速）从本地翼型库做几何初筛，调用 XFOIL 计算极曲线，再按使用场景评分、排序并导出 Excel/CSV/图。XFOIL 不可用时，可生成 Profili 批量分析指引，也支持导入外部 CSV 极曲线做二次分析。
This tool performs geometric pre-screening on a local airfoil library based on the mission profile (cruise/stall), computes polars with XFOIL, scores and ranks candidates for the target scenario, and exports Excel/CSV/plots. When XFOIL is unavailable, it generates a Profili batch-analysis guide; external CSV polars can also be imported for second-pass analysis.

## 环境 / Requirements

- Python 3.9 或更新版本。
  Python 3.9 or later.
- 依赖：`numpy`、`pandas`、`matplotlib`、`openpyxl`、`tqdm`。
  Dependencies: `numpy`, `pandas`, `matplotlib`, `openpyxl`, `tqdm`.
- 可选：XFOIL（`xfoil.exe` / `xfoil`），通过 `XFOIL_DIR` 环境变量或 `--xfoil` 指定。
  Optional: XFOIL (`xfoil.exe` / `xfoil`), specified via the `XFOIL_DIR` environment variable or `--xfoil`.

```bash
pip install numpy pandas matplotlib openpyxl tqdm
```

## 目录结构 / Layout

```text
folfil/
├── folfil.py                 主程序 / main program (CLI + tkinter GUI)
├── foilDB.py                 本地翼型库管理与在线翼型库同步 / local airfoil library and online sync
└── airfoil-db/
    └── airfoil database/     本地翼型坐标文件（*.dat） / local airfoil coordinate files (*.dat)
```

## 快速开始 / Quick Start

```bash
# 无参数运行：打开图形界面 / No arguments: open the GUI
python folfil.py

# 命令行：单雷诺数筛选 / Command line: single-Reynolds-number screening
python folfil.py \
  --mtow 85 --wing-area 8.5 \
  --cruise-speed 45 --stall-speed 28 \
  --ar 7.5 --taper 0.45 \
  --mode A --re 1000000

# 禁用 XFOIL，仅做几何筛选并输出候选清单 / Disable XFOIL: geometric screening only
python folfil.py --mode A --no-xfoil

# 导入 Profili / XFOIL 导出的 CSV 极曲线做二次分析 / Import a CSV polar for second-pass analysis
python folfil.py --mode A --post-csv polar.csv
```

## 主要参数 / Main Options

| 参数 / Option | 含义 / Meaning | 默认值 / Default |
| --- | --- | --- |
| `--mtow` | 最大起飞重量，kg / maximum takeoff weight, kg | 85 |
| `--wing-area` | 机翼参考面积，m² / wing reference area, m² | 8.5 |
| `--cruise-speed` | 巡航速度，m/s / cruise speed, m/s | 45 |
| `--stall-speed` | 失速速度，m/s / stall speed, m/s | 28 |
| `--alt-cruise` | 巡航高度，m / cruise altitude, m | 800 |
| `--ar` / `--taper` | 展弦比 / 梢根比；aspect ratio / taper ratio | 7.5 / 0.45 |
| `--camber-min/max` | 翼型弯度范围，% 弦长 / camber range, % chord | 0 / 8 |
| `--thickness-min/max` | 翼型厚度范围，% 弦长 / thickness range, % chord | 10 / 20 |
| `--cl-max-min` | 最大升力系数下限，0 表示不过滤 / minimum CLmax; 0 disables the filter | 1.0 |
| `--mode` | `A` 单点 Re；`S` 固定迎角范围扫描 Re；`M` 自定义迎角扫描 Re / `A` single Re; `S` fixed alpha range with Re sweep; `M` custom alpha with Re sweep | A |
| `--re` | A 模式雷诺数 / Reynolds number in mode A | 1000000 |
| `--re-min/max/step` | S/M 模式雷诺数范围与步长 / Re range and step in modes S/M | 1e6 / 1.5e6 / 1e4 |
| `--alpha-min/max/step` | 迎角范围与步长，° / angle-of-attack range and step, deg | -4 / 16 / 0.5 |
| `--N-cr` | e^n 转捩准则临界放大因子 / critical amplification factor for the e^n transition criterion | 9.0 |
| `--db-dir` | 翼型库目录 / airfoil library directory | `airfoil-db/airfoil database` |
| `--out-dir` | 结果输出目录 / output directory | `airfoil_results` |
| `--xfoil` | XFOIL 可执行文件路径 / XFOIL executable path | `XFOIL_DIR` if set, otherwise `xfoil` |
| `--no-xfoil` | 禁用 XFOIL，仅几何筛选 / disable XFOIL and run geometric screening only | off |
| `--max-geo` | 进入气动评估前的候选上限 / candidate limit before aerodynamic evaluation | 500 |
| `--fluent` | 同时生成 Fluent 批处理脚本模板 / also generate Fluent batch-script templates | off |

完整参数以 `python folfil.py --help` 为准。
See `python folfil.py --help` for the complete option list.

## 输出 / Outputs

运行后输出目录默认包含：
The output directory contains:

- `RANKING.xlsx`：长航时巡航与多任务通用两套评分表、极曲线对比图。
  `RANKING.xlsx`: ranking sheets for long-endurance cruise and general multi-role use, plus polar comparison charts.
- `RANKING-cruise.csv`、`RANKING-general.csv`：排名长表。
  `RANKING-cruise.csv` and `RANKING-general.csv`: long-format ranking tables.
- `polar_comparison.png`：极曲线对比图。
  `polar_comparison.png`: polar comparison chart.
- `airfoil candidates/`：排名靠前的翼型 `.dat` 文件副本。
  `airfoil candidates/`: copies of the top-ranked airfoil `.dat` files.

筛选批次会归档到 `airfoil-db/AIRFOIL_DATA/`，用于断点续传：相同 Re、工况和初筛条件再次运行时，已完成的部分会直接复用。
Screening batches are archived under `airfoil-db/AIRFOIL_DATA/` for resumable runs: when the same Re, mission and pre-screening conditions are used again, completed work is reused directly.

## 无 XFOIL 时 / Without XFOIL

程序会把候选翼型复制到输出目录，并生成 `profili analysis.txt`，按清单在 Profili 中批量计算极曲线；导出 CSV 后可用 `--post-csv` 继续评分。
The program copies candidate airfoils to the output directory and generates `profili analysis.txt`. Compute their polars in Profili following this list, export a CSV, and continue scoring with `--post-csv`.

## 说明 / Notes

- 翼型库为公开翼型坐标文件的本地集合，可自行增删；也可将自定义 `.dat` 直接放入 `airfoil-db/airfoil database/`。
  The airfoil library is a local collection of public airfoil coordinate files and can be extended or trimmed. Custom `.dat` files can be placed directly in `airfoil-db/airfoil database/`.
- `foilDB.py` 提供 AirfoilTools / BigFoil 在线索引与下载接口，供需要更新翼型库时调用。
  `foilDB.py` provides online index and download interfaces for AirfoilTools / BigFoil when the library needs updating.
- 默认任务参数仅为示例，使用前请按实际方案修改。
  The default mission parameters are examples only; adjust them to the actual design before use.
