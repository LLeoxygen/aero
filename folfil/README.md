# folfil — 固定翼翼型智能筛选工具

基于任务剖面（巡航/失速）从本地翼型库做几何初筛，调用 XFOIL 计算极曲线，
再按使用场景评分、排序并导出 Excel/CSV/图。XFOIL 不可用时，可生成 Profili
批量分析指引，也支持导入外部 CSV 极曲线做二次分析。

## 环境

- Python 3.9 或更新版本
- 依赖：`numpy`、`pandas`、`matplotlib`、`openpyxl`、`tqdm`
- 可选：XFOIL（`xfoil.exe` / `xfoil`），通过 `XFOIL_DIR` 环境变量或 `--xfoil` 指定

```bash
pip install numpy pandas matplotlib openpyxl tqdm
```

## 目录结构

```text
folfil/
├── folfil.py                 主程序（命令行 + tkinter 图形界面）
├── foilDB.py                 本地翼型库管理与在线翼型库同步
└── airfoil-db/
    └── airfoil database/     本地翼型坐标文件（*.dat）
```

## 快速开始

```bash
# 无参数运行：打开图形界面
python folfil.py

# 命令行：单雷诺数筛选
python folfil.py \
  --mtow 85 --wing-area 8.5 \
  --cruise-speed 45 --stall-speed 28 \
  --ar 7.5 --taper 0.45 \
  --mode A --re 1000000

# 禁用 XFOIL，仅做几何筛选并输出候选清单
python folfil.py --mode A --no-xfoil

# 导入 Profili / XFOIL 导出的 CSV 极曲线做二次分析
python folfil.py --mode A --post-csv polar.csv
```

## 主要参数

| 参数 | 含义 | 默认值 |
| --- | --- | --- |
| `--mtow` | 最大起飞重量，kg | 85 |
| `--wing-area` | 机翼参考面积，m² | 8.5 |
| `--cruise-speed` | 巡航速度，m/s | 45 |
| `--stall-speed` | 失速速度，m/s | 28 |
| `--alt-cruise` | 巡航高度，m | 800 |
| `--ar` / `--taper` | 展弦比 / 梢根比 | 7.5 / 0.45 |
| `--camber-min/max` | 翼型弯度范围，% 弦长 | 0 / 8 |
| `--thickness-min/max` | 翼型厚度范围，% 弦长 | 10 / 20 |
| `--cl-max-min` | 最大升力系数下限，0 表示不过滤 | 1.0 |
| `--mode` | `A` 单点 Re；`S` 固定迎角范围扫描 Re；`M` 自定义迎角扫描 Re | A |
| `--re` | A 模式雷诺数 | 1000000 |
| `--re-min/max/step` | S/M 模式雷诺数范围与步长 | 1e6 / 1.5e6 / 1e4 |
| `--alpha-min/max/step` | 迎角范围与步长，° | -4 / 16 / 0.5 |
| `--N-cr` | e^n 转捩准则临界放大因子 | 9.0 |
| `--db-dir` | 翼型库目录 | `airfoil-db/airfoil database` |
| `--out-dir` | 结果输出目录 | `airfoil_results` |
| `--xfoil` | XFOIL 可执行文件路径 | 读取 `XFOIL_DIR`，否则 `xfoil` |
| `--no-xfoil` | 禁用 XFOIL，仅几何筛选 | 关闭 |
| `--max-geo` | 进入气动评估前的候选上限 | 500 |
| `--fluent` | 同时生成 Fluent 批处理脚本模板 | 关闭 |

完整参数以 `python folfil.py --help` 为准。

## 输出

运行后输出目录默认包含：

- `RANKING.xlsx`：长航时巡航与多任务通用两套评分表、极曲线对比图；
- `RANKING-cruise.csv`、`RANKING-general.csv`：排名长表；
- `polar_comparison.png`：极曲线对比图；
- `airfoil candidates/`：排名靠前的翼型 `.dat` 文件副本。

筛选批次会归档到 `airfoil-db/AIRFOIL_DATA/`，用于断点续传：相同 Re、工况和
初筛条件再次运行时，已完成的部分会直接复用。

## 无 XFOIL 时

程序会把候选翼型复制到输出目录，并生成 `profili analysis.txt`，按清单在
Profili 中批量计算极曲线；导出 CSV 后可用 `--post-csv` 继续评分。

## 说明

- 翼型库为公开翼型坐标文件的本地集合，可自行增删；也可将自定义 `.dat` 直接放入
  `airfoil-db/airfoil database/`。
- `foilDB.py` 提供 AirfoilTools / BigFoil 在线索引与下载接口，供需要更新翼型库时调用。
- 默认任务参数仅为示例，使用前请按实际方案修改。
