# envelope — 飞行包线与重心包线工具 / Flight and CG Envelope Tools

一组 MATLAB 脚本，用于固定翼飞行器的飞行包线、重量-重心包线和气动限位绘制。

MATLAB scripts for flight envelopes, weight-CG envelopes and aerodynamic limit plots of fixed-wing aircraft.

## 环境 / Requirements

- MATLAB R2019a 或更新版本（使用 `writematrix`、`contains` 等函数）。
- 不依赖额外 Toolbox。

- MATLAB R2019a or later (uses `writematrix`, `contains`, etc.).
- No additional toolbox is required.

## 文件说明 / Files

| 文件 | 用途 | 主要输出 |
| --- | --- | --- |
| `flight_envelope_IAS.m` | 以表速 IAS 为横坐标的飞行包线，含失速、功率/推力、升限边界 | 图窗、命令行摘要 |
| `flight_envelope_TAS.m` | 以真空速 TAS 为横坐标的飞行包线 | 图窗、命令行摘要 |
| `CG_envelope.m` | 重心前后限与静稳裕度示意 | 图窗、命令行摘要 |
| `CG_W_envelope.m` | 重量-重心包线，按燃油与任务载荷连续变化计算 | 图窗、命令行摘要 |
| `CG_AC_LIMIT.m` | 带气动限位（焦点 ±10%MAC）的重量-重心包线 | 图窗 |
| `CG_envelope_airworthiness.m` | 适航文件用的矩形重心包线 | 图窗 |

| File | Purpose | Output |
| --- | --- | --- |
| `flight_envelope_IAS.m` | Flight envelope against IAS, including stall, power/thrust and ceiling boundaries | Figure and console summary |
| `flight_envelope_TAS.m` | Flight envelope against TAS | Figure and console summary |
| `CG_envelope.m` | CG forward and aft limits with static stability margin | Figure and console summary |
| `CG_W_envelope.m` | Weight-CG envelope for varying fuel and payload | Figure and console summary |
| `CG_AC_LIMIT.m` | Weight-CG envelope with aerodynamic limits (neutral point ±10% MAC) | Figure |
| `CG_envelope_airworthiness.m` | Rectangular CG envelope for airworthiness documentation | Figure |

## 使用方法 / Usage

1. 用 MATLAB 打开脚本。
2. 修改脚本顶部的“飞行器基本参数 / 参数设置”段：
   - 几何量：参考面积、翼展、展弦比、平均气动弦长；
   - 重量：质量或最大/最小重量；
   - 气动量：`CL_max`、`CL_min`、最大升阻比、发动机功率/推力；
   - 限制量：`V_NE`、襟翼速度、最大飞行高度。
3. 直接运行脚本（F5）。

各脚本的参数彼此独立，可单独修改。`flight_envelope_IAS.m` 与 `flight_envelope_TAS.m` 使用同一组输入，可分别查看 IAS 与 TAS 坐标下的包线。

1. Open the script in MATLAB.
2. Edit the “basic aircraft parameters / parameter settings” block at the top of the script:
   - Geometry: reference area, span, aspect ratio and mean aerodynamic chord;
   - Weight: mass or maximum/minimum weight;
   - Aerodynamics: `CL_max`, `CL_min`, maximum lift-to-drag ratio, engine power/thrust;
   - Limits: `V_NE`, flap speed and maximum flight altitude.
3. Run the script directly (F5).

Each script has its own independent parameter block. `flight_envelope_IAS.m` and `flight_envelope_TAS.m` share the same input set and show the envelope in IAS and TAS coordinates respectively.

## 注意事项 / Notes

- 速度单位统一为 m/s（`V_NE_kmh` 除外，其单位为 km/h）。
- 图中文字需要系统中文字体；如显示为方框，请安装常用中文字体或在脚本中修改 `FontName`。
- 脚本中的参数均为示例值，使用前请替换为实际设计值。

- Speeds are in m/s, except `V_NE_kmh`, which is in km/h.
- Chinese labels require a Chinese font. If characters appear as boxes, install a common Chinese font or change `FontName` in the script.
- All parameters in the scripts are sample values; replace them with actual design values before use.

## 免责声明 / Disclaimer

本工具仅用于教学与方法演示，计算结果不构成任何适航或工程结论。

This tool is provided for teaching and method demonstration only. Its results do not constitute any airworthiness or engineering conclusion.
