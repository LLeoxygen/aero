%% 固定翼飞行器飞行包线
% 横坐标: TAS (真空速, m/s)
% 纵坐标: H (高度, m)
% 绘制内容包括：
%   - 失速速度边界 (V_S)
%   - 最大速度边界 (V_max)
%   - 实用升限 (Service Ceiling)
%   - 推力可用与推力需用平衡线

clear; clc; close all;

%% ==================== 飞行器基本参数 ====================

% 几何参数
S = 3.20; % 机翼参考面积, m^2
b = 6.00; % 翼展, m
AR = 11.25; % 展弦比
lambda_LE = 0; % 前缘后掠角, deg
lambda_tmax = 3; % 最大厚度后掠角, deg

% 质量与重量
m = 110; % 飞行器质量, kg
g = 9.81; % 重力加速度, m/s^2
W = m * g; % 重量, N

% 升力特性
CL_max = 1.35; % 最大升力系数 (失速)
CL_min = 0.040; % 最小升力系数
CLCD_max = 15.00; % 最大升阻比

% 阻力特性
e_1 = 1.78 * (1 - 0.045 * AR ^ 0.68) - 0.64; % 奥斯瓦尔德效率因子（平直翼）
e_2 = 4.61 * (1 - 0.045 * AR ^ 0.68) * (cos(lambda_LE)) ^ 0.15 - 3.1; % 奥斯瓦尔德效率因子（雷默后掠翼）

if lambda_LE < 15
    e = e_1;
else
    e = e_2;
end

k = 1 / (pi * AR * e); % 诱导阻力因子
C_D0 = CL_max / CLCD_max - CL_max ^ 2 * k; % 零升阻力系数，本脚本令C_Dmin = C_D0

% 发动机特性 (螺旋桨或涡轮喷气式)
P0 = 10500; % 海平面最大可用功率 (W) 或 海平面最大推力 (N)
% 注：对于螺旋桨飞机用功率，对于喷气式飞机用推力
P_rated = 10000; % 海平面额定功率 (W)，仅螺旋桨飞机使用
engine_type = 'prop'; % 发动机类型: 'prop'(螺旋桨) 或 'jet'(喷气)
eta_prop = 0.85; % 螺旋桨效率 (仅螺旋桨飞机使用)

% 速度限制
V_NE_kmh = 150; % 结构极限速度 - 永不超越速度, km/h
V_NE_ms = V_NE_kmh / 3.6; % 结构极限速度 - 永不超越速度, m/s (约81节)
EN_V_NE = 1; % 是否启用结构极限速度边界 (1/0)
V_fe = 28.0; % 襟翼展开最大速度, m/s

% 高度范围
H_max = 3500; % 给定最大飞行高度, m

%% ==================== Flight Envelope ====================

% 高度网格
H_points = linspace(0, H_max, 100);
nH = length(H_points);

% 初始化边界数组
V_S = zeros(1, nH); % 失速速度
V_max_power = zeros(1, nH); % 推力限制的最大速度
V_min_power = zeros(1, nH); % 推力限制的最小速度
warning_printed = 0; % 功率不足警告标志（0/1)
V_Y = zeros(1, nH); % 最大爬升率速度 (ROC_max速度)
ROC_max = zeros(1, nH); % 最大爬升率
V_NE_ms_TAS = zeros(1, nH); % 结构极限速度（换算为各高度真空速）
Ceiling_H = []; % 实用升限
Ceiling_H_max = []; % 最大飞行高度
Ceiling_H_ROC = []; % ROC=0.5 m/s 时的实用升限

% 各高度的速度边界
for i = 1:nH
    H = H_points(i);
    [rho, ~, ~, ~] = atmos_ISA(H);

    % 结构极限速度换算为当前高度的TAS
    V_NE_ms_TAS(i) = V_NE_ms * sqrt(1.225 / rho);

    % 1. 计算失速速度 (最小平飞速度)
    V_S(i) = sqrt((2 * W) / (rho * S * CL_max));

    % 2. 最大爬升率速度 V_Y
    V_Y(i) = sqrt(2 / rho * W / S * sqrt(k / (3 * C_D0)));

    % 3. 推力限制的速度边界
    if strcmp(engine_type, 'prop')
        % 螺旋桨飞机：功率分析
        [~, P_avail] = available_thrust_power(H, P0, engine_type, eta_prop);

        V_max_power(i) = V_max_prop(H, W, S, C_D0, k, P_rated, eta_prop);

        if isnan(V_max_power(i))

            if ~warning_printed
                fprintf('WARNING WARNING WARNING: 功率不足\n');
                warning_printed = true;
            end

            V_min_power(i) = NaN;
            ROC_max(i) = NaN;
            continue;
        end

        % 求解 V_min (左边界，功率限制的较小根)
        if EN_V_NE
            V_test_max = min(V_NE_ms_TAS(i), V_max_power(i));
        else
            V_test_max = V_max_power(i);
        end

        V_test = linspace(V_S(i) * 1.01, V_test_max, 500);
        P_diff = zeros(size(V_test));

        for j = 1:length(V_test)
            [~, P_req] = required_thrust_power(V_test(j), H, W, S, C_D0, k, eta_prop);
            P_diff(j) = P_avail - P_req;
        end

        % 找到功率平衡的第一个交点 (V_min)
        idx_pos = find(P_diff >= 0, 1, 'first');

        if ~isempty(idx_pos)

            if idx_pos > 1
                V_min_power(i) = V_test(idx_pos - 1) - P_diff(idx_pos - 1) * (V_test(idx_pos) - V_test(idx_pos - 1)) / (P_diff(idx_pos) - P_diff(idx_pos - 1));
            else
                V_min_power(i) = V_test(idx_pos);
            end

        else
            V_min_power(i) = NaN;
        end

        % 计算该高度下的最大爬升率 (ROC_max = (P_avail - P_req(V_Y))/W)
        [~, P_req_Y] = required_thrust_power(V_Y(i), H, W, S, C_D0, k, eta_prop);
        ROC_max(i) = (P_avail - P_req_Y) / W;

    else
        % 喷气式飞机：推力分析
        [T_avail, ~] = available_thrust_power(H, P0, engine_type, eta_prop);

        % 求解 T_req(V) = T_avail
        if EN_V_NE
            V_test_max = V_NE_ms_TAS(i);
        else
            V_test_max = 500; % 禁用结构限速时，使用足够大的搜索上限
        end

        V_test = linspace(V_S(i) * 1.01, V_test_max, 500);
        T_diff = zeros(size(V_test));

        for j = 1:length(V_test)
            [T_req, ~] = required_thrust_power(V_test(j), H, W, S, C_D0, k, eta_prop);
            T_diff(j) = T_avail - T_req;
        end

        idx_pos = find(T_diff >= 0, 1, 'first');
        idx_neg = find(T_diff >= 0, 1, 'last');

        if ~isempty(idx_pos) && ~isempty(idx_neg) && idx_pos ~= idx_neg
            % 使用线性插值精确求解过零点，消除锯齿
            if idx_pos > 1
                V_min_power(i) = V_test(idx_pos - 1) - T_diff(idx_pos - 1) * (V_test(idx_pos) - V_test(idx_pos - 1)) / (T_diff(idx_pos) - T_diff(idx_pos - 1));
            else
                V_min_power(i) = V_test(idx_pos);
            end

            if idx_neg < length(V_test)
                V_max_power(i) = V_test(idx_neg) - T_diff(idx_neg) * (V_test(idx_neg + 1) - V_test(idx_neg)) / (T_diff(idx_neg + 1) - T_diff(idx_neg));
            else
                V_max_power(i) = V_test(idx_neg);
            end

        else
            V_min_power(i) = NaN;
            V_max_power(i) = NaN;
        end

        % 计算该高度下的最大爬升率 (ROC_max = (T_avail - T_req(V_Y))*V_Y/W)
        [T_req_Y, ~] = required_thrust_power(V_Y(i), H, W, S, C_D0, k, eta_prop);
        ROC_max(i) = (T_avail - T_req_Y) * V_Y(i) / W;

    end

end

% 找到最大飞行高度
valid_idx = find(~isnan(V_max_power) & ~isnan(V_min_power));

if ~isempty(valid_idx)
    Ceiling_H_max = H_points(valid_idx(end));
end

% 使用二分法精确求解 ROC=0.5 m/s 时的实用升限，不受 H_max 限制
Ceiling_H_ROC = find_H_ROC(0.5, W, S, C_D0, k, engine_type, P0, eta_prop);

% 飞行包线升限取 Ceiling_H_max 和 Ceiling_H_ROC 的较小值，若相等则取 Ceiling_H_ROC
if ~isempty(Ceiling_H_max) && ~isempty(Ceiling_H_ROC)

    if Ceiling_H_max < Ceiling_H_ROC
        Ceiling_H = Ceiling_H_max;
    else
        Ceiling_H = Ceiling_H_ROC;
    end

elseif ~isempty(Ceiling_H_max)
    Ceiling_H = Ceiling_H_max;
elseif ~isempty(Ceiling_H_ROC)
    Ceiling_H = Ceiling_H_ROC;
end

%% ==================== 绘制飞行包线 ====================

figure('Position', [100 100 900 700], 'Color', 'white');
hold on;
grid on;

% 填充数据
if EN_V_NE
    V_upper = min(V_max_power, V_NE_ms_TAS);
else
    V_upper = V_max_power;
end

V_lower = max(V_S, V_min_power);
V_lower(isnan(V_lower)) = V_S(isnan(V_lower));

% 闭合包线
if ~isempty(Ceiling_H)
    idx_trunc = H_points <= Ceiling_H;

    if any(abs(H_points - Ceiling_H) < 1e-6)
        % Ceiling_H 恰好在网格上
        H_plot = H_points(idx_trunc);
        V_S_plot = V_S(idx_trunc);
        V_max_power_plot = V_max_power(idx_trunc);
        V_NE_ms_TAS_plot = V_NE_ms_TAS(idx_trunc);
        V_upper_plot = V_upper(idx_trunc);
        V_lower_plot = V_lower(idx_trunc);
    else
        % 需要插值到 Ceiling_H
        H_below_idx = find(idx_trunc, 1, 'last');
        H_above_idx = find(~idx_trunc, 1, 'first');

        if ~isempty(H_below_idx) && ~isempty(H_above_idx)
            H_pair = H_points([H_below_idx, H_above_idx]);

            V_S_ceil = interp1(H_pair, V_S([H_below_idx, H_above_idx]), Ceiling_H);
            V_max_power_ceil = interp1(H_pair, V_max_power([H_below_idx, H_above_idx]), Ceiling_H);
            V_min_power_ceil = interp1(H_pair, V_min_power([H_below_idx, H_above_idx]), Ceiling_H);
            V_NE_ms_TAS_ceil = interp1(H_pair, V_NE_ms_TAS([H_below_idx, H_above_idx]), Ceiling_H);

            if EN_V_NE
                V_upper_ceil = min(V_max_power_ceil, V_NE_ms_TAS_ceil);
            else
                V_upper_ceil = V_max_power_ceil;
            end

            V_lower_ceil = max(V_S_ceil, V_min_power_ceil);

            if isnan(V_lower_ceil)
                V_lower_ceil = V_S_ceil;
            end

            H_plot = [H_points(idx_trunc), Ceiling_H];
            V_S_plot = [V_S(idx_trunc), V_S_ceil];
            V_max_power_plot = [V_max_power(idx_trunc), V_max_power_ceil];
            V_NE_ms_TAS_plot = [V_NE_ms_TAS(idx_trunc), V_NE_ms_TAS_ceil];
            V_upper_plot = [V_upper(idx_trunc), V_upper_ceil];
            V_lower_plot = [V_lower(idx_trunc), V_lower_ceil];
        else
            H_plot = H_points(idx_trunc);
            V_S_plot = V_S(idx_trunc);
            V_max_power_plot = V_max_power(idx_trunc);
            V_upper_plot = V_upper(idx_trunc);
            V_lower_plot = V_lower(idx_trunc);
        end

    end

else
    H_plot = H_points;
    V_S_plot = V_S;
    V_max_power_plot = V_max_power;
    V_NE_ms_TAS_plot = V_NE_ms_TAS;
    V_upper_plot = V_upper;
    V_lower_plot = V_lower;
end

% 找到 V_max_power 与 V_NE_ms_TAS 的精确交点并插入，确保上边界正确过渡
if EN_V_NE
    for i = 1:length(H_plot)-1
        if V_max_power_plot(i) > V_NE_ms_TAS_plot(i) && V_max_power_plot(i+1) < V_NE_ms_TAS_plot(i+1)
            % 线性插值精确交点高度
            dV_max = V_max_power_plot(i+1) - V_max_power_plot(i);
            dV_NE = V_NE_ms_TAS_plot(i+1) - V_NE_ms_TAS_plot(i);
            dH = H_plot(i+1) - H_plot(i);
            
            if abs(dV_max - dV_NE) > 1e-12
                H_cross = H_plot(i) + (V_NE_ms_TAS_plot(i) - V_max_power_plot(i)) * dH / (dV_max - dV_NE);
            else
                H_cross = (H_plot(i) + H_plot(i+1)) / 2;
            end
            
            % 在交点处，V_max_power 与 V_NE_ms_TAS 近似相等
            V_max_cross = interp1([H_plot(i), H_plot(i+1)], [V_max_power_plot(i), V_max_power_plot(i+1)], H_cross, 'linear', 'extrap');
            V_NE_cross = interp1([H_plot(i), H_plot(i+1)], [V_NE_ms_TAS_plot(i), V_NE_ms_TAS_plot(i+1)], H_cross, 'linear', 'extrap');
            V_upper_cross = min(V_max_cross, V_NE_cross);
            
            % 插值其他相关变量（保持包线形状连续）
            V_min_cross = interp1(H_points, V_min_power, H_cross, 'linear', 'extrap');
            V_S_cross = interp1(H_points, V_S, H_cross, 'linear', 'extrap');
            V_lower_cross = max(V_S_cross, V_min_cross);
            if isnan(V_lower_cross)
                V_lower_cross = V_S_cross;
            end
            
            % 插入到数组中
            H_plot = [H_plot(1:i), H_cross, H_plot(i+1:end)];
            V_max_power_plot = [V_max_power_plot(1:i), V_max_cross, V_max_power_plot(i+1:end)];
            V_NE_ms_TAS_plot = [V_NE_ms_TAS_plot(1:i), V_NE_cross, V_NE_ms_TAS_plot(i+1:end)];
            V_S_plot = [V_S_plot(1:i), V_S_cross, V_S_plot(i+1:end)];
            V_upper_plot = [V_upper_plot(1:i), V_upper_cross, V_upper_plot(i+1:end)];
            V_lower_plot = [V_lower_plot(1:i), V_lower_cross, V_lower_plot(i+1:end)];
            
            break; % 只处理第一个交点
        end
    end
end

% ========== 三层包线数据计算 ==========
% 演示包线 = 设计包线 * 0.95
Ceiling_H_demo = Ceiling_H * 0.95;
V_lower_demo = V_lower_plot / 0.95;
V_upper_demo = V_upper_plot * 0.95;

% 使用包线 = 演示包线 * 0.95
Ceiling_H_use = Ceiling_H_demo * 0.95;
V_lower_use = V_lower_demo / 0.95;
V_upper_use = V_upper_demo * 0.95;

% 截断演示包线到对应升限
if ~isempty(Ceiling_H_demo)
    idx_demo = H_plot <= Ceiling_H_demo;
    H_demo = H_plot(idx_demo);
    V_lower_demo = V_lower_demo(idx_demo);
    V_upper_demo = V_upper_demo(idx_demo);
else
    H_demo = H_plot;
end

% 截断使用包线到对应升限
if ~isempty(Ceiling_H_use)
    idx_use = H_plot <= Ceiling_H_use;
    H_use = H_plot(idx_use);
    V_lower_use = V_lower_use(idx_use);
    V_upper_use = V_upper_use(idx_use);
else
    H_use = H_plot;
end

% ========== 设计包线 ==========
% 边界线
plot(V_lower_plot, H_plot, 'b-', 'LineWidth', 2, 'HandleVisibility', 'off');
plot(V_upper_plot, H_plot, 'b-', 'LineWidth', 2, 'DisplayName', '设计包线');

% 填充
valid_range = ~isnan(V_upper_plot) & ~isnan(V_lower_plot);

if any(valid_range)
    V_fill = [V_lower_plot(valid_range), fliplr(V_upper_plot(valid_range)), V_lower_plot(find(valid_range, 1))];
    H_fill = [H_plot(valid_range), fliplr(H_plot(valid_range)), H_plot(find(valid_range, 1))];
    fill(V_fill, H_fill, [0.6 0.6 1], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

% 升限线
if ~isempty(Ceiling_H)
    plot([V_lower_plot(end), V_upper_plot(end)], [Ceiling_H, Ceiling_H], 'b-', 'LineWidth', 2, 'HandleVisibility', 'off');
end

% ========== 演示包线 ==========
valid_range_demo = ~isnan(V_upper_demo) & ~isnan(V_lower_demo);

if any(valid_range_demo)
    % 边界线
    plot(V_lower_demo, H_demo, 'c-', 'LineWidth', 2, 'HandleVisibility', 'off');
    plot(V_upper_demo, H_demo, 'c-', 'LineWidth', 2, 'DisplayName', '演示包线');

    % 填充
    V_fill_demo = [V_lower_demo(valid_range_demo), fliplr(V_upper_demo(valid_range_demo)), V_lower_demo(find(valid_range_demo, 1))];
    H_fill_demo = [H_demo(valid_range_demo), fliplr(H_demo(valid_range_demo)), H_demo(find(valid_range_demo, 1))];
    fill(V_fill_demo, H_fill_demo, [0.6 1 1], 'FaceAlpha', 0.4, 'EdgeColor', 'none', 'HandleVisibility', 'off');

    % 升限线
    if ~isempty(Ceiling_H_demo)
        plot([V_lower_demo(end), V_upper_demo(end)], [Ceiling_H_demo, Ceiling_H_demo], 'c-', 'LineWidth', 2, 'HandleVisibility', 'off');
    end

end

% ========== 使用包线 ==========
valid_range_use = ~isnan(V_upper_use) & ~isnan(V_lower_use);

if any(valid_range_use)
    % 边界线
    plot(V_lower_use, H_use, 'g-', 'LineWidth', 2, 'HandleVisibility', 'off');
    plot(V_upper_use, H_use, 'g-', 'LineWidth', 2, 'DisplayName', '使用包线');

    % 填充
    V_fill_use = [V_lower_use(valid_range_use), fliplr(V_upper_use(valid_range_use)), V_lower_use(find(valid_range_use, 1))];
    H_fill_use = [H_use(valid_range_use), fliplr(H_use(valid_range_use)), H_use(find(valid_range_use, 1))];
    fill(V_fill_use, H_fill_use, [0.6 1 0.6], 'FaceAlpha', 0.5, 'EdgeColor', 'none', 'HandleVisibility', 'off');

    % 升限线
    if ~isempty(Ceiling_H_use)
        plot([V_lower_use(end), V_upper_use(end)], [Ceiling_H_use, Ceiling_H_use], 'g-', 'LineWidth', 2, 'HandleVisibility', 'off');
    end

end

xlabel('真空速 TAS (m/s)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('高度 H (m)', 'FontSize', 12, 'FontWeight', 'bold');

if strcmp(engine_type, 'prop')
    engine_str = '螺旋桨';
else
    engine_str = '喷气式';
end

title(sprintf('通用固定翼飞行器飞行包线'), 'FontSize', 14, 'FontWeight', 'bold');

x_max = max(V_upper_plot(~isnan(V_upper_plot)));
xlim([10, x_max + 8]);
xticks(10:5:(x_max + 8));

% 使用 'northwest' 定位在左上角，并添加缓冲避免与包线重叠
lgd = legend('Location', 'northwest', 'FontSize', 10, 'AutoUpdate', 'off');

% 微调图例位置
lgd.Position(1) = 0.15; % 水平位置（相对于axes的normalized坐标，0-1）
lgd.Position(2) = 0.785; % 垂直位置（相对于axes的normalized坐标，0-1）

% 设置图例框样式，确保清晰可读
lgd.Box = 'on'; % 显示图例框
lgd.Color = 'white'; % 背景色为白色（遮挡背景网格线）
lgd.EdgeColor = [0.5 0.5 0.5]; % 边框灰色

% 根据 H_max 分段设置 ylim 上限，每 4000m 一个档位
ylim_upper = ceil(H_max / 4000) * 4000 + 300;
ylim([0, ylim_upper]);
% yticks(0:(ylim_upper - 300) * 0.1:ylim_upper - 300);% 自动生成刻度
yticks(0:500:ylim_upper); % 固定刻度间隔为 500m

% 参数标注
SHOW_ANNOTATION = 0; % 是否显示参数标注 (0/1)

if SHOW_ANNOTATION
    annotation('textbox', [0.15, 0.65, 0.25, 0.25], 'String', { ...
                                                   '飞行器参数:', ...
                                                   sprintf('质量: %.0f kg', m), ...
                                                   sprintf('翼面积: %.1f m²', S), ...
                                                   sprintf('展弦比: %.1f', AR), ...
                                                   sprintf('C_{L,max}: %.2f', CL_max), ...
                                                   sprintf('C_{D0}: %.3f', C_D0), ...
                                                   sprintf('发动机类型: %s', engine_str), ...
                                                   sprintf('功率: %.0f kW', P0 / 1000)}, ...
        'FitBoxToText', 'on', 'BackgroundColor', [1 1 0.9], 'EdgeColor', [0.5 0.5 0.5], ...
        'FontSize', 9);
end

hold off;
drawnow;
uiwait(gcf);

%% ==================== Write to Console ====================
fprintf('\n========== 飞行包线关键参数 ==========\n');
fprintf('海平面失速速度: %.1f m/s (%.1f km/h)\n', V_S(1), V_S(1) * 3.6);

if ~isnan(V_max_power(1))
    fprintf('海平面最大速度: %.1f m/s (%.1f km/h)\n', V_max_power(1), V_max_power(1) * 3.6);
else
    fprintf('海平面最大速度: NaN (功率不足)\n');
end

if ~isempty(Ceiling_H_ROC)
    fprintf('实用升限 (ROC=0.5m/s): %.0f m\n', Ceiling_H_ROC);
end

if ~isempty(Ceiling_H_ROC) && H_max > Ceiling_H_ROC
    fprintf('最大飞行高度: %.0f m (WARNING WARNING WARNING: 超过实用升限)\n', Ceiling_H_max);
else
    fprintf('最大飞行高度: %.0f m\n', Ceiling_H_max);
end

if ~isempty(Ceiling_H)
    fprintf('升限最低速度: %.1f m/s (%.1f km/h)\n', V_lower_plot(end), V_lower_plot(end) * 3.6);
    fprintf('升限最高速度: %.1f m/s (%.1f km/h)\n', V_upper_plot(end), V_upper_plot(end) * 3.6);
end

if EN_V_NE
    fprintf('结构极限速度 (海平面): %.1f m/s (%.1f km/h)\n', V_NE_ms, V_NE_ms * 3.6);
end

fprintf('======================================\n\n');

%% ==================== functions ====================

function [rho, T, p, c] = atmos_ISA(H)
    % 国际标准大气 (ISA) 模型
    % 输入: H - 高度 (m)
    % 输出: rho - 空气密度 (kg/m^3)
    %       T - 温度 (K)
    %       p - 压力 (Pa)
    %       c - 声速 (m/s)

    % 海平面参数
    rho0 = 1.225; % 海平面密度 (kg/m^3)
    T0 = 288.15; % 海平面温度 (K)
    p0 = 101325; % 海平面压力 (Pa)
    R = 287.05; % 气体常数 (J/kg·K)
    gamma = 1.4; % 比热比
    L = 0.0065; % 温度递减率 (K/m)
    g = 9.81; % 重力加速度

    if H <= 11000 % 对流层
        T = T0 - L * H;
        p = p0 * (T / T0) ^ (g / (R * L));
    else % 平流层（简化）
        T = 216.65; % 恒温
        p = p0 * (1 - L * 11000 / T0) ^ (g / (R * L)) * exp(-g * (H - 11000) / (R * T));
    end

    rho = p / (R * T);
    c = sqrt(gamma * R * T);
end

function [T_avail, P_avail] = available_thrust_power(H, P0, engine_type, eta_prop)
    % 计算可用推力或功率
    % 输入: H - 高度 (m), P0 - 海平面功率/推力
    %       engine_type - 发动机类型: 'prop' 或 'jet'
    %       eta_prop - 螺旋桨效率
    % 输出: T_avail - 可用推力 (N), P_avail - 可用功率 (W)

    [rho, ~, ~, ~] = atmos_ISA(H);
    rho0 = 1.225;

    sigma = rho / rho0; % 密度比

    if strcmp(engine_type, 'prop')
        % 螺旋桨飞机：自然吸气式发动机
        sigma = max(sigma, 0.117);
        P_avail = P0 * (sigma - 0.117) / 0.883; % 加格-费拉尔模型
        T_avail = []; % 螺旋桨推力与速度相关
    else
        % 喷气式飞机：推力随密度下降
        sigma = max(sigma, 0);
        T_avail = P0 * sigma; % 近似推力与密度成正比
        P_avail = [];
    end

end

function [T_req, P_req] = required_thrust_power(V, H, W, S, C_D0, k, eta_prop)
    % 计算给定速度下维持平飞所需的推力/功率
    % 输入: V - 真空速 (m/s)
    %       H - 高度 (m)
    %       W - 重量 (N)
    %       S - 机翼面积 (m^2)
    %       C_D0 - 零升阻力系数
    %       k - 诱导阻力系数
    %       eta_prop - 螺旋桨效率
    % 输出: T_req - 需用推力 (N), P_req - 需用功率 (W)

    [rho, ~, ~, ~] = atmos_ISA(H);

    CL = (2 * W) / (rho * V ^ 2 * S); % 升力系数
    CD = C_D0 + k * CL ^ 2; % 阻力系数

    T_req = 0.5 * rho * V ^ 2 * S * CD; % 需用推力
    P_req = T_req * V; % 需用功率
end

function ROC = get_ROC_max(H, W, S, C_D0, k, engine_type, P0, eta_prop)
    % 计算给定高度下的最大爬升率 ROC_max
    [rho, ~, ~, ~] = atmos_ISA(H);
    V_Y = sqrt(2 / rho * W / S * sqrt(k / (3 * C_D0)));

    if strcmp(engine_type, 'prop')
        [~, P_avail] = available_thrust_power(H, P0, engine_type, eta_prop);
        [~, P_req_Y] = required_thrust_power(V_Y, H, W, S, C_D0, k, eta_prop);
        ROC = (P_avail - P_req_Y) / W;
    else
        [T_avail, ~] = available_thrust_power(H, P0, engine_type, eta_prop);
        [T_req_Y, ~] = required_thrust_power(V_Y, H, W, S, C_D0, k, eta_prop);
        ROC = (T_avail - T_req_Y) * V_Y / W;
    end

end

function H_ROC = find_H_ROC(target_ROC, W, S, C_D0, k, engine_type, P0, eta_prop)
    % 二分法求解 ROC_max = target_ROC 时的高度
    roc_0 = get_ROC_max(0, W, S, C_D0, k, engine_type, P0, eta_prop);

    if roc_0 < target_ROC
        H_ROC = [];
        return;
    end

    % 寻找上界
    low = 0;
    high = 1000;
    max_search = 30000;

    while high <= max_search
        roc_high = get_ROC_max(high, W, S, C_D0, k, engine_type, P0, eta_prop);

        if roc_high <= target_ROC
            break;
        end

        low = high;
        high = high * 2;
    end

    if high > max_search
        H_ROC = [];
        return;
    end

    % 二分法
    for iter = 1:60
        mid = (low + high) / 2;
        roc_mid = get_ROC_max(mid, W, S, C_D0, k, engine_type, P0, eta_prop);

        if abs(roc_mid - target_ROC) < 1e-6 || (high - low) < 1e-3
            H_ROC = mid;
            return;
        end

        if roc_mid > target_ROC
            low = mid;
        else
            high = mid;
        end

    end

    H_ROC = (low + high) / 2;
end

function V_max = V_max_prop(H, W, S, C_Dmin, k, P_rated_sl, eta_prop)
    % 使用二分法求解螺旋桨飞机最大空速
    % 基于公式: rho*S*C_Dmin*V_max^3 = eta_prop*P_rated + sqrt((eta_prop*P_rated)^2 - 4*W^2*V_max^2*C_Dmin*k)
    % P_rated 根据飞行高度用加格-费拉尔模型修正

    [rho, ~, ~, ~] = atmos_ISA(H);
    rho0 = 1.225;
    sigma = rho / rho0;
    sigma = max(sigma, 0.117);
    P_rated = P_rated_sl * (sigma - 0.117) / 0.883; % 加格-费拉尔模型
    P = eta_prop * P_rated;

    if P <= 0
        V_max = NaN;
        return;
    end

    % 定义求解区间
    % 左边非负: rho*S*C_Dmin*V^3 >= P  =>  V >= (P/(rho*S*C_Dmin))^(1/3)
    V_low = (P / (rho * S * C_Dmin)) ^ (1/3);
    % 根号内非负: P^2 - 4*W^2*V^2*C_Dmin*k >= 0  =>  V <= P/(2*W*sqrt(C_Dmin*k))
    V_high = P / (2 * W * sqrt(C_Dmin * k));

    % 若区间无效，说明根号内为负，功率不足
    if V_low > V_high +1e-9
        V_max = NaN;
        return;
    end

    radicand_low = P ^ 2 - 4 * W ^ 2 * V_low ^ 2 * C_Dmin * k;
    radicand_high = P ^ 2 - 4 * W ^ 2 * V_high ^ 2 * C_Dmin * k;

    % 消除浮点误差
    radicand_low = max(radicand_low, 0);
    radicand_high = max(radicand_high, 0);

    f_low = rho * S * C_Dmin * V_low ^ 3 - P - sqrt(radicand_low);
    f_high = rho * S * C_Dmin * V_high ^ 3 - P - sqrt(radicand_high);

    % 二分法迭代
    tol = 1e-6;

    for iter = 1:100
        V_mid = (V_low + V_high) / 2;
        radicand_mid = P ^ 2 - 4 * W ^ 2 * V_mid ^ 2 * C_Dmin * k;
        radicand_mid = max(radicand_mid, 0);
        f_mid = rho * S * C_Dmin * V_mid ^ 3 - P - sqrt(radicand_mid);

        if abs(f_mid) < tol || abs(V_high - V_low) < 1e-9
            V_max = V_mid;
            return;
        end

        if sign(f_mid) == sign(f_low)
            V_low = V_mid;
            f_low = f_mid;
        else
            V_high = V_mid;
        end

    end

    V_max = (V_low + V_high) / 2;
end
