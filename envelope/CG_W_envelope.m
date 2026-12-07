function plot_cg_envelope()
    %% 飞行器重量-重心包线
    % 参考样式：黑色粗线包线 + 网格背景 + 关键构型标注
    % 数据说明：
    %   - 部件重量重心固定
    %   - 燃油重量 0~15kg 线性变化，重心固定于 -0.20m
    %   - 任务载荷 0~25kg 线性变化，重心线性插值：
    %       W_payload = 10kg  -> X_payload = 0.70m
    %       W_payload = 25kg  -> X_payload = 0.55m
    % 注意：固定部件重心与燃油重心接近，
    %       因此包线左侧（无载~轻载区）近似垂直。

    clear; clc; close all;

    %% ==================== 重量重心参数 ====================

    % --- 基准点偏移 ---
    % x轴输出 = (计算重心 - x_ref_offset_m) * 1000 [mm]
    % 若需将原点移至机头某基准点，修改此值即可
    % 例如：翼根前缘在基准点后 0.20m，则设 x_ref_offset_m = 0.20
    x_ref_offset_m = 0; % 默认：以翼根前缘为原点

    % --- 燃油参数 ---
    W_fuel_empty = 0; % 空油重量 [kg]
    W_fuel_full = 15; % 满油重量 [kg]
    X_fuel = -0.20; % 燃油重心，距翼根前缘 [m]

    % --- 任务载荷参数 ---
    W_payload_min = 0; % 最小任务载荷 [kg]

    % 任务载荷重心变化
    W_payload_std = 10; % 标准任务载荷 [kg]
    X_payload_std = 0.70; % 标准载重心 [m]
    W_payload_max = 25; % 最大任务载荷 [kg]
    X_payload_max = 0.55; % 最大载重心 [m]

    % --- 开关：控制是否绘制各任务载荷相关点与连线 ---
    SHOW_PAYLOAD_MIN = 0; % =1 绘制最小任务载荷相关点与连线, =0 不绘制
    SHOW_PAYLOAD_STD = 1; % =1 绘制标准任务载荷相关点与连线, =0 不绘制
    SHOW_PAYLOAD_MAX = 1; % =1 绘制最大任务载荷相关点与连线, =0 不绘制

    % 插值系数：X_payload = k * W_payload + b
    k_payload = (X_payload_max - X_payload_std) / (W_payload_max - W_payload_std);
    b_payload = X_payload_std - k_payload * W_payload_std;

    % --- 绘图样式 ---
    line_width = 2.5; % 包线线宽
    marker_size = 8; % 关键点标记大小
    SHOW_GRID = true; % 是否显示网格
    FILL_ENVELOPE = 0; % 是否填充包线内部（设为 1 可填充浅灰色）
    SHOW_TEXT_CONFIGS = 0; % =1 显示关键构型标注, =0 不显示
    SHOW_PT_CONFIGS = 0; % =1 绘制关键构型点, =0 不绘制
    font_size = 12; % 坐标轴字体大小
    n_points = 500; % 每条边界曲线的采样点数

    % 部件数据[重量 kg, 重心距翼根前缘 m]
    part = [
            5.5, 0.24; % wing
            3.5, -1.95; % elevator
            5.3, 0.18; % fuselage
            7.5, 0; % motor
            1.8, -0.10; % landing_gear
            7.5, -0.98; % engine
            13.5, 0.30; % structure
            0.4, 0.47; % RTK
            0.5, 0.93; % pitot
            0.5, 0.08; % avionics
            0.4, 0.07; % datalink
            0.2, 0.19; % DC-DC front
            0.2, 0.18; % junction
            0.2, -0.48; % DC-DC back
            0.5, -0.53; % IMU
            0.2, -0.53; % ECU
            4.5, -0.71; % battery
            ];

    W_part = part(:, 1); % 各部件重量
    X_part = part(:, 2); % 各部件重心

    W_fix = sum(W_part); % 固定部件总重 [kg]
    M_fix = sum(W_part .* X_part); % 固定部件总力矩 [kg·m]
    X_fix = M_fix / W_fix; % 固定部件重心 [m]

    fprintf('固定部件总重: %.2f kg\n', W_fix);
    fprintf('固定部件重心: %.4f m (%.2f mm)\n', X_fix, X_fix * 1000);
    fprintf('燃油重心:     %.4f m (%.2f mm)\n', X_fuel, X_fuel * 1000);
    fprintf('任务载荷重心: X_payload = %.4f + %.5f * W_payload\n', b_payload, k_payload);

    %% ==================== 包线边界计算 ====================
    % 根据开关确定有效载荷范围
    W_payload_list = [];

    if SHOW_PAYLOAD_MIN
        W_payload_list = [W_payload_list, W_payload_min];
    end

    if SHOW_PAYLOAD_STD
        W_payload_list = [W_payload_list, W_payload_std];
    end

    if SHOW_PAYLOAD_MAX
        W_payload_list = [W_payload_list, W_payload_max];
    end

    if isempty(W_payload_list)
        error('至少需要一个任务载荷开关为1');
    end

    W_payload_list = sort(unique(W_payload_list));

    % 包线由参数矩形 [W_fuel_empty, W_fuel_full] × [W_payload_list(1), W_payload_list(end)]
    % 的边界映射得到。由于映射非线性，每条边用密集点采样。

    % 辅助函数：计算给定燃油和载荷下的总重与重心
    function [W_total, X_cg, M_total] = calc_cg(W_f, W_p)
        X_p = k_payload * W_p + b_payload; % 当前载荷重心 [m]
        W_total = W_fix + W_f + W_p; % 总重 [kg]
        M_total = M_fix + W_f * X_fuel + W_p .* X_p; % 总力矩 [kg·m]
        X_cg = M_total ./ W_total; % 重心 [m]
    end

    % 边1: 固定载荷 = W_payload_list(1)，燃油从 empty -> full
    W_f1 = linspace(W_fuel_empty, W_fuel_full, n_points);
    W_p1 = W_payload_list(1) * ones(size(W_f1));
    [W1, X1, ~] = calc_cg(W_f1, W_p1);

    % 边2: 固定燃油 = W_fuel_full，载荷从 min -> max
    W_p2 = linspace(W_payload_list(1), W_payload_list(end), n_points);
    W_f2 = W_fuel_full * ones(size(W_p2));
    [W2, X2, ~] = calc_cg(W_f2, W_p2);

    % 边3: 固定载荷 = W_payload_list(end)，燃油从 full -> empty
    W_f3 = linspace(W_fuel_full, W_fuel_empty, n_points);
    W_p3 = W_payload_list(end) * ones(size(W_f3));
    [W3, X3, ~] = calc_cg(W_f3, W_p3);

    % 边4: 固定燃油 = W_fuel_empty，载荷从 max -> min
    W_p4 = linspace(W_payload_list(end), W_payload_list(1), n_points);
    W_f4 = W_fuel_empty * ones(size(W_p4));
    [W4, X4, ~] = calc_cg(W_f4, W_p4);

    % 合并并去除首尾重复点，形成闭合曲线
    X_env_m = [X1(1:end - 1), X2(1:end - 1), X3(1:end - 1), X4(1:end - 1)];
    W_env = [W1(1:end - 1), W2(1:end - 1), W3(1:end - 1), W4(1:end - 1)];

    % 应用基准点偏移，转换为 mm
    X_env_mm = (X_env_m - x_ref_offset_m) * 1000;

    %% ==================== 关键构型点 ====================
    % 根据开关计算典型构型用于标注
    % 新增：可手动指定每个点的标注位置 ha/va，不指定则自动避让
    %   ha: 'left' | 'right' | 'center'
    %   va: 'top' | 'bottom' | 'middle' | 'cap' | 'baseline'
    configs = struct();
    idx = 1;

    % 1. 空油 + 最小载
    if SHOW_PAYLOAD_MIN
        [Wt, Xt, ~] = calc_cg(W_fuel_empty, W_payload_min);
        configs(idx).name = sprintf('空油+%.0fkg载', W_payload_min);
        configs(idx).W = Wt; configs(idx).X_mm = (Xt - x_ref_offset_m) * 1000;
        configs(idx).ha = ''; configs(idx).va = ''; % 空字符串表示自动
        idx = idx + 1;
    end

    % 2. 满油 + 最小载
    if SHOW_PAYLOAD_MIN
        [Wt, Xt, ~] = calc_cg(W_fuel_full, W_payload_min);
        configs(idx).name = sprintf('满油+%.0fkg载', W_payload_min);
        configs(idx).W = Wt; configs(idx).X_mm = (Xt - x_ref_offset_m) * 1000;
        configs(idx).ha = ''; configs(idx).va = '';
        idx = idx + 1;
    end

    % 3. 满油 + 标准载
    if SHOW_PAYLOAD_STD
        [Wt, Xt, ~] = calc_cg(W_fuel_full, W_payload_std);
        configs(idx).name = '满油+标准载';
        configs(idx).W = Wt; configs(idx).X_mm = (Xt - x_ref_offset_m) * 1000;
        configs(idx).ha = ''; configs(idx).va = '';
        idx = idx + 1;
    end

    % 4. 满油 + 最大载
    if SHOW_PAYLOAD_MAX
        [Wt, Xt, ~] = calc_cg(W_fuel_full, W_payload_max);
        configs(idx).name = '满油+最大载';
        configs(idx).W = Wt; configs(idx).X_mm = (Xt - x_ref_offset_m) * 1000;
        configs(idx).ha = ''; configs(idx).va = '';
        idx = idx + 1;
    end

    % 5. 空油 + 最大载
    if SHOW_PAYLOAD_MAX
        [Wt, Xt, ~] = calc_cg(W_fuel_empty, W_payload_max);
        configs(idx).name = '空油+最大载';
        configs(idx).W = Wt; configs(idx).X_mm = (Xt - x_ref_offset_m) * 1000;
        configs(idx).ha = ''; configs(idx).va = '';
        idx = idx + 1;
    end

    % 6. 空油 + 标准载
    if SHOW_PAYLOAD_STD
        [Wt, Xt, ~] = calc_cg(W_fuel_empty, W_payload_std);
        configs(idx).name = '空油+标准载';
        configs(idx).W = Wt; configs(idx).X_mm = (Xt - x_ref_offset_m) * 1000;
        configs(idx).ha = ''; configs(idx).va = '';
        idx = idx + 1;
    end

    % 打印关键构型到命令行
    fprintf('\n========== 关键构型 ==========\n');

    for i = 1:length(configs)
        fprintf('%-12s  W = %6.1f kg,  X = %7.2f mm\n', ...
            configs(i).name, configs(i).W, configs(i).X_mm);
    end

    %% ==================== 绘图 ====================
    figure('Color', 'w', 'Position', [200 150 850 550]);
    hold on;

    % 填充包线内部（可选）
    if FILL_ENVELOPE
        fill(X_env_mm, W_env, [0.9 0.9 0.9], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end

    % 绘制包线主边界
    h_env = plot([X_env_mm, X_env_mm(1)], [W_env, W_env(1)], ...
        'k-', 'LineWidth', line_width);

    % 绘制关键构型点
    if SHOW_PT_CONFIGS

        for i = 1:length(configs)
            plot(configs(i).X_mm, configs(i).W, 'ko', ...
                'MarkerFaceColor', 'w', 'MarkerSize', marker_size, 'LineWidth', 1.2);
        end

    end

    % 添加关键构型标注（自动避让，支持手动覆盖）
    if SHOW_TEXT_CONFIGS

        for i = 1:length(configs)
            % 默认偏移量
            dx = 1; dy = 1;

            % 若未手动指定，则自动判断标注方位
            if isempty(configs(i).ha)

                if configs(i).X_mm < mean(X_env_mm)
                    ha = 'right'; dx = -dx;
                else
                    ha = 'left';
                end

            else
                ha = configs(i).ha;
                if strcmp(ha, 'right'), dx = -dx; end
            end

            if isempty(configs(i).va)

                if configs(i).W > mean(W_env)
                    va = 'bottom';
                else
                    va = 'top'; dy = -dy;
                end

            else
                va = configs(i).va;
                if strcmp(va, 'top'), dy = -dy; end
            end

            text(configs(i).X_mm + dx, configs(i).W + dy, ...
                sprintf('  %s\n  %.1f kg / %.1f mm', ...
                configs(i).name, configs(i).W, configs(i).X_mm), ...
                'HorizontalAlignment', ha, 'VerticalAlignment', va, ...
                'FontSize', 9, 'Color', [0.15 0.15 0.15]);
        end

    end

    % 坐标轴与网格
    xlabel('重心位置（mm）', 'FontSize', font_size, 'FontWeight', 'bold');
    ylabel('重量（kg）', 'FontSize', font_size, 'FontWeight', 'bold');
    % title('示例飞行器重量-重心包线', 'FontSize', font_size + 2, 'FontWeight', 'bold');

    if SHOW_GRID
        grid on;
        set(gca, 'GridLineStyle', '-', 'GridAlpha', 0.25, 'MinorGridLineStyle', ':');
    end

    box on;
    set(gca, 'FontSize', font_size - 1, 'LineWidth', 1);

    % 设置合适的坐标范围（留边距）
    x_margin = (max(X_env_mm) - min(X_env_mm)) * 0.12;
    y_margin = (max(W_env) - min(W_env)) * 0.10;
    xlim([min(X_env_mm) - x_margin, max(X_env_mm) + x_margin]);
    xticks(floor(min(X_env_mm) / 26) * 26:26:ceil(max(X_env_mm) / 26) * 26);
    ylim([min(W_env) - y_margin, max(W_env) + y_margin]);
    yticks(floor(min(W_env) / 4) * 4:4:ceil(max(W_env) / 4) * 4);

    % 添加图例说明
    h_legend = legend(h_env, '重量-重心包线', 'Location', 'northwest', 'FontSize', 10);

    % 图例位置手动微调（归一化坐标 [left bottom width height]）
    % 设 EN_CUSTOM_LEGEND_POS = 1 以覆盖默认 'Location'
    EN_CUSTOM_LEGEND_POS = 1; % =1 启用自定义图例位置, =0 使用默认
    legend_pos = [0.15 0.8 0.18 0.05]; % [左 下 宽 高]，归一化单位

    if EN_CUSTOM_LEGEND_POS
        set(h_legend, 'Units', 'normalized', 'Position', legend_pos);
    end

    hold off;

end
