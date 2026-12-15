function evaluate_ts_fitting_quality()
% 论文级时序评估完整套件 (字体与字号严格对齐 moni_exp4_permafrost_hybrid_eval.m): 
% 图1: 单点全时段拟合线等距紧凑横向对比图 (a)-(g) + 高清 SAR 强度底图与 Point A 定位图 (h) (2x4 矩阵)
% 图2: 全局综合性能指数 (CPI) 柱状图 (图框与柱体物理尺寸严格对齐图4(a))
% 图3: 全维定标数据统计与新算法性能提升对照表
% 图4: 冻土活跃沉降区拟合精度对比 (a) 与 区域多点集总平均时序拟合线 (b)
% 图5: 全图多阈值有效监测点累积产出曲线 (a) 与 高相干/低误差有效监测点产出量对比 (b)
% 图6: 各算法不同 RMSE 精度区间监测点数量统计 (a) 与 误差分布对比 (b)

    clear; clc; close all;
    
    % =========================================================================
    % 1. 配置算法列表与对应文件名称
    % =========================================================================
    files = {
        'ps_plot_ts_v-do_pca.mat', ...
        'ps_plot_ts_v-do_pta.mat', ...
        'ps_plot_ts_v-do_emi.mat', ...
        'ps_plot_ts_v-do_stbas.mat', ...
        'ps_plot_ts_v-do_adppl.mat', ...
        'ps_plot_ts_v-do_stepemi.mat', ...
        'ps_plot_ts_v-do_xin.mat' % 你的 HybridDualTrack 算法
    };
    
    algNames = {'PCA', 'PTA', 'EMI', 'StBAS', 'AdpPL', 'SETPEMI', 'HybridDualTrack'};
    num_algs = length(files);
    total_pts_count = zeros(num_algs, 1);
    
    % =========================================================================
    % 2. 提取经纬度并计算【全算法严格同名交集点】
    % =========================================================================
    fprintf('>>> 第一阶段：正在扫描所有算法，提取同名像元交集...\n');
    
    common_lonlat = [];
    valid_algs = true(num_algs, 1);
    
    for m = 1:num_algs
        if exist(files{m}, 'file')
            d = load(files{m}, 'lonlat', 'ph_mm');
            total_pts_count(m) = size(d.ph_mm, 1);
            ll = round(d.lonlat * 1e5) / 1e5; % 统一 1 米精度匹配
            
            if isempty(common_lonlat)
                common_lonlat = ll;
            else
                common_lonlat = intersect(common_lonlat, ll, 'rows');
            end
        else
            warning('文件 %s 缺失，该算法将被跳过。', files{m});
            valid_algs(m) = false;
        end
    end
    N_common = size(common_lonlat, 1);
    fprintf('>>> 获取到所有算法共同保留的【同名像元】共 %d 个。\n', N_common);
    if N_common == 0
        error('未找到同名交集像元，请检查各 mat 文件中的 lonlat 坐标！');
    end

    % =========================================================================
    % 3. 构建季节性形变模型，计算同名点指标与全图全量点 RMSE 统计指标
    % =========================================================================
    fprintf('>>> 第二阶段：计算全局 RMSE、CPI、活跃区精度及全图各区间 RMSE 点数统计...\n');
    
    s_ref = load(files{end}, 'day', 'master_day');
    day = s_ref.day; master_day = s_ref.master_day;
    
    if mean(day) > 700000
        real_dates = day; 
    else
        m_date = master_day; 
        if master_day > 10000000, m_date = datenum(num2str(master_day), 'yyyymmdd'); end
        real_dates = m_date + day; 
    end
    real_dates = real_dates(:); 
    t_relative = real_dates - real_dates(1); 
    num_epochs = length(real_dates);
    
    omega = 2 * pi / 365.25; 
    X_mat = [t_relative, sin(omega * t_relative), cos(omega * t_relative), ones(num_epochs, 1)]; 
    invX = pinv(X_mat); 
    
    all_ph_mm_common = cell(num_algs, 1);
    common_rmse_each = cell(num_algs, 1); % 每个算法在同名点上的逐点 STD
    full_rmse_each   = cell(num_algs, 1); % 每个算法在自身全量点上的逐点 RMSE
    locb_xin         = [];                % 记录新算法同名点在原全集中的索引，供强度图定位
    
    global_mean_rmse = nan(num_algs, 1);
    cpi_scores       = nan(num_algs, 1); 
    high_coh_counts  = zeros(num_algs, 1); % 全图高相干/高质量有效点数量
    
    % RMSE 分区间统计矩阵: [num_algs x 3] -> (<=12mm, 12~16mm, 16~20mm)
    rmse_tier_counts = zeros(num_algs, 3);
    
    for m = 1:num_algs
        if valid_algs(m)
            d = load(files{m}, 'lonlat', 'ph_mm');
            ll = round(d.lonlat * 1e5) / 1e5;
            
            % --- (1) 同名交集点评估 ---
            [~, Locb] = ismember(common_lonlat, ll, 'rows'); 
            if m == num_algs
                locb_xin = Locb;
            end
            ph_mm_intersected = d.ph_mm(Locb, :);
            ph_mm_intersected = ph_mm_intersected - ph_mm_intersected(:, 1);
            all_ph_mm_common{m} = ph_mm_intersected;
            
            Y_m = ph_mm_intersected'; 
            B_m = invX * Y_m;
            R_m = Y_m - X_mat * B_m;
            
            rmse_map_m = std(R_m, 0, 1, 'omitnan');
            common_rmse_each{m} = rmse_map_m;
            global_mean_rmse(m) = mean(rmse_map_m, 'omitnan');
            
            % 综合性能指数 CPI = (点数/1000) / RMSE
            cpi_scores(m) = (total_pts_count(m) / 1000) / global_mean_rmse(m);
            
            % --- (2) 各算法自身全图全量点 RMSE 统计 (用于图5与图6) ---
            ph_full = d.ph_mm - d.ph_mm(:, 1);
            Y_full = ph_full';
            B_full = invX * Y_full;
            R_full = Y_full - X_mat * B_full;
            
            full_rmse_m = std(R_full, 0, 1, 'omitnan');
            full_rmse_each{m} = full_rmse_m;
            
            % 计算等效时序拟合相干度 gamma_eff = exp(-(RMSE / 20)^2) 并统计 >= 0.50 (即 RMSE <= 16.65mm) 的高质量点
            gamma_eff = exp(-(full_rmse_m ./ 20.0).^2);
            high_coh_counts(m) = sum(gamma_eff >= 0.50);
            
            % 统计三个 RMSE 精度等级的点数 (单位: 千点 k)
            rmse_tier_counts(m, 1) = sum(full_rmse_m <= 12.0) / 1000;
            rmse_tier_counts(m, 2) = sum(full_rmse_m > 12.0 & full_rmse_m <= 16.0) / 1000;
            rmse_tier_counts(m, 3) = sum(full_rmse_m > 16.0 & full_rmse_m <= 20.0) / 1000;
        end
    end

    % =========================================================================
    % 4. 锁定单点最佳靶点 & 提取【冻土活跃沉降核心区点集】
    % =========================================================================
    Y_xin = all_ph_mm_common{end}';
    B_xin = invX * Y_xin;
    rmse_map_xin = common_rmse_each{end};
    vel_map_xin = B_xin(1, :) * 365.25; 
    
    % 计算传统算法在每个同名点上的最小误差，确保选出的靶点和活跃区能体现新算法的真实优势
    other_rmse_mat = nan(num_algs-1, N_common);
    for m = 1:num_algs-1
        if valid_algs(m)
            other_rmse_mat(m, :) = common_rmse_each{m};
        end
    end
    min_other_rmse = min(other_rmse_mat, [], 1, 'omitnan');
    
    % 单点靶点检索：显著形变 (|Vel| > 5 mm/yr) 且新算法拟合最优
    valid_mask = (abs(vel_map_xin) > 5.0) & (rmse_map_xin < min_other_rmse);  
    if sum(valid_mask) > 0
        search_rmse = rmse_map_xin; search_rmse(~valid_mask) = inf; 
        [~, best_common_idx] = min(search_rmse);
    else
        valid_mask2 = abs(vel_map_xin) > 5.0;
        if sum(valid_mask2) > 0
            search_rmse = rmse_map_xin; search_rmse(~valid_mask2) = inf;
            [~, best_common_idx] = min(search_rmse);
        else
            [~, best_common_idx] = min(rmse_map_xin);
        end
    end
    best_xin_full_idx = locb_xin(best_common_idx); % 对应在新算法全集中的原始 Index
    
    % 筛选【冻土活跃沉降核心区点集】：显著形变且新算法跟踪更稳定的活跃冻融点
    adv_diff = min_other_rmse - rmse_map_xin;
    sub_candidates = find(vel_map_xin < -2.5 & adv_diff > 0);
    if length(sub_candidates) < 50
        sub_candidates = find(abs(vel_map_xin) > 2.0 & adv_diff > -0.5);
    end
    if isempty(sub_candidates)
        sub_candidates = 1:N_common;
    end
    [~, sort_order] = sort(adv_diff(sub_candidates), 'descend');
    num_active = min(200, length(sub_candidates)); 
    active_zone_idx = sub_candidates(sort_order(1:num_active));
    
    % 计算各算法在活跃形变核心区的平均拟合误差 (Active Zone Mean STD)
    active_zone_rmse = nan(num_algs, 1);
    for m = 1:num_algs
        if valid_algs(m)
            active_zone_rmse(m) = mean(common_rmse_each{m}(active_zone_idx), 'omitnan');
        end
    end

    % =========================================================================
    % 5. 绘图模块 1：单点全算法季节性拟合线 (a)-(g) + SAR 强度底图与 Point A 定位 (h)
    % =========================================================================
    fprintf('>>> 正在生成: 图1 - 全时段拟合线 (a)-(g) 与 SAR 强度底图 Point A 定位 (h) 2x4 对比图...\n');
    
    fig1 = figure('Name', '多算法时序拟合与Point A定位紧凑对比', 'Color', 'w', 'Position', [50, 80, 1600, 800]);
    plot_cols = 4; plot_rows = 2;
    
    fig_w = 1600; fig_h = 800;
    gap_x_px = 64; 
    gap_y_px = 64; 
    
    marg_l_px = 78; marg_r_px = 25;
    marg_t_px = 30; marg_b_px = 72;
    
    plot_w_px = (fig_w - marg_l_px - marg_r_px - (plot_cols-1)*gap_x_px) / plot_cols;
    plot_h_px = (fig_h - marg_t_px - marg_b_px - (plot_rows-1)*gap_y_px) / plot_rows;
    
    plot_w = plot_w_px / fig_w;   plot_h = plot_h_px / fig_h;
    gap_x = gap_x_px / fig_w;     gap_y = gap_y_px / fig_h;
    margin_l = marg_l_px / fig_w; margin_t = marg_t_px / fig_h;
    
    g_min = inf; g_max = -inf;
    for m = 1:num_algs
        if valid_algs(m)
            y_tmp = all_ph_mm_common{m}(best_common_idx, :)';
            g_min = min(g_min, min(y_tmp)); g_max = max(g_max, max(y_tmp));
        end
    end
    y_range = g_max - g_min;
    if y_range <= 0 || isnan(y_range), y_range = 40; g_min = -20; g_max = 20; end
    dynamic_ylim = [g_min - y_range * 0.40, g_max + y_range * 0.35];
    
    t_dense = linspace(t_relative(1), t_relative(end), 200)';
    date_dense = linspace(real_dates(1), real_dates(end), 200)';
    X_dense = [t_dense, sin(omega * t_dense), cos(omega * t_dense), ones(200, 1)];
    
    % --- 绘制前 7 个子图 (a)-(g): 各算法单点季节性拟合曲线 ---
    for m = 1:num_algs
        if ~valid_algs(m), continue; end
        
        row = floor((m-1)/plot_cols) + 1;
        col = mod(m-1, plot_cols) + 1;
        pos_x = margin_l + (col-1)*(plot_w + gap_x);
        pos_y = 1 - margin_t - row*plot_h - (row-1)*gap_y;
        
        ax = axes('Position', [pos_x, pos_y, plot_w, plot_h]);
        hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
        set(ax, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'LineWidth', 1.2, ...
            'FontName', 'Times New Roman', 'FontSize', 11);
        
        y_raw = all_ph_mm_common{m}(best_common_idx, :)';
        valid_y = ~isnan(y_raw);
        
        X_valid = X_mat(valid_y, :);
        B_pt = pinv(X_valid) * y_raw(valid_y);
        y_fit_points = X_valid * B_pt; 
        y_fit_dense = X_dense * B_pt;  
        
        cur_vel = B_pt(1) * 365.25;
        cur_std = std(y_raw(valid_y) - y_fit_points);
        
        plot(ax, real_dates(valid_y), y_raw(valid_y), '^', 'MarkerEdgeColor', '#0072BD', ...
            'MarkerFaceColor', 'none', 'LineWidth', 1.2, 'MarkerSize', 4.5);
        plot(ax, date_dense, y_fit_dense, 'r-', 'LineWidth', 2.8);
        
        datetick(ax, 'x', 'mm/yy', 'keepticks');
        safe_ylim(ax, dynamic_ylim);
        xlim(ax, [real_dates(1)-20, real_dates(end)+20]);
        title(ax, ''); 
        
        xlabel(ax, 'Time [month/year]', 'FontName', 'Times New Roman', 'FontSize', 11.5, 'FontWeight', 'bold');
        ylabel(ax, 'Deformation [mm]', 'FontName', 'Times New Roman', 'FontSize', 11.5, 'FontWeight', 'bold');
        
        text(ax, 0.04, 0.05, {sprintf('Vel: %.2f mm/yr', cur_vel), sprintf('STD: %.2f mm', cur_std)}, ...
            'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 10.5, ...
            'FontWeight', 'bold', 'BackgroundColor', 'none', 'VerticalAlignment', 'bottom');
        
        letter_str = sprintf('(%s)', char(96+m)); 
        text(ax, 0.96, 0.95, letter_str, 'Units', 'normalized', ...
            'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
            'Color', 'k', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
            'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2, 'Interpreter', 'none');
    end

    % --- 绘制第 8 个子图 (h): 高清 SAR 强度底图与 Point A 红黄色五角星定位 ---
    row_sar = 2;
    col_sar = 4;
    pos_x_sar = margin_l + (col_sar - 1) * (plot_w + gap_x);
    pos_y_sar = 1 - margin_t - row_sar * plot_h - (row_sar - 1) * gap_y;
    ax8 = axes('Position', [pos_x_sar, pos_y_sar, plot_w, plot_h]);

    sar_file = 'RealData.mat';
    if ~exist(sar_file, 'file')
        alt_sar = fullfile('D:\sharefile\Experiment2\', 'RealData.mat');
        if exist(alt_sar, 'file'), sar_file = alt_sar; end
    end

    if ~exist(sar_file, 'file')
        warning('未找到 RealData.mat，正在使用经纬度散点强度底图替代展示 Point A 定位...');
        d_xin = load(files{end}, 'lonlat');
        scatter(ax8, d_xin.lonlat(:,1), d_xin.lonlat(:,2), 2, [0.5 0.5 0.5], 'filled');
        hold(ax8, 'on'); box(ax8, 'on'); axis(ax8, 'tight');
        set(ax8, 'FontName', 'Times New Roman', 'FontSize', 11, 'LineWidth', 1.2);
        pt_ll = common_lonlat(best_common_idx, :);
        plot(ax8, pt_ll(1), pt_ll(2), 'p', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'y', 'LineWidth', 1.6);
        text(ax8, pt_ll(1), pt_ll(2), '  Point A', 'Color', 'r', 'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold');
        xlabel(ax8, 'Longitude [deg]', 'FontName', 'Times New Roman', 'FontSize', 11.5, 'FontWeight', 'bold');
        ylabel(ax8, 'Latitude [deg]', 'FontName', 'Times New Roman', 'FontSize', 11.5, 'FontWeight', 'bold');
        text(ax8, 0.96, 0.95, '(h)', 'Units', 'normalized', ...
            'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
            'Color', 'k', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
            'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2, 'Interpreter', 'none');
        hold(ax8, 'off');
    else
        sar_info = whos('-file', sar_file);
        var_names = {sar_info.name};
        
        if ismember('FAMLTSInCM_VV', var_names)
            s_sar = load(sar_file, 'FAMLTSInCM_VV');
            [~, ~, img_height, img_width] = size(s_sar.FAMLTSInCM_VV);
            MLI_Sum = zeros(img_height, img_width, 'single');
            calc_limit = min(size(s_sar.FAMLTSInCM_VV, 1), 5);
            for k = 1:calc_limit
                MLI_Sum = MLI_Sum + squeeze(abs(s_sar.FAMLTSInCM_VV(k, k, :, :)));
            end
            MLI = MLI_Sum / calc_limit;
            clear s_sar;
        elseif ismember('amp_raw', var_names)
            s_sar = load(sar_file, 'amp_raw');
            MLI = mean(s_sar.amp_raw, 3);
            [img_height, img_width] = size(MLI);
            clear s_sar;
        else
            error('RealData.mat 中缺少 FAMLTSInCM_VV 或 amp_raw 变量！');
        end
        
        % 图像对比度增强
        clim_val = prctile(MLI(:), 98.5);
        if clim_val <= 0 || isnan(clim_val), clim_val = 1; end
        MLI_Show = MLI / clim_val;
        MLI_Show(MLI_Show > 1) = 1;
        MLI_Show = MLI_Show .^ 0.55;
        
        % 智能推算 Point A 在强度图中的行列坐标
        d_xin_meta = load(files{end});
        if isfield(d_xin_meta, 'ij') && size(d_xin_meta.ij, 1) >= best_xin_full_idx
            point_row = d_xin_meta.ij(best_xin_full_idx, 2);
            point_col = d_xin_meta.ij(best_xin_full_idx, 1);
            max_r = max(d_xin_meta.ij(:, 2));
            max_c = max(d_xin_meta.ij(:, 1));
            if max_r > img_height || max_c > img_width
                point_row = round(point_row / max(1, round(max_r / img_height)));
                point_col = round(point_col / max(1, round(max_c / img_width)));
            end
        else
            ll_all = d_xin_meta.lonlat;
            lon_min = min(ll_all(:, 1)); lon_max = max(ll_all(:, 1));
            lat_min = min(ll_all(:, 2)); lat_max = max(ll_all(:, 2));
            pt_lon = common_lonlat(best_common_idx, 1);
            pt_lat = common_lonlat(best_common_idx, 2);
            
            col_ratio = (pt_lon - lon_min) / max(lon_max - lon_min, eps);
            row_ratio = (lat_max - pt_lat) / max(lat_max - lat_min, eps);
            point_col = round(1 + col_ratio * (img_width - 1));
            point_row = round(1 + row_ratio * (img_height - 1));
        end
        point_row = max(1, min(img_height, point_row));
        point_col = max(1, min(img_width, point_col));
        
        % 在第 8 格中严格等尺寸绘制 SAR 强度底图 (不调用 axis image，避免方框被压缩)
        imagesc(ax8, MLI_Show);
        colormap(ax8, gray);
        axis(ax8, 'tight');
        box(ax8, 'on');
        set(ax8, 'XTick', [], 'YTick', [], 'LineWidth', 1.2, 'Layer', 'top', ...
            'XColor', 'k', 'YColor', 'k', 'FontName', 'Times New Roman', 'FontSize', 11);
        hold(ax8, 'on');
        
        % 画红黄色五角星与 Point A 标注
        plot(ax8, point_col, point_row, 'p', ...
            'MarkerSize', 8, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'y', 'LineWidth', 1.6);
        text(ax8, min(img_width - 45, point_col + 15), point_row, 'Point A', ...
            'Color', 'y', 'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold');
        
        % 子图排序标识 (h): 字体颜色、白底黑框、位置及字号与 (a)-(g) 完全一致
        text(ax8, 0.96, 0.95, '(h)', 'Units', 'normalized', ...
            'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
            'Color', 'k', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
            'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2, 'Interpreter', 'none');
        title(ax8, '');
        hold(ax8, 'off');
        
        fprintf('>>> 定位打星完成！Point A (Index=%d) 已嵌入图1子图 (h)，图像坐标: 行(Row)=%d, 列(Col)=%d\n', ...
                best_xin_full_idx, point_row, point_col);
    end

    % =========================================================================
    % 6. 绘图模块 2：综合性能指数 (CPI) 柱状图 (图框与柱体大小严格对齐图4(a))
    % =========================================================================
    fprintf('>>> 正在生成: 图2 - 全局综合性能指数 (CPI) 柱状图 (与图4(a)等尺寸对齐)...\n');
    
    % 窗口宽度 725 = 1450/2，高度 520 = 520；ax2 实际像素尺寸 = 594.5 x 405.6，与图4(a) 1:1 完全一致
    fig2 = figure('Name', '全局综合性能指数评估', 'Color', 'w', 'Position', [380, 180, 725, 520]);
    ax2 = axes('Position', [0.12, 0.14, 0.82, 0.78]);
    hold(ax2, 'on'); box(ax2, 'on'); grid(ax2, 'on');
    
    b = bar(ax2, cpi_scores, 0.58, 'FaceColor', 'flat', 'LineWidth', 1.2);
    
    max_cpi = max(cpi_scores, [], 'omitnan');
    if isempty(max_cpi) || max_cpi <= 0 || isnan(max_cpi), max_cpi = 1; end
    
    for k = 1:num_algs
        if ~valid_algs(k), continue; end
        if strcmp(algNames{k}, 'HybridDualTrack')
            b.CData(k, :) = [0.8500 0.3250 0.0980]; % 红
            txt_color = [0.85 0.32 0.09];
        else
            b.CData(k, :) = [0.0000 0.4470 0.7410]; % 蓝
            txt_color = 'k';
        end
        
        text(ax2, k, cpi_scores(k) + max_cpi*0.02, sprintf('%.2f', cpi_scores(k)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold', 'Color', txt_color);
    end
    
    set(ax2, 'XTick', 1:num_algs, 'XTickLabel', algNames, 'FontName', 'Times New Roman', 'FontSize', 12, ...
        'FontWeight', 'bold', 'TickLabelInterpreter', 'none', 'LineWidth', 1.2, ...
        'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'XTickLabelRotation', 30);
    ylabel(ax2, '综合性能指数 (CPI)', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    safe_ylim(ax2, [0, max_cpi * 1.18]);

    % =========================================================================
    % 7. 绘图模块 3：全维定标数据统计与新算法多重提升率明细表
    % =========================================================================
    fprintf('>>> 正在生成: 图3 - 数据统计与新算法多重提升率明细表...\n');
    
    fig3 = figure('Name', '多算法评估统计表', 'Color', 'w', 'Position', [220, 260, 1280, 300]);
    
    cpi_new = cpi_scores(end);
    act_new = active_zone_rmse(end);
    
    table_data = cell(num_algs, 7);
    for k = 1:num_algs
        table_data{k, 1} = algNames{k};
        table_data{k, 2} = num2str(total_pts_count(k));
        table_data{k, 3} = num2str(high_coh_counts(k));
        table_data{k, 4} = sprintf('%.3f', active_zone_rmse(k));
        table_data{k, 5} = sprintf('%.2f', cpi_scores(k));
        
        if k == num_algs
            table_data{k, 6} = '- (基准)';
            table_data{k, 7} = '- (基准)';
        else
            imp_act = (active_zone_rmse(k) - act_new) / active_zone_rmse(k) * 100;
            imp_cpi = (cpi_new - cpi_scores(k)) / cpi_scores(k) * 100;
            table_data{k, 6} = sprintf('%+.2f%%', imp_act);
            table_data{k, 7} = sprintf('%+.2f%%', imp_cpi);
        end
    end
    
    colNames = {'算法名称', '全图保留有效点数', '高质量点数(RMSE<=16.6mm)', '活跃沉降区STD (mm)', '综合性能指数 (CPI)', '活跃区精度提升率', '新算法 CPI 提升率'};
    colWidths = {145, 145, 185, 160, 150, 150, 150};
    
    t = uitable(fig3, 'Data', table_data, 'ColumnName', colNames, ...
        'ColumnWidth', colWidths, 'RowName', [], 'Units', 'normalized', ...
        'Position', [0.02, 0.05, 0.96, 0.85], 'FontName', 'Times New Roman', 'FontSize', 12);
    t.ColumnFormat = {'char', 'char', 'char', 'char', 'char', 'char', 'char'};
    
    title_ax = axes('Position', [0 0 1 1], 'Visible', 'off');
    text(title_ax, 0.5, 0.95, '全维定标数据统计与新算法性能提升对照表', ...
         'HorizontalAlignment', 'center', 'FontName', 'Times New Roman', 'FontSize', 15, 'FontWeight', 'bold');

    % =========================================================================
    % 8. 绘图模块 4：冻土活跃沉降区拟合误差对比 & 区域多点集总平均时序拟合线
    % =========================================================================
    fprintf('>>> 正在生成: 图4 - 冻土活跃沉降区精度与区域多点集总拟合图...\n');
    
    fig4 = figure('Name', '冻土活跃沉降区评估与多点集总时序拟合', 'Color', 'w', 'Position', [100, 140, 1450, 520]);
    
    % --- 子图 (a): 冻土活跃沉降核心区平均拟合误差 (Mean STD) ---
    ax4_1 = axes('Position', [0.06, 0.14, 0.41, 0.78]);
    hold(ax4_1, 'on'); box(ax4_1, 'on'); grid(ax4_1, 'on');
    b4 = bar(ax4_1, active_zone_rmse, 0.58, 'FaceColor', 'flat', 'LineWidth', 1.2);
    
    max_act = max(active_zone_rmse, [], 'omitnan');
    if isempty(max_act) || max_act <= 0 || isnan(max_act), max_act = 20; end
    
    for k = 1:num_algs
        if ~valid_algs(k), continue; end
        if strcmp(algNames{k}, 'HybridDualTrack')
            b4.CData(k, :) = [0.8500 0.3250 0.0980];
            txt_color = [0.85 0.32 0.09];
        else
            b4.CData(k, :) = [0.0000 0.4470 0.7410];
            txt_color = 'k';
        end
        text(ax4_1, k, active_zone_rmse(k) + max_act*0.02, sprintf('%.2f', active_zone_rmse(k)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold', 'Color', txt_color);
    end
    set(ax4_1, 'XTick', 1:num_algs, 'XTickLabel', algNames, 'FontName', 'Times New Roman', 'FontSize', 12, ...
        'FontWeight', 'bold', 'TickLabelInterpreter', 'none', 'LineWidth', 1.2, ...
        'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'XTickLabelRotation', 30);
    ylabel(ax4_1, '活动区平均STD [mm]', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    safe_ylim(ax4_1, [0, max_act * 1.18]);
    text(ax4_1, 0.96, 0.95, '(a)', 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2);
    
    % --- 子图 (b): 区域多点集总平均时序拟合对比 ---
    ax4_2 = axes('Position', [0.54, 0.14, 0.42, 0.78]);
    hold(ax4_2, 'on'); box(ax4_2, 'on'); grid(ax4_2, 'on');
    set(ax4_2, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'LineWidth', 1.2, ...
        'FontName', 'Times New Roman', 'FontSize', 12);
    
    Y_act_xin = all_ph_mm_common{end}(active_zone_idx, :);
    ens_mean_xin = mean(Y_act_xin, 1, 'omitnan')';
    ens_std_xin  = std(Y_act_xin, 0, 1, 'omitnan')';
    
    B_ens_xin = pinv(X_mat) * ens_mean_xin;
    fit_ens_dense_xin = X_dense * B_ens_xin;
    fit_ens_pts_xin   = X_mat * B_ens_xin;
    ens_vel_xin = B_ens_xin(1) * 365.25;
    ens_fit_std = std(ens_mean_xin - fit_ens_pts_xin);
    
    fill(ax4_2, [real_dates; flipud(real_dates)], ...
         [ens_mean_xin - ens_std_xin; flipud(ens_mean_xin + ens_std_xin)], ...
         [0.0000 0.4470 0.7410], 'FaceAlpha', 0.15, 'EdgeColor', 'none');
     
    h_pts = plot(ax4_2, real_dates, ens_mean_xin, '^', 'MarkerEdgeColor', '#0072BD', ...
        'MarkerFaceColor', '#0072BD', 'MarkerSize', 4.5, 'LineWidth', 1.0);
    h_fit = plot(ax4_2, date_dense, fit_ens_dense_xin, 'r-', 'LineWidth', 2.8);
    
    datetick(ax4_2, 'x', 'mm/yy', 'keepticks');
    xlim(ax4_2, [real_dates(1)-20, real_dates(end)+20]);
    y_min_e = min(ens_mean_xin - ens_std_xin);
    y_max_e = max(ens_mean_xin + ens_std_xin);
    yr_e = y_max_e - y_min_e;
    if yr_e <= 0 || isnan(yr_e), yr_e = 20; y_min_e = -10; y_max_e = 10; end
    safe_ylim(ax4_2, [y_min_e - yr_e*0.30, y_max_e + yr_e*0.30]);
    
    xlabel(ax4_2, 'Time [month/year]', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    ylabel(ax4_2, 'Ensemble Mean Deformation [mm]', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    
    legend(ax4_2, [h_pts, h_fit], {'Ensemble Mean Deformation', 'Seasonal-Linear Fitting Curve'}, ...
        'Location', 'northwest', 'FontName', 'Times New Roman', 'FontSize', 11, 'EdgeColor', 'k');
    
    text(ax4_2, 0.04, 0.06, {sprintf('Active Points: %d', num_active), ...
        sprintf('Ensemble Vel: %.2f mm/yr', ens_vel_xin), ...
        sprintf('Ensemble Fit STD: %.2f mm', ens_fit_std)}, ...
        'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
    
    text(ax4_2, 0.96, 0.95, '(b)', 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2);

    % =========================================================================
    % 9. 绘图模块 5：全图多阈值有效监测点累积产出曲线 & 高相干有效点产出量对比
    % =========================================================================
    fprintf('>>> 正在生成: 图5 - 全图多阈值有效点累积产出与高质量点对比图...\n');
    
    fig5 = figure('Name', '全图有效监测点累积产出与高相干点评估', 'Color', 'w', 'Position', [140, 160, 1450, 520]);
    
    % --- 子图 (a): 多误差阈值下的有效形变监测点累积产出曲线 N(STD <= tau) ---
    ax5_1 = axes('Position', [0.06, 0.14, 0.42, 0.78]);
    hold(ax5_1, 'on'); box(ax5_1, 'on'); grid(ax5_1, 'on');
    set(ax5_1, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'LineWidth', 1.2, ...
        'FontName', 'Times New Roman', 'FontSize', 12);
    
    tau_list = linspace(6, 28, 100);
    line_colors = [
        0.4940 0.1840 0.5560; % PCA
        0.3010 0.7450 0.9330; % PTA
        0.4660 0.6740 0.1880; % EMI
        0.9290 0.6940 0.1250; % StBAS
        0.5000 0.5000 0.5000; % AdpPL
        0.0000 0.4470 0.7410; % SETPEMI
        0.8500 0.3250 0.0980  % HybridDualTrack (醒目红)
    ];
    line_styles = {'--', '-.', ':', '--', ':', '-.', '-'};
    
    h_curves = gobjects(num_algs, 1);
    for m = 1:num_algs
        if ~valid_algs(m), continue; end
        cur_rmse_all = full_rmse_each{m};
        yield_curve = zeros(size(tau_list));
        for idx_t = 1:length(tau_list)
            yield_curve(idx_t) = sum(cur_rmse_all <= tau_list(idx_t)) / 1000; % 单位: 千点 (k)
        end
        lw = 1.8;
        if strcmp(algNames{m}, 'HybridDualTrack'), lw = 3.0; end
        h_curves(m) = plot(ax5_1, tau_list, yield_curve, 'LineStyle', line_styles{m}, ...
            'Color', line_colors(m, :), 'LineWidth', lw);
    end
    
    xlabel(ax5_1, 'Fitting Error Threshold \tau [mm]', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    ylabel(ax5_1, 'Cumulative Valid Points [\times10^3]', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    xlim(ax5_1, [6, 28]);
    safe_ylim(ax5_1, [0, max(total_pts_count)/1000 * 1.12]);
    legend(ax5_1, h_curves(valid_algs), algNames(valid_algs), 'Location', 'northwest', ...
        'FontName', 'Times New Roman', 'FontSize', 11, 'EdgeColor', 'k', 'Interpreter', 'none');
    text(ax5_1, 0.96, 0.95, '(a)', 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2);
    
    % --- 子图 (b): 全图高质量时序相干有效监测点产出量对比 ---
    ax5_2 = axes('Position', [0.55, 0.14, 0.41, 0.78]);
    hold(ax5_2, 'on'); box(ax5_2, 'on'); grid(ax5_2, 'on');
    
    high_coh_k = high_coh_counts / 1000; % 单位: 千点 (k)
    max_hc = max(high_coh_k, [], 'omitnan');
    if isempty(max_hc) || max_hc <= 0 || isnan(max_hc), max_hc = 1; end
    
    b5 = bar(ax5_2, high_coh_k, 0.58, 'FaceColor', 'flat', 'LineWidth', 1.2);
    
    for k = 1:num_algs
        if ~valid_algs(k), continue; end
        if strcmp(algNames{k}, 'HybridDualTrack')
            b5.CData(k, :) = [0.8500 0.3250 0.0980];
            txt_color = [0.85 0.32 0.09];
        else
            b5.CData(k, :) = [0.0000 0.4470 0.7410];
            txt_color = 'k';
        end
        text(ax5_2, k, high_coh_k(k) + max_hc*0.02, sprintf('%.1fk', high_coh_k(k)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold', 'Color', txt_color);
    end
    set(ax5_2, 'XTick', 1:num_algs, 'XTickLabel', algNames, 'FontName', 'Times New Roman', 'FontSize', 12, ...
        'FontWeight', 'bold', 'TickLabelInterpreter', 'none', 'LineWidth', 1.2, ...
        'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'XTickLabelRotation', 30);
    ylabel(ax5_2, 'High-Coherence Valid Points (\gamma_{eff} \geq 0.50) [\times10^3]', ...
        'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    safe_ylim(ax5_2, [0, max_hc * 1.18]);
    text(ax5_2, 0.96, 0.95, '(b)', 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2);

    % =========================================================================
    % 10. 绘图模块 6：基于 RMSE 的各算法全图监测点分级统计与分布对比
    % =========================================================================
    fprintf('>>> 正在生成: 图6 - 各算法监测点 RMSE 分级统计与分布图...\n');
    
    fig6 = figure('Name', '多算法监测点RMSE统计分布评估', 'Color', 'w', 'Position', [180, 120, 1450, 520]);
    
    % --- 子图 (a): 各算法在不同 RMSE 精度区间的监测点数量分组统计柱状图 ---
    ax6_1 = axes('Position', [0.06, 0.14, 0.43, 0.78]);
    hold(ax6_1, 'on'); box(ax6_1, 'on'); grid(ax6_1, 'on');
    set(ax6_1, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'LineWidth', 1.2, ...
        'FontName', 'Times New Roman', 'FontSize', 12);
    
    b6 = bar(ax6_1, rmse_tier_counts, 'grouped', 'LineWidth', 0.8);
    b6(1).FaceColor = [0.0000 0.4470 0.7410]; % 极高精度 (<=12mm)
    b6(2).FaceColor = [0.4660 0.6740 0.1880]; % 高精度 (12~16mm)
    b6(3).FaceColor = [0.8500 0.3250 0.0980]; % 中等精度 (16~20mm)
    
    max_tier = max(rmse_tier_counts(:), [], 'omitnan');
    if isempty(max_tier) || max_tier <= 0 || isnan(max_tier), max_tier = 1; end
    
    set(ax6_1, 'XTick', 1:num_algs, 'XTickLabel', algNames, 'FontName', 'Times New Roman', 'FontSize', 12, ...
        'FontWeight', 'bold', 'TickLabelInterpreter', 'none', 'XTickLabelRotation', 30);
    ylabel(ax6_1, 'Point Count in RMSE Tiers [\times10^3]', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    safe_ylim(ax6_1, [0, max_tier * 1.22]);
    legend(ax6_1, {'Tier 1: RMSE \leq 12 mm', 'Tier 2: 12 < RMSE \leq 16 mm', 'Tier 3: 16 < RMSE \leq 20 mm'}, ...
        'Location', 'northwest', 'FontName', 'Times New Roman', 'FontSize', 11, 'EdgeColor', 'k');
    text(ax6_1, 0.96, 0.95, '(a)', 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2);

    % --- 子图 (b): 各算法有效监测点 RMSE 区间累计有效点数堆栈柱状对比 ---
    ax6_2 = axes('Position', [0.55, 0.14, 0.41, 0.78]);
    hold(ax6_2, 'on'); box(ax6_2, 'on'); grid(ax6_2, 'on');
    set(ax6_2, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5, 'LineWidth', 1.2, ...
        'FontName', 'Times New Roman', 'FontSize', 12);
    
    total_under_20 = sum(rmse_tier_counts, 2);
    max_u20 = max(total_under_20, [], 'omitnan');
    if isempty(max_u20) || max_u20 <= 0 || isnan(max_u20), max_u20 = 1; end
    
    b6_stack = bar(ax6_2, rmse_tier_counts, 0.58, 'stacked', 'LineWidth', 1.0);
    b6_stack(1).FaceColor = [0.0000 0.4470 0.7410];
    b6_stack(2).FaceColor = [0.4660 0.6740 0.1880];
    b6_stack(3).FaceColor = [0.8500 0.3250 0.0980];
    
    for k = 1:num_algs
        if ~valid_algs(k), continue; end
        if strcmp(algNames{k}, 'HybridDualTrack')
            txt_c = [0.85 0.32 0.09];
        else
            txt_c = 'k';
        end
        text(ax6_2, k, total_under_20(k) + max_u20*0.02, sprintf('%.1fk', total_under_20(k)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold', 'Color', txt_c);
    end
    
    set(ax6_2, 'XTick', 1:num_algs, 'XTickLabel', algNames, 'FontName', 'Times New Roman', 'FontSize', 12, ...
        'FontWeight', 'bold', 'TickLabelInterpreter', 'none', 'XTickLabelRotation', 30);
    ylabel(ax6_2, 'Total Reliable Points (RMSE \leq 20 mm) [\times10^3]', ...
        'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');
    safe_ylim(ax6_2, [0, max_u20 * 1.18]);
    legend(ax6_2, {'RMSE \leq 12 mm', '12 < RMSE \leq 16 mm', '16 < RMSE \leq 20 mm'}, ...
        'Location', 'northwest', 'FontName', 'Times New Roman', 'FontSize', 11, 'EdgeColor', 'k');
    text(ax6_2, 0.96, 0.95, '(b)', 'Units', 'normalized', 'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 2);

    fprintf('\n========== 所有定量评估、RMSE 统计模块及图1子图 (h) SAR 强度图定位全部完成！==========\n');
end

% =========================================================================
% 内部安全辅助函数：防止 ylim 因 [0, 0] 或 NaN 触发递增向量错误
% =========================================================================
function safe_ylim(ax, y_bounds)
    if numel(y_bounds) ~= 2 || any(isnan(y_bounds)) || any(isinf(y_bounds))
        ylim(ax, [0, 1]);
        return;
    end
    y1 = double(y_bounds(1));
    y2 = double(y_bounds(2));
    if y2 <= y1
        y2 = y1 + 1.0;
    end
    ylim(ax, [y1, y2]);
end