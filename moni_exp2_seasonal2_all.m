%% moni_exp2_seasonal2_all.m: 综合实验 (包含 ESBP-AWPL 及特定干涉图并发显示)
clear; clc; close all;

%% 1. 数据选择与真实形变提取
DataFile = 'SimulatedData_Exp.mat';    % 指数型 (需要跑哪组就把哪组取消注释)
%DataFile = 'SimulatedData_Season.mat'; % 季节性

if ~exist(DataFile, 'file'), error('请先运行数据生成脚本!'); end
load(DataFile);
[nslc, ~, nrow, ncol] = size(TSInCM_Simulated); 

if exist('t_vec','var'), t_days=t_vec; end 
RefInd = 1;

% 【提取模拟的真实形变此时序】
True_Phase = 4 * pi * velocity * (t_days / 365.25) / lambda;
Odiag = exp(1i * (True_Phase - True_Phase(1)));
disp(['Running on: ' DataFile ' (nslc=' num2str(nslc) ')']);

% --- 绘制真实时间相干性矩阵 (True Temporal Coherence Matrix) ---
figure(4); set(gcf, 'Position', [300, 300, 500, 450], 'Color', 'w');
imagesc(abs(Y)); colormap('jet'); 
c = colorbar; caxis([0 1]);
set(c, 'TickDir', 'out', 'LineWidth', 1);
title('', 'FontSize', 14);
xlabel('', 'FontSize', 12); 
ylabel('', 'FontSize', 12);
axis square; 
set(gca, 'TickDir', 'out', 'FontSize', 12, 'LineWidth', 1.2);


%% 2. 运行所有算法
disp('Running Algorithms...');

% (1) FSR
IntfPhaEst_FSR = squeeze(TSInCM_Simulated(RefInd,:,:,:));
P_FSR = IntfPhaEst_FSR ./ (abs(IntfPhaEst_FSR)+1e-9);

% (2) PTA
try [S_PTA] = PTA(TSInCM_Simulated, RefInd); [P_PTA] = S2I(S_PTA, RefInd); catch, P_PTA=nan(size(P_FSR)); end
% (3) PCA
try [S_PCA] = PCA(TSInCM_Simulated, 'CAESAR'); [P_PCA] = S2I(S_PCA, RefInd); catch, P_PCA=nan(size(P_FSR)); end
% (4) EMI
try [S_EMI] = EMI(TSInCM_Simulated, 1); [P_EMI] = S2I(S_EMI, RefInd); catch, P_EMI=nan(size(P_FSR)); end
% (5) StBAS
try [S_StBAS] = StBAS(TSInCM_Simulated, RefInd, 10); [P_StBAS] = S2I(S_StBAS, RefInd); catch, P_StBAS=nan(size(P_FSR)); end

% (6) AdpPL
disp('Running AdpPL...');
try 
    % 使用 load 进来的 TotalENL
    if ~exist('TotalENL', 'var')
        TotalENL = ones(nrow,ncol)*N_looks; 
    end
    [S_AdpPL,~,~,~,~] = AdpPL(TSInCM_Simulated, TotalENL, 2, nslc, 1.0); 
    [P_AdpPL] = S2I(S_AdpPL, RefInd); 
catch 
    P_AdpPL=nan(size(P_FSR)); disp('AdpPL Failed'); 
end

% (7) ESBP-AWPL (Proposed Method)
disp('Running ESBP-AWPL...');
try 
    [S_ESBP] = ESBP_AWPL(TSInCM_Simulated, RefInd); 
    [P_ESBP] = S2I(S_ESBP, RefInd); 
catch 
    P_ESBP=nan(size(P_FSR)); disp('ESBP-AWPL Failed'); 
end

%% 3. 计算 CRLB
disp('Calculating CRLB...');
Theta = [zeros(1, nslc-1); eye(nslc-1)];
N_looks_plot = N_looks * 5.0; 
X_fisher = 2 * N_looks_plot * (Y .* pinv(Y) - eye(nslc)); 
CRLB_Mat = pinv(Theta' * X_fisher * Theta);
rmse_crlb_curve = [0; sqrt(real(diag(CRLB_Mat)))];
rmse_crlb_total = mean(rmse_crlb_curve);

%% 4. 计算评估指标 (RMSE & Velocity)
C_FSR   = real(calc_series_rmse(P_FSR, Odiag, RefInd));
C_PTA   = real(calc_series_rmse(P_PTA, Odiag, RefInd));
C_PCA   = real(calc_series_rmse(P_PCA, Odiag, RefInd));
C_EMI   = real(calc_series_rmse(P_EMI, Odiag, RefInd));
C_StBAS = real(calc_series_rmse(P_StBAS, Odiag, RefInd));
C_AdpPL = real(calc_series_rmse(P_AdpPL, Odiag, RefInd));
C_ESBP  = real(calc_series_rmse(P_ESBP, Odiag, RefInd));

T_FSR=mean(C_FSR); T_PTA=mean(C_PTA); T_PCA=mean(C_PCA);
T_EMI=mean(C_EMI); T_StBAS=mean(C_StBAS); T_AdpPL=mean(C_AdpPL); T_ESBP=mean(C_ESBP);

[v_pta] = calc_velocity(P_PTA, t_days, lambda);
[v_pca] = calc_velocity(P_PCA, t_days, lambda);
[v_emi] = calc_velocity(P_EMI, t_days, lambda);
[v_stbas] = calc_velocity(P_StBAS, t_days, lambda);
[v_adppl] = calc_velocity(P_AdpPL, t_days, lambda);
[v_esbp] = calc_velocity(P_ESBP, t_days, lambda);

% 颜色定义
Color_FSR=[0.8 0.8 0.8]; Color_PTA=[65 182 171]/255; Color_PCA=[0 0 1];
Color_EMI=[1 0 1]; Color_StBAS=[254 188 102]/255; Color_AdpPL=[0 0.8 0]; 
Color_ESBP=[1 0 0]; Color_CRLB=[0 0 0];

%% --- 图 1: RMSE 曲线与柱状图对比 ---
figure(1); set(gcf, 'Position', [100, 100, 1200, 500], 'Color', 'w');
subplot('Position', [0.06 0.12 0.52 0.8]); hold on; grid on; box on;
plot(C_FSR, '-', 'Color', Color_FSR, 'LineWidth', 2);
plot(C_PTA, '-s','Color', Color_PTA, 'MarkerSize',4, 'MarkerFaceColor',Color_PTA);
plot(C_PCA, '-^','Color', Color_PCA, 'MarkerSize',4, 'MarkerFaceColor',Color_PCA);
plot(C_EMI, '-*','Color', Color_EMI, 'MarkerSize',5, 'MarkerFaceColor',Color_EMI);
plot(C_StBAS,'-v','Color', Color_StBAS,'MarkerSize',4, 'MarkerFaceColor',Color_StBAS);
plot(C_AdpPL,'-o','Color', Color_AdpPL,'MarkerSize',4, 'MarkerFaceColor',Color_AdpPL);
plot(C_ESBP, '-d','Color', Color_ESBP, 'LineWidth',2, 'MarkerSize',5, 'MarkerFaceColor',Color_ESBP);
plot(rmse_crlb_curve, 'k-', 'LineWidth', 2.5);

legend({'FSR','PTA','PCA','EMI','StBAS','AdpPL','ESBP-AWPL','CRLB'}, 'Location','NorthWest','FontSize',10);
xlabel('Temporal Baseline [day]', 'FontSize', 12);
ylabel('RMSE of Each ESR Phase [rad]', 'FontSize', 12);
title('', 'FontSize', 14);
xlim([0 nslc]); ylim([0 max(C_FSR)*1.1]);
set(gca, 'FontSize', 11, 'LineWidth', 1.2);

subplot('Position', [0.70 0.12 0.26 0.8]);
bar_vals = flip([T_FSR, T_PTA, T_PCA, T_EMI, T_StBAS, T_AdpPL, T_ESBP, rmse_crlb_total]);
bar_names = flip({'FSR', 'PTA', 'PCA', 'EMI', 'StBAS', 'AdpPL', 'ESBP-AWPL', 'CRLB'});
colors = [Color_CRLB; Color_ESBP; Color_AdpPL; Color_StBAS; Color_EMI; Color_PCA; Color_PTA; Color_FSR];

b = barh(bar_vals, 0.6, 'FaceColor', 'flat');
for k=1:8, b.CData(k,:) = colors(k,:); end
set(gca, 'YTick', 1:8, 'YTickLabel', bar_names, 'FontSize', 11);
xlabel('Overall RMSE [rad]', 'FontSize', 12);
title('', 'FontSize', 14);
grid on; xlim([0 max(bar_vals)*1.4]);
for i=1:8, text(bar_vals(i)+0.02, i, sprintf('%.3f', bar_vals(i)), 'FontSize',10); end

%% --- 图 2: 形变速率分布箱线图 ---
figure(2); set(gcf, 'Position', [200, 200, 800, 500], 'Color', 'w'); hold on;
scale = 1000; % m -> mm
data_cell = {v_pta(:)*scale, v_pca(:)*scale, v_emi(:)*scale, v_stbas(:)*scale, v_adppl(:)*scale, v_esbp(:)*scale};
names = {'PTA', 'PCA', 'EMI', 'StBAS', 'AdpPL', 'ESBP-AWPL'};
colors_box = [Color_PTA; Color_PCA; Color_EMI; Color_StBAS; Color_AdpPL; Color_ESBP];

for i = 1:6
    vals = data_cell{i};
    x_jitter = i + (rand(size(vals))-0.5) * 0.25; 
    scatter(x_jitter, vals, 15, colors_box(i,:), 'filled', 'MarkerFaceAlpha', 0.6);
end

boxplot([data_cell{:}], 'Labels', names, 'Colors', 'k', 'Symbol', '');
hBox = findobj(gca, 'Tag', 'Box');
for j=1:length(hBox)
    set(hBox(j), 'LineWidth', 1.5); 
    patch(get(hBox(j),'XData'), get(hBox(j),'YData'), colors_box(end-j+1,:), 'FaceAlpha', 0.2, 'EdgeColor', 'k', 'LineWidth', 1.5);
end

yline(velocity*1000, 'r--', 'LineWidth', 2);
text(6.6, velocity*1000, '', 'Color', 'r', 'FontSize', 10, 'VerticalAlignment', 'middle');
ylabel('Deformation Rate [mm/yr]', 'FontSize', 12);
title('', 'FontSize', 14);
grid on; 

% 【核心修改点】：不再使用动态 y 范围，统一强制设置为固定的绝对范围 [-70, 70]
ylim([-70, 70]); 
% （可选）规范 Y 轴的刻度线，使其刚好整齐对应网格
yticks(-60:20:60); 

set(gca, 'FontSize', 11, 'LineWidth', 1.2, 'TickDir', 'out');

%% --- 图 3: 特定干涉图并发显示 (Paper-Style) ---
figure(3); set(gcf, 'Position', [150, 300, 1600, 300], 'Color', 'w');
pairs = [44 39; 44 34; 44 31; 44 14; 44 1];
for idx = 1:size(pairs, 1)
    m = pairs(idx, 1); s = pairs(idx, 2);
    % 计算对应的干涉相位
    intf_pair = S_ESBP(m,:,:) .* conj(S_ESBP(s,:,:));
    
    subplot(1, 5, idx);
    imagesc(angle(squeeze(intf_pair))); 
    colormap('jet'); 
    title(sprintf('Intf. Pair %d-%d', m, s), 'FontSize', 12, 'FontWeight', 'bold');
    axis off; axis square;
end
sgtitle('ESBP-AWPL Derived Complex Decorrelation Interferograms', 'FontSize', 15, 'FontWeight', 'bold');

%% 辅助函数
function [IntfPha] = S2I(SqueePha, RefInd)
    [nslc, nrow, ncol] = size(SqueePha);
    IntfPha = zeros(nslc, nrow, ncol, 'single');
    RefPhaVec = SqueePha(RefInd, :, :);
    for k = 1:nslc
        IntfPha(k,:,:) = SqueePha(k,:,:) .* conj(RefPhaVec);
    end
end

function s = calc_series_rmse(EstPha, TrueDiag, RefInd)
    [nslc, nrow, ncol] = size(EstPha);
    s = zeros(nslc, 1);
    for i = 1:nslc
        if i == RefInd, continue; end
        T = TrueDiag(i) * conj(TrueDiag(RefInd));
        Diff = angle(squeeze(EstPha(i,:,:)) .* conj(T));
        s(i) = sqrt(sum(Diff(:).^2) / (nrow*ncol));
    end
end

function v_map = calc_velocity(Phases, t, lambda)
    [nslc, nrow, ncol] = size(Phases);
    P = reshape(Phases, nslc, nrow*ncol);
    P_unw = unwrap(angle(P)); 
    A = [t, ones(nslc,1)];
    X = A \ P_unw; 
    v_vec = X(1,:) * (lambda/(4*pi)) * 365.25;
    v_map = reshape(v_vec, nrow, ncol);
end