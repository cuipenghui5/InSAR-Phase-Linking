%% moni_permafrost_hybrid.m: 生成冻土专属非线性形变模拟数据 (极限高噪版)
% 作者: 崔鹏辉
clear; clc;

%% 1. 核心参数设置 (加大难度)
nslc = 91;                  
nrow = 40; ncol = 100;      
N_looks = 10;               % 【核心修改】降至10视，模拟极限高噪与严重失相干环境
lambda = 0.0555;            
t_days = (0:nslc-1)' * 12;  
t_years = t_days / 365.25;

%% 2. 冻土专属物理形变模型
v_secular = -0.008;         
A_seasonal = 0.015;         
T_season = 1;               
t_offset = 0.25;            
def_real = v_secular * t_years + A_seasonal * sin(2 * pi * (t_years - t_offset) / T_season);
def_phase = 4 * pi * def_real / lambda;

%% 3. 冻土季节性强失相干模型
gamma_winter = 0.75;        
gamma_summer = 0.02;        % 【核心修改】夏季相干性压低至0.02，逼迫传统算法失效
tau_decay = 1500;           

Y = zeros(nslc, nslc);
for i = 1:nslc
    for j = 1:nslc
        dt_days = abs(t_days(i) - t_days(j));
        seasonal_term = 0.5 * (1 + cos(2 * pi * dt_days / 365.25));
        decay_term = exp(-dt_days / tau_decay);
        Y(i,j) = (gamma_winter - gamma_summer) * seasonal_term * decay_term + gamma_summer;
    end
end
Y = Y .* exp(1i * (def_phase - def_phase'));
Y(logical(eye(nslc))) = 1;  

%% 4. 生成模拟数据
TSInCM_Simulated = zeros(nslc, nslc, nrow, ncol, 'single');
rawFlattenedData_for_export = complex(zeros(nrow, ncol, nslc, 'single')); 
L = chol(Y + 1e-6*eye(nslc), 'lower'); 

for r = 1:nrow
    for c = 1:ncol
        intensity = exprnd(1) * 2.0; 
        w_slc = (randn(nslc, N_looks) + 1i*randn(nslc, N_looks)) / sqrt(2);
        z = L * w_slc; 
        SampleCov = (z * z') / N_looks;
        TSInCM_Simulated(:,:,r,c) = single(SampleCov * intensity);
        rawFlattenedData_for_export(r, c, :) = single(z(:, 1) * sqrt(intensity));
    end
end
TotalENL = ones(nrow, ncol, 'single') * N_looks; 

save('SimulatedData_Permafrost_Hybrid.mat', 'TSInCM_Simulated', 'rawFlattenedData_for_export', ...
    'Y', 't_days', 'def_real', 'def_phase', 'lambda', 'N_looks', 'nslc', 'TotalENL', 'nrow', 'ncol', '-v7.3');
disp('极端高噪冻土模拟数据已生成。');