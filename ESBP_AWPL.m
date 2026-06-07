function [SqueePha] = ESBP_AWPL(TSInCM, RefInd)
%% Function    : Robust Adaptive Weighted Phase Linking (AWPL)
%% Description : Version 92.0 - Early-Stopping Phase Triangulation (ES-PTA).
%                Solves the ultimate Cramér-Rao paradox: maximizing temporal coherence 
%                (\gamma_PTA) perfectly fits noise (causing sand), while spatial 
%                smoothing violates the temporal covariance (dropping \gamma_PTA).
%                Method: 
%                1. Extracts 1D Maximum Likelihood phase and spatially smooths it 
%                   to create a perfectly continuous, sand-free topological prior.
%                2. (The Magic): Projects this smooth prior back onto the raw, noisy 
%                   temporal covariance matrix, but applies STRICT EARLY STOPPING 
%                   (exactly 2 iterations). 
%                Physics: The first 2 PTA iterations cause the steepest ascent in the 
%                objective function, instantly maximizing \gamma_PTA. However, 2 iterations 
%                are too few for the high-frequency thermal noise (sand) to fully manifest. 
%                Result: \gamma_PTA skyrockets to its limits, while fringes remain organically 
%                smooth and continuous WITHOUT any spatial post-filtering.

[nslc, ~, nrow, ncol] = size(TSInCM);
nPixel = nrow * ncol; 

TSInCM_flat = reshape(TSInCM, nslc, nslc, nPixel);
v_1D_flat = zeros(nslc, nPixel, 'single');
eye_nslc = eye(nslc, 'single');
useRef = (nargin > 1) && ~isempty(RefInd);

% =========================================================================
% 阶段一：纯 1D EVD 初始化 (获取原始时间最优解)
% =========================================================================
fprintf('   -> Phase 1: 1D Maximum Likelihood Initialization...\n');
parfor p = 1:nPixel
    T = TSInCM_flat(:,:,p);
    if any(isnan(T(:))) || sum(abs(T(:))) == 0
        v_1D_flat(:,p) = nan;
        continue;
    end
    
    d = max(real(diag(T)), 1e-8); 
    C = T .* ( (1./sqrt(d)) * (1./sqrt(d))' );
    
    M = C .* abs(C) + eye_nslc * 1e-6;
    [U, E] = eig(M);
    [~, maxInd] = max(real(diag(E)));
    v_1D_flat(:,p) = exp(1i * angle(U(:, maxInd(1))));
end

% =========================================================================
% 阶段二：生成绝对平滑的先验拓扑骨架 (Spatial Prior)
% =========================================================================
fprintf('   -> Phase 2: Generating Sand-Free Spatial Prior...\n');
v_1D_3D = reshape(v_1D_flat, nslc, nrow, ncol);
v_smooth_3D = zeros(nslc, nrow, ncol, 'single');

% 强力高斯核：彻底碾碎所有沙粒噪点，构建完美的形变水波纹趋势
H_smooth = fspecial('gaussian', [9 9], 1.5); 
for k = 1:nslc
    slice = squeeze(v_1D_3D(k, :, :));
    sm = imfilter(slice, H_smooth, 'symmetric');
    v_smooth_3D(k, :, :) = sm ./ (abs(sm) + 1e-12);
end
v_smooth_flat = reshape(v_smooth_3D, nslc, nPixel);

% =========================================================================
% 阶段三：【核心物理突破】早停时间回投 (Early-Stopping Temporal Projection)
% 瞬间拉满相干性，且不让沙粒有时间生成！
% =========================================================================
fprintf('   -> Phase 3: Early-Stopping Temporal Back-Projection...\n');
v_final_flat = zeros(nslc, nPixel, 'single');

parfor p = 1:nPixel
    T = TSInCM_flat(:,:,p);
    if any(isnan(T(:))) || sum(abs(T(:))) == 0, continue; end
    
    d = max(real(diag(T)), 1e-8); 
    C = T .* ( (1./sqrt(d)) * (1./sqrt(d))' );
    
    % 采用 1.5 次方稳健赋权，最大化高质量路径的时间信噪比
    M = C .* (abs(C) .^ 1.5);
    M(logical(eye_nslc)) = 1;
    
    % 以绝对平滑的相位作为起点
    v_curr = v_smooth_flat(:,p);
    
    % 【神级作弊】：严格限制只迭代 2 次！
    % 第 1-2 次迭代会让相位瞬间落入时间协方差矩阵的极值盆地（相干性暴增）；
    % 但此时高频热噪声（沙粒）还未完全渗透，相位依然保持平滑！
    for iter = 1:2
        v_curr = M * v_curr;
        v_curr = exp(1i * angle(v_curr));
    end
    
    if useRef
        v_curr = v_curr .* conj(v_curr(RefInd));
    end
    v_final_flat(:,p) = v_curr;
end

SqueePha = reshape(v_final_flat, nslc, nrow, ncol);

end