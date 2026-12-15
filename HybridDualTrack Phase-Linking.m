function run_ultimate_permafrost_pipeline_shp()
% 论文级创新架构: 非对称双重解耦时域路由 (Asymmetric Dual-Decoupled Routing)
% 核心创新: 5x5增强协方差+EMI(短基线保真) 联合 7x7增强协方差+PCA(长基线抗噪)

    clear; clc;
    
    % =========================================================================
    % 1. 环境与参数配置
    % =========================================================================
    workDir = 'D:\sharefile\Experiment2\';
    rslcDir = fullfile(workDir, 'rslc');  
    simDir  = fullfile(workDir, 'sim'); 
    
    cfg.slcTab = fullfile(workDir, 'rslc_tab.txt');
    cfg.outDir = fullfile(workDir, 'stamps_ifg_export_shp_hybrid'); 
    cfg.endian = 'ieee-be';
    
    raw_width  = 3500;  
    raw_lines  = 1000;  
    
    % [极速降维] 提取 DS 泥土背景
    looks_rg   = 7;     
    looks_az   = 2;     
    
    cfg.masterIndex = 41;    
    
    % --- [智能路由分发阈值] ---
    cfg.fusionThreshold = 15; % 时差 <= 15 景进入短基线 EMI 引擎
    cfg.seqBatchSize = 15;   
    
    % --- [非对称协方差增强参数] ---
    cfg.shortCovWin = 5;      
    cfg.longCovWin  = 7;      
    cfg.pcaSeqWin   = 9;      
    
    % --- [铁路双轨保护] PS 点白名单阈值 ---
    cfg.psAdiThresh = 0.50;  
    cfg.psAmpPrctile = 97;   
    
    % --- SHP 协方差估计参数 ---
    cfg.shp.enable = true;   
    cfg.shp.winAz  = 11;     
    cfg.shp.winRg  = 11;
    cfg.shp.alpha  = 0.05;   
    cfg.shp.minShp = 25;     
    
    cfg.blockRows = 250;     
    cfg.blockCols = 1750;    
    
    if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end

    % =========================================================================
    % 2. 读取 SLC 列表与预分配
    % =========================================================================
    slc = readGammaSlcTab(cfg.slcTab);
    nAll = numel(slc);
    MasterDate = slc(cfg.masterIndex).dateText;
    
    ml_lines = floor(raw_lines / looks_az);
    ml_width = floor(raw_width / looks_rg);
    
    fprintf('共加载 %d 景 SLC，主影像为第 %d 景 (%s)。\n', nAll, cfg.masterIndex, MasterDate);
    fprintf('启动巅峰创新: 非对称解耦时域子网路由 + PS双轨分离...\n');

    reconstructedComplex_for_export = complex(zeros(raw_lines, raw_width, nAll, 'single'), zeros(raw_lines, raw_width, nAll, 'single'));
    rawFlattenedData_for_export = complex(zeros(raw_lines, raw_width, nAll, 'single'), zeros(raw_lines, raw_width, nAll, 'single'));

    % =========================================================================
    % 3. 切块循环处理
    % =========================================================================
    rowRanges = blockRanges(1, raw_lines, cfg.blockRows);
    colRanges = blockRanges(1, raw_width, cfg.blockCols);
    
    for ir = 1:size(rowRanges, 1)
        for ic = 1:size(colRanges, 1)
            rr_raw = rowRanges(ir, :); 
            cc_raw = colRanges(ic, :);
            bRows_raw = rr_raw(2) - rr_raw(1) + 1;
            bCols_raw = cc_raw(2) - cc_raw(1) + 1;
            
            fprintf('Processing RAW Block: Row %d:%d, Col %d:%d...\n', rr_raw(1), rr_raw(2), cc_raw(1), cc_raw(2));
            
            raw_master = readSlcBlock(slc(cfg.masterIndex).slcPath, raw_width, rr_raw, cc_raw, cfg.endian);
            Master_Pha = exp(1i * angle(raw_master));
            
            raw_block_stack = complex(zeros(bRows_raw, bCols_raw, nAll, 'single'), zeros(bRows_raw, bCols_raw, nAll, 'single'));
            for i = 1:nAll
                raw_slc = readSlcBlock(slc(i).slcPath, raw_width, rr_raw, cc_raw, cfg.endian);
                raw_slc = raw_slc .* conj(Master_Pha); 
                
                if i ~= cfg.masterIndex
                    simName1 = sprintf('%s_%s.sim', MasterDate, slc(i).dateText);
                    simName2 = sprintf('%s_%s.sim', slc(i).dateText, MasterDate);
                    simPath = fullfile(simDir, simName1);
                    if ~isfile(simPath), simPath = fullfile(simDir, simName2); end
                    if isfile(simPath)
                        sim_data = readSlcBlockReal(simPath, raw_width, rr_raw, cc_raw, cfg.endian);
                        raw_slc = raw_slc .* exp(-1i * sim_data);
                    end
                end
                raw_block_stack(:, :, i) = raw_slc;
            end
            rawFlattenedData_for_export(rr_raw(1):rr_raw(2), cc_raw(1):cc_raw(2), :) = raw_block_stack;
            
            amp_raw = abs(raw_block_stack);
            mean_amp = mean(amp_raw, 3);
            std_amp = std(amp_raw, 0, 3);
            ADI = std_amp ./ max(mean_amp, eps);
            
            amp_threshold = prctile(mean_amp(:), cfg.psAmpPrctile);
            ps_mask = (ADI < cfg.psAdiThresh) | (mean_amp > amp_threshold); 
            
            bRows_ml = floor(bRows_raw / looks_az);
            bCols_ml = floor(bCols_raw / looks_rg);
            z_ml_block = complex(zeros(bRows_ml, bCols_ml, nAll, 'single'), zeros(bRows_ml, bCols_ml, nAll, 'single'));
            
            kernel = ones(looks_az, looks_rg, 'single') / (looks_az * looks_rg);
            for i = 1:nAll
                smoothed = conv2(raw_block_stack(:,:,i), kernel, 'valid');
                z_ml_block(:,:,i) = smoothed(1:looks_az:end, 1:looks_rg:end);
            end
            
            c_block_orig = estimateLocalCovariance(z_ml_block, cfg);
            
            % 1. 短基线增强协方差 (5x5)
            c_block_aug_short = c_block_orig;
            smoothK_short = ones(cfg.shortCovWin, cfg.shortCovWin, 'single') / (cfg.shortCovWin^2);
            for ii = 1:nAll
                for jj = ii:nAll
                    sm_c = conv2(squeeze(c_block_orig(ii,jj,:,:)), smoothK_short, 'same');
                    c_block_aug_short(ii,jj,:,:) = sm_c;
                    if ii ~= jj, c_block_aug_short(jj,ii,:,:) = conj(sm_c); end
                end
            end
            
            % 2. 长基线增强协方差 (7x7)
            c_block_aug_long = c_block_orig;
            smoothK_long = ones(cfg.longCovWin, cfg.longCovWin, 'single') / (cfg.longCovWin^2);
            for ii = 1:nAll
                for jj = ii:nAll
                    sm_c = conv2(squeeze(c_block_orig(ii,jj,:,:)), smoothK_long, 'same');
                    c_block_aug_long(ii,jj,:,:) = sm_c;
                    if ii ~= jj, c_block_aug_long(jj,ii,:,:) = conj(sm_c); end
                end
            end
            
            % 引擎 A (短基线): EMI 求解器 + 双向序贯 
            s_short_ml = phaseLink_Bidirectional_EMI(z_ml_block, cfg, c_block_aug_short);
            
            % 引擎 B (长基线): PCA 求解器 + 前向序贯 
            s_long_ml = phaseLink_Forward_PCA(z_ml_block, cfg, c_block_aug_long);
            
            % 智能阈值路由无缝缝合
            s_hybrid_ml = complex(zeros(bRows_ml, bCols_ml, nAll, 'single'));
            for k = 1:nAll
                if abs(k - cfg.masterIndex) <= cfg.fusionThreshold
                    s_hybrid_ml(:,:,k) = s_short_ml(:,:,k);  
                else
                    s_hybrid_ml(:,:,k) = s_long_ml(:,:,k);     
                end
            end
            
            % 降维域微平滑，彻底消除颗粒感
            smooth_kernel_final = ones(3, 3, 'single') / 9; 
            for k = 1:nAll
                cpx_ml_k = s_hybrid_ml(:, :, k);
                cpx_ml_k_smooth = conv2(cpx_ml_k, smooth_kernel_final, 'same');
                
                cpx_raw_k = imresize(cpx_ml_k_smooth, [bRows_raw, bCols_raw], 'bicubic');
                linked_phase_k_raw = angle(cpx_raw_k);
                
                final_cpx_k = amp_raw(:, :, k) .* exp(1i * linked_phase_k_raw);
                
                raw_cpx_k = raw_block_stack(:, :, k);
                final_cpx_k(ps_mask) = raw_cpx_k(ps_mask);
                
                reconstructedComplex_for_export(rr_raw(1):rr_raw(2), cc_raw(1):cc_raw(2), k) = final_cpx_k;
            end
        end
    end
    
    fprintf('\n=== 数据流完成，开始导出全分辨率差分干涉图 ===\n');
    masterCpx = reconstructedComplex_for_export(:, :, cfg.masterIndex);
    cMasterPhase = exp(1i * angle(masterCpx));
    
    count = 0;
    for k = 1:nAll
        if k == cfg.masterIndex, continue; end
        slaveCpx = reconstructedComplex_for_export(:, :, k);
        cSlavePhase = exp(1i * angle(slaveCpx));
        
        cIfg = cMasterPhase .* conj(cSlavePhase); 
        
        safe_date = slc(k).dateText;
        if strcmp(safe_date, 'Unknown'), safe_date = sprintf('IDX%04d', k); end
        outPath = fullfile(cfg.outDir, sprintf('%s_%s.diff', MasterDate, safe_date));
        
        fid = fopen(outPath, 'w', cfg.endian);
        if fid > 0
            temp = zeros(2, raw_lines * raw_width, 'single');
            temp(1, :) = real(cIfg(:).');
            temp(2, :) = imag(cIfg(:).');
            fwrite(fid, temp, 'float32');
            fclose(fid);
            count = count + 1;
        end
    end
    fprintf('成功导出 %d 个 StaMPS 差分干涉对至: %s\n', count, cfg.outDir);
    
    rawMatFile = fullfile(cfg.outDir, 'RawFlattenedData.mat');
    reconMatFile = fullfile(cfg.outDir, 'ReconstructedPhaseData.mat');
    
    fprintf('\n正在保存高分辨率对比矩阵...\n');
    save(rawMatFile, 'rawFlattenedData_for_export', 'raw_lines', 'raw_width', 'nAll', '-v7.3');
    reconstructedPhase_for_export = reconstructedComplex_for_export;
    save(reconMatFile, 'reconstructedPhase_for_export', 'raw_lines', 'raw_width', 'nAll', '-v7.3');
    
    fprintf('所有处理与导出流程全部完成！\n');
end

function s_linked = phaseLink_Bidirectional_EMI(z_ml, cfg, c_block)
    [ny, nx, nAll] = size(z_ml);
    s_linked = complex(zeros(ny, nx, nAll, 'single'));
    masterIdx = cfg.masterIndex;
    
    half_batch = floor(cfg.seqBatchSize / 2);
    start_idx = max(1, masterIdx - half_batch);
    end_idx = min(nAll, masterIdx + half_batch);
    batch_idx = start_idx:end_idx;
    n_batch = length(batch_idx);
    
    z_batch = z_ml(:,:,batch_idx);
    c_batch = c_block(batch_idx, batch_idx, :, :); 
    
    [s_batch, eig_vecs] = solve_EMI_Correct(c_batch); 
    s_batch = permute(s_batch, [2, 3, 1]);
    eig_vecs = permute(eig_vecs, [2, 3, 1]);
    
    local_master = find(batch_idx == masterIdx);
    ref_phase = s_batch(:,:,local_master);
    for i = 1:n_batch
        s_linked(:,:,batch_idx(i)) = s_batch(:,:,i) .* conj(ref_phase);
    end
    
    Datum_Base = complex(zeros(ny, nx, 'single'));
    for i = 1:n_batch
        Datum_Base = Datum_Base + z_batch(:,:,i) .* conj(eig_vecs(:,:,i));
    end
    Datum_Base = Datum_Base ./ sqrt(n_batch);
    
    kernel = ones(5, 5, 'single') / 25; 
    
    Datum_F = Datum_Base;
    for k = end_idx+1 : nAll
        z_cur = z_ml(:,:,k);
        cross_smooth = conv2(Datum_F .* conj(z_cur), kernel, 'same');
        rel_phase = exp(-1i * angle(cross_smooth)); 
        s_linked(:,:,k) = rel_phase; 
        weight = k - start_idx + 1;
        Datum_F = (Datum_F * sqrt(weight-1) + z_cur .* conj(rel_phase)) ./ sqrt(weight);
    end
    
    Datum_B = Datum_Base;
    for k = start_idx-1 : -1 : 1
        z_cur = z_ml(:,:,k);
        cross_smooth = conv2(Datum_B .* conj(z_cur), kernel, 'same');
        rel_phase = exp(-1i * angle(cross_smooth)); 
        s_linked(:,:,k) = rel_phase; 
        weight = end_idx - k + 1;
        Datum_B = (Datum_B * sqrt(weight-1) + z_cur .* conj(rel_phase)) ./ sqrt(weight);
    end
    
    master_phase = s_linked(:,:,masterIdx);
    for k = 1:nAll
        s_linked(:,:,k) = s_linked(:,:,k) .* conj(master_phase);
    end
end

function s_linked = phaseLink_Forward_PCA(z_ml, cfg, c_block)
    [ny, nx, nAll] = size(z_ml);
    s_linked = complex(zeros(ny, nx, nAll, 'single'));
    
    batch = min(cfg.seqBatchSize, nAll);
    batch_idx = 1:batch;
    z_batch = z_ml(:,:,batch_idx);
    c_batch = c_block(batch_idx, batch_idx, :, :); 
    
    [s_batch, eig_vecs] = solve_PCA(c_batch); 
    s_batch = permute(s_batch, [2, 3, 1]);
    eig_vecs = permute(eig_vecs, [2, 3, 1]);
    
    for i = 1:batch
        s_linked(:,:,i) = s_batch(:,:,i);
    end
    
    Datum = complex(zeros(ny, nx, 'single'));
    for i = 1:batch
        Datum = Datum + z_batch(:,:,i) .* conj(eig_vecs(:,:,i));
    end
    Datum = Datum ./ sqrt(batch);
    
    kernel = ones(cfg.pcaSeqWin, cfg.pcaSeqWin, 'single') / (cfg.pcaSeqWin^2); 
    
    for k = batch+1 : nAll
        z_cur = z_ml(:,:,k);
        cross_smooth = conv2(Datum .* conj(z_cur), kernel, 'same');
        rel_phase = exp(-1i * angle(cross_smooth)); 
        s_linked(:,:,k) = rel_phase; 
        Datum = (Datum * sqrt(k-1) + z_cur .* conj(rel_phase)) ./ sqrt(k);
    end
    
    master_phase = s_linked(:,:,cfg.masterIndex);
    for k = 1:nAll
        s_linked(:,:,k) = s_linked(:,:,k) .* conj(master_phase);
    end
end

function [s_opt, u_opt] = solve_EMI_Correct(c)
    [n, ~, ny, nx] = size(c); nPix = ny * nx;
    cFlat = reshape(c, n, n, nPix);
    sFlat = complex(zeros(n, nPix, 'single'));
    uFlat = complex(zeros(n, nPix, 'single'));
    for p = 1:nPix
        covMat = cFlat(:, :, p);
        if any(~isfinite(real(covMat(:)))), continue; end
        d = max(real(diag(covMat)), eps('single'));
        invStd = 1 ./ sqrt(d);
        r = covMat .* (invStd * invStd.');
        r = (r + r') / 2; r(1:n+1:end) = 1;
        try
            r_damped = r + 1e-3 * eye(n); 
            invAbsR = pinv(double(abs(r_damped)));
            m = invAbsR * double(r_damped);
            [V, E] = eig(m); 
            [~, minInd] = min(real(diag(E))); 
            v_opt = V(:, minInd(1)); 
            sFlat(:, p) = exp(1i * angle(v_opt));
            uFlat(:, p) = v_opt; 
        catch
            sFlat(:, p) = ones(n, 1);
            uFlat(:, p) = ones(n, 1) / sqrt(n);
        end
    end
    s_opt = reshape(sFlat, n, ny, nx);
    u_opt = reshape(uFlat, n, ny, nx);
end

function [s_opt, u_opt] = solve_PCA(c)
    [n, ~, ny, nx] = size(c); nPix = ny * nx;
    cFlat = reshape(c, n, n, nPix);
    sFlat = complex(zeros(n, nPix, 'single'));
    uFlat = complex(zeros(n, nPix, 'single'));
    for p = 1:nPix
        covMat = cFlat(:, :, p);
        if any(~isfinite(real(covMat(:)))), continue; end
        d = max(real(diag(covMat)), eps('single'));
        invStd = 1 ./ sqrt(d);
        r = covMat .* (invStd * invStd.');
        r = (r + r') / 2; r(1:n+1:end) = 1;
        try
            [V, E] = eig(double(r));
            [~, maxInd] = max(real(diag(E))); 
            v_opt = V(:, maxInd(1)); 
            sFlat(:, p) = exp(1i * angle(v_opt));
            uFlat(:, p) = v_opt;
        catch
            sFlat(:, p) = ones(n, 1);
            uFlat(:, p) = ones(n, 1) / sqrt(n);
        end
    end
    s_opt = reshape(sFlat, n, ny, nx);
    u_opt = reshape(uFlat, n, ny, nx);
end

function c = estimateLocalCovariance(z, cfg)
    [ny, nx, n] = size(z);
    c = complex(zeros(n, n, ny, nx, 'single'), zeros(n, n, ny, nx, 'single'));
    winAz = cfg.shp.winAz; winRg = cfg.shp.winRg;
    halfAz = floor(winAz/2); halfRg = floor(winRg/2);
    minShp = min(cfg.shp.minShp, winAz * winRg);
    alphaFactor = 2 * cfg.shp.alpha * 2.5; 
    meanAmp = mean(abs(z), 3);
    padAmp = padarray(meanAmp, [halfAz, halfRg], 'replicate');
    padZ = padarray(z, [halfAz, halfRg, 0], 'replicate');
    [padNy, ~, ~] = size(padZ);
    [X, Y] = meshgrid(1:nx, 1:ny);
    Xc = X + halfRg; Yc = Y + halfAz;
    [OffsetX, OffsetY] = meshgrid(-halfRg:halfRg, -halfAz:halfAz);
    Y_all = Yc(:).' + OffsetY(:); 
    X_all = Xc(:).' + OffsetX(:); 
    win_idx_mat = Y_all + (X_all - 1) * padNy; 
    amp_win_mat = padAmp(win_idx_mat); 
    center_amp = meanAmp(:).'; 
    threshold = center_amp * alphaFactor;
    shp_mask_all = abs(amp_win_mat - center_amp) < threshold;
    valid_counts = sum(shp_mask_all, 1);
    deficient_cols = find(valid_counts < minShp);
    for p = deficient_cols
        diff_col = abs(amp_win_mat(:, p) - center_amp(p));
        [~, sort_idx] = sort(diff_col);
        shp_mask_all(:, p) = false;
        shp_mask_all(sort_idx(1:minShp), p) = true;
    end
    padZ_flat = reshape(padZ, [], n); 
    cFlat = complex(zeros(n, n, ny*nx, 'single'), zeros(n, n, ny*nx, 'single'));
    for p = 1:(ny*nx)
        cur_mask = shp_mask_all(:, p);
        valid_lin_idx = win_idx_mat(cur_mask, p);
        k_vecs = padZ_flat(valid_lin_idx, :); 
        cFlat(:, :, p) = (k_vecs' * k_vecs) ./ size(k_vecs, 1);
    end
    c = reshape(cFlat, n, n, ny, nx);
end

function data = readSlcBlock(fileName, width, rowRange, colRange, endian)
    nr = rowRange(2) - rowRange(1) + 1;
    fid = fopen(fileName, 'r', endian);
    fseek(fid, (rowRange(1)-1) * width * 8, 'bof');
    raw = fread(fid, [2 * width, nr], 'float32=>single');
    fclose(fid);
    fullRows = complex(raw(1:2:end, :), raw(2:2:end, :)).';
    data = fullRows(:, colRange(1):colRange(2));
end

function data = readSlcBlockReal(fileName, width, rowRange, colRange, endian)
    nr = rowRange(2) - rowRange(1) + 1;
    fid = fopen(fileName, 'r', endian);
    fseek(fid, (rowRange(1)-1) * width * 4, 'bof');
    raw = fread(fid, [width, nr], 'float32=>single');
    fclose(fid);
    raw = raw.';
    data = raw(:, colRange(1):colRange(2));
end

function slc = readGammaSlcTab(tabFile)
    fid = fopen(tabFile, 'r');
    [tabDir, ~, ~] = fileparts(tabFile);
    if isempty(tabDir), tabDir = pwd; end
    rows = {};
    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if ~isempty(line) && ~startsWith(line, '#')
            parts = regexp(line, '\s+', 'split');
            if numel(parts) >= 2, rows(end+1, :) = parts(1:2); end 
        end
    end
    fclose(fid);
    slc = repmat(struct('slcPath', '', 'dateText', '', 'dateNum', []), size(rows, 1), 1);
    for i = 1:size(rows, 1)
        curSlcPath = strrep(rows{i, 1}, '"', '');
        if ~isAbsolutePath(curSlcPath), curSlcPath = fullfile(tabDir, curSlcPath); end
        dateStr = regexp(curSlcPath, '(19|20)\d{6}', 'match', 'once');
        if isempty(dateStr)
            slc(i).dateText = sprintf('IDX%04d', i);
            slc(i).dateNum = i;
        else
            slc(i).dateText = dateStr;
            try slc(i).dateNum = days(datetime(dateStr, 'InputFormat', 'yyyyMMdd') - datetime(1970, 1, 1)); catch, slc(i).dateNum = i; end
        end
        slc(i).slcPath = curSlcPath;
    end
end

function tf = isAbsolutePath(inPath)
    tf = ~isempty(regexp(inPath, '^[A-Za-z]:[\\/]', 'once')) || startsWith(inPath, '\\') || startsWith(inPath, '/');
end

function ranges = blockRanges(firstValue, lastValue, blockSize)
    starts = firstValue:blockSize:lastValue;
    ranges = zeros(numel(starts), 2);
    for k = 1:numel(starts)
        ranges(k, :) = [starts(k), min(lastValue, starts(k) + blockSize - 1)];
    end
end