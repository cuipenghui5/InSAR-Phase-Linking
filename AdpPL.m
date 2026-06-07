function [SqueePha,OptFactor,OptFittingErr,OptFittingCoh,SelIntfFlagCM]=AdpPL(TSInCM,TotalENL,nadj_min,nadj_max,thres_ratio)
%% Function     : Adaptive Phase Linking Method (Memory Optimized Version)
%% Input
%  TSInCM       : Filtered Time-Series Interferometric Coherency Matrices (nslc×nslc×nrow×ncol)
%  TotalENL     : Equivalent Number of Looks in Full Scene Filtered TSInCM (nrow×ncol)
%  nadj_min     : Minimum Number of Following Adjent Images in Sequential Network
%  nadj_max     : Maximum Number of Following Adjent Images in Sequential Network
%  thres_ratio  : Threshold Ratio for Coherence Homogeneity Test
%% Output 
%  SqueePha     : Squeezed Phase Estimates (nslc×nrow×ncol) from TSInCM

%% --- Estimation TSCohCM from TSInCM ---
[nslc,~,nrow,ncol]=size(TSInCM);
nPixel = nrow * ncol; % 将空间维度展平，解决 parfor 内存撑爆问题

TSCohCM_Est = ones(nslc, nslc, nrow, ncol, 'single');
for i=1:nslc
    TSIntCMii = TSInCM(i,i,:,:);
    for j=i+1:nslc
        TSIntCMjj = TSInCM(j,j,:,:);
        tempCoh = TSInCM(i,j,:,:) ./ sqrt(TSIntCMii .* TSIntCMjj);
        TSCohCM_Est(i,j,:,:) = tempCoh;
        TSCohCM_Est(j,i,:,:) = conj(tempCoh);
    end
end
clear TSInCM; % 及早释放显存/内存

% 展平为 3D 矩阵，让 parfor 实现完美的 1D 切片分配
TSCohCM_Est = reshape(TSCohCM_Est, nslc, nslc, nPixel);
TotalENL_flat = reshape(TotalENL, 1, nPixel);

%% --- Perform AdpPL method for phase linking ---
StBASMaxFlag=triu(ones(nslc,nslc),1)-triu(ones(nslc,nslc),nadj_max+1);
StBASMaxFlag=StBASMaxFlag+StBASMaxFlag'; StBASMaxFlag(logical(eye(nslc)))=1;
StBASMinFlag=triu(ones(nslc,nslc),1)-triu(ones(nslc,nslc),nadj_min+1);
StBASMinFlag=StBASMinFlag+StBASMinFlag'; StBASMinFlag(logical(eye(nslc)))=1;
IterNMax=nadj_max-nadj_min+1;

% 预分配展平后的输出变量
SqueePha_flat = zeros(nslc, nPixel, 'single');
OptFactor_flat = zeros(1, nPixel, 'single');
OptFittingErr_flat = zeros(1, nPixel, 'single');
OptFittingCoh_flat = zeros(1, nPixel, 'single');
SelIntfFlagCM_flat = false(nslc, nslc, nPixel);

% 预先计算常量避免在 parfor 中重复分配
UpSelection = triu(ones(nslc,nslc),1);
FactorSet = 2.^(1:30) * 1e-5;
numFactors = numel(FactorSet);
eye_nslc = eye(nslc, 'single');

warning('off', 'MATLAB:nearlySingularMatrix'); % 关闭近似奇异警告，防止输出满屏

parfor p = 1:nPixel
    try
        TSCohCM_EstCC = TSCohCM_Est(:,:,p);
        % 捕捉全0或NaN的异常像元直接跳过
        if any(isnan(TSCohCM_EstCC(:))) || sum(abs(TSCohCM_EstCC(:))) == 0
            SqueePha_flat(:,p) = nan;
            continue;
        end
        
        TSCohCM_EstPha = exp(1i*angle(TSCohCM_EstCC));
        TSCohCM_EstCoh = abs(TSCohCM_EstCC); 
        TSCohCM_EstCoh(logical(eye_nslc)) = 0;
        
        %% --- Homogeneity Measure-based IPSO --- 
        HomoPairFlag = ~StBASMinFlag;
        IterInd = 0;
        SelIntfFlag = zeros(nslc, nslc, 'single');
        SelIntfFlag_Final = zeros(nslc, nslc, 'single');
        SatisfSLCFlag = zeros(nslc, 1, 'single');
        ENL = TotalENL_flat(p);
        
        while IterInd <= IterNMax
            HetePairFlag = ~HomoPairFlag;
            HomoPairN = sum(HomoPairFlag==1, 2);
            TSCohCM_EstCohHomoPair = HomoPairFlag .* TSCohCM_EstCoh;
            
            AveCoh_SLC = sum(TSCohCM_EstCohHomoPair, 2) ./ max(HomoPairN, 1);
            CohCRLB_SLC = (1 - AveCoh_SLC.^2).^2 ./ (2*ENL);
            AveCohCM_SLC = repmat(AveCoh_SLC, 1, nslc); 
            AveCohCM_SLC(logical(eye_nslc)) = 0;
            
            CohVar_SLC = sum((abs(TSCohCM_EstCohHomoPair - AveCohCM_SLC.*HomoPairFlag).^2), 2) ./ max(HomoPairN-1, 1);
            CohVarRatio_SLC = CohVar_SLC ./ (CohCRLB_SLC + 1e-8); % 增加微小值防止除零

            SatisfSLCInd = (CohVarRatio_SLC < thres_ratio) & (SatisfSLCFlag == 0);
            SelIntfFlag(SatisfSLCInd,:) = HetePairFlag(SatisfSLCInd,:);
            SatisfSLCFlag(SatisfSLCInd) = 1;
            SatisfN = sum(SatisfSLCFlag);
            
            IterInd = IterInd + 1;
            if SatisfN == nslc
                break;
            else
                [~, maxInd] = max(TSCohCM_EstCohHomoPair, [], 2);
                % 优化: 替换低效的 sub2ind 为线性索引计算
                maxIndiijj = (maxInd - 1)*nslc + (1:nslc)';
                HomoPairFlag(maxIndiijj) = 0;
            end
        end
        SelIntfFlag = (SelIntfFlag + SelIntfFlag') ~= 0;

        SelIntfFlag_Final(~SatisfSLCFlag,:) = StBASMaxFlag(~SatisfSLCFlag,:);
        SelIntfFlag_Final(:,~SatisfSLCFlag) = StBASMaxFlag(:,~SatisfSLCFlag);
        SelIntfFlag_Final(logical(SatisfSLCFlag),:) = SelIntfFlag(logical(SatisfSLCFlag),:);
        SelIntfFlag_Final(:,logical(SatisfSLCFlag)) = SelIntfFlag(:,logical(SatisfSLCFlag));
        SelIntfFlag_Final = SelIntfFlag_Final | StBASMinFlag;

        % Select the maximum connected region for each SLC image
        for k = 1:nslc
            L = bwlabel(SelIntfFlag_Final(k,:), 4);
            if L(k) ~= 0
                SelIntfFlag_Final(k, L ~= L(k)) = 0;
            end
        end
        SelIntfFlag_Final = SelIntfFlag_Final & SelIntfFlag_Final';
        
        L = bwlabel(SelIntfFlag_Final ~= 0, 4);
        if L(1,1) ~= 0
            SelIntfFlag_Final(L ~= L(1,1)) = 0;
        end
        
        SelIntfFlag_Final = (StBASMinFlag | SelIntfFlag_Final) & StBASMaxFlag;
        SelIntfFlagCM_flat(:,:,p) = SelIntfFlag_Final;

        TSCohCM_SelCC = SelIntfFlag_Final .* TSCohCM_EstCC;
        TSCohCM_SelCoh = abs(TSCohCM_SelCC);
        TSCohCM_SelPha = exp(1i*angle(TSCohCM_SelCC));

        %% --- Adaptive Regularization (AdpReg) ---
        SqueePha_ESRSet = zeros(nslc, numFactors, 'single');
        FittingErrSet = zeros(numFactors, 1, 'single');
        FittingCohSet = zeros(numFactors, 1, 'single');
        
        sum_SelCoh_Up = sum(sum(TSCohCM_SelCoh .* UpSelection));
        sum_EstCoh_Up = sum(sum(TSCohCM_EstCoh .* UpSelection));

        for k = 1:numFactors
            try
                % 【关键修改】：使用 inv 代替 pinv！可以防止多线程工作进程崩溃并节省大量内存
                Reg_InvMat = inv(TSCohCM_SelCoh + FactorSet(k) * eye_nslc);
                [U, E] = eig(Reg_InvMat .* TSCohCM_SelCC);
                
                diagE = real(diag(E)); 
                [~, minInd_eig] = min(diagE);
                sq_pha = exp(1i*angle(U(:, minInd_eig(1))));
                SqueePha_ESRSet(:,k) = sq_pha;
                
                TSCohCM_EMIPha = exp(1i*angle(sq_pha * sq_pha'));
                
                if sum_SelCoh_Up > 0
                    FittingErrSet(k) = abs(sum(sum(TSCohCM_SelCoh.*UpSelection.*abs(angle(TSCohCM_SelPha.*conj(TSCohCM_EMIPha)))))) / sum_SelCoh_Up;
                else
                    FittingErrSet(k) = nan;
                end
                
                if sum_EstCoh_Up > 0
                    FittingCohSet(k) = abs(sum(sum(TSCohCM_EstCoh.*UpSelection.*TSCohCM_EstPha.*conj(TSCohCM_EMIPha)))) / sum_EstCoh_Up;
                else
                    FittingCohSet(k) = nan;
                end
            catch
                FittingErrSet(k) = nan;
                FittingCohSet(k) = nan;
                SqueePha_ESRSet(:,k) = nan;
            end
        end
        
        [min_err, minInd] = min(FittingErrSet);
        if ~isempty(minInd) && ~isnan(min_err)
            SqueePha_flat(:,p) = SqueePha_ESRSet(:, minInd(1));
            OptFactor_flat(p) = FactorSet(minInd(1));
            OptFittingErr_flat(p) = FittingErrSet(minInd(1));
            OptFittingCoh_flat(p) = FittingCohSet(minInd(1));
        else
            SqueePha_flat(:,p) = nan;
            OptFactor_flat(p) = nan;
            OptFittingErr_flat(p) = nan;
            OptFittingCoh_flat(p) = nan;
        end
    catch
        SqueePha_flat(:,p) = nan;
        OptFactor_flat(p) = nan;
        OptFittingErr_flat(p) = nan;
        OptFittingCoh_flat(p) = nan;
    end
end

warning('on', 'MATLAB:nearlySingularMatrix'); % 恢复警告提示

%% Reshape 回归原始空间维度
SqueePha = reshape(SqueePha_flat, nslc, nrow, ncol);
OptFactor = reshape(OptFactor_flat, nrow, ncol);
OptFittingErr = reshape(OptFittingErr_flat, nrow, ncol);
OptFittingCoh = reshape(OptFittingCoh_flat, nrow, ncol);
SelIntfFlagCM = reshape(SelIntfFlagCM_flat, nslc, nslc, nrow, ncol);

end