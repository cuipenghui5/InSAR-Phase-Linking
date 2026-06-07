function [SqueePha]=StBAS(TSInCM,RefInd,nadj)
%% Function    : Small temporal Baseline Set (StBAS) Method for Phase Linking
%% Input
%  TSInCM      : Filtered Time-Series Interferometric Coherency Matrices (nslc×nslc×nrow×ncol)
%  RefInd      : Reference Image Index Used for Estimating Initial Value of ESR Phase Stack
%  nadj        : Number of Following Adjent Images in Sequential Network
%% Output
%  SqueePha    : Squeezed Phase Estimates (nslc×nrow×ncol) from TSInCM
%% Description
%  This code implements the maximum likelihood estimation based on eigenvalue decomposition with constraint of small temporal baseline to achieve the phase linking.
%  If anyone has any questions, please email me (shen-peng@whu.edu.cn) first, and then I will reply in time.
%% Author
%  Created by Peng SHEN, Wuhan University, 2025/3/19, shen-peng@whu.edu.cn.
%  Modified by Yi LUO, Central South University, 2025/4/4.
%% Reference
%  [1] ANSARI H, DE ZAN F, BAMLER R. Sequential Estimator: Toward Efficient InSAR Time Series Analysis[J]. IEEE Transactions on Geoscience and Remote Sensing, 2017, 55(10): 5637-5652.

%% --- Estimation TSCohCM from TSInCM ---
[nslc,~,nrow,ncol]=size(TSInCM);
TSCohCM_Est=repmat(single(0),[nslc,nslc,nrow,ncol]);
for i=1:nrow
    for j=1:ncol
        TSInt=diag(TSInCM(:,:,i,j));
        TSIntCM1=TSInt*ones(1,nslc);TSIntCM2=ones(nslc,1)*TSInt.';
        TSCohCM_Est(:,:,i,j)=TSInCM(:,:,i,j)./sqrt(TSIntCM1.*TSIntCM2);
    end
end
clear TSInCM;

%% --- Perform StBAS method for phase linking ---
% Construct the sequential network based on the temporal baseline threshold
IntfSelCM=triu(ones(nslc,nslc),1)-triu(ones(nslc,nslc),nadj+1);
IntfSelCM=IntfSelCM+IntfSelCM';IntfSelCM(logical(eye(size(IntfSelCM))))=1;% interferometric pair selection matrix

SqueePha=repmat(single(0),[nslc,nrow,ncol]);
parfor i=1:nrow
    for j=1:ncol
        try
            % Small baseline constraint
            TSCohCM_EstCpx=TSCohCM_Est(:,:,i,j).*IntfSelCM;
            TSCohCM_EstCoh=abs(TSCohCM_EstCpx);
            
            % Determine a damping factor adaptively according to the positive definiteness
            [~,r] = chol(TSCohCM_EstCoh);
            e=1e-6;
            while ~(r == 0 && rank(TSCohCM_EstCoh)==nslc)
                TSCohCM_EstCoh = TSCohCM_EstCoh+eye(nslc)*e;
                [~,r] = chol(TSCohCM_EstCoh);
                e=2.0*e;
            end
            
            % Initialization for x0 using middlely single-reference interferometric phases
            TSCohCM_EstCpxOri=TSCohCM_Est(:,:,i,j);
            SM_IntfPha=TSCohCM_EstCpxOri(:,RefInd);
            IntfPhaEst0=SM_IntfPha(:,1).*conj(SM_IntfPha(1,1));
            x=exp(1i*double(angle(IntfPhaEst0)));% Initial Value of ESM Phase Stack
            x0=angle(x);
            
            % Perform the nonlinear optimization
            A=[];b=[];Aeq=[];beq=[];lb=[];ub=[];nonlcon=[];
            WeightCM=double(pinv(TSCohCM_EstCoh).*TSCohCM_EstCpx);% Weight Matrix
            % There exist four nonlinear optimization methods, including trust-region-reflective, active-set, interior-point, and sqp.
            options=optimset('Algorithm','active-set','MaxIter',100,'TolCon',1e-7,'TolFun',1e-7,'TolX',1e-7,'Display','off');%1 trust-region-reflective, 2 active-set, 3 interior-point, 4 sqp
            [X,fval]=fmincon(@(x)PTA_ObjFun(WeightCM,x),x0,A,b,Aeq,beq,lb,ub,nonlcon,options);
            SqueePha(:,i,j)=exp(1i*X);
        catch
            SqueePha(:,i,j)=nan;
        end
    end
end

end

function [diffCM] = PTA_ObjFun(WeightCM,x)
%% Function: PTA Objective Function
% WeightCM : Weight Matrix
% x        : Initial Value of ESR Phase Stack

PhaV=exp(1i*x);
diffCM=real(PhaV'*(WeightCM)*PhaV);

end
