function [SqueePha]=PTA(TSInCM,RefInd)
%% Function    : Phase Triangulation Algorithm (PTA) Method in SqueeSAR Technology
%% Input
%  TSInCM      : Filtered Time-Series Interferometric Coherency Matrices (nslc×nslc×nrow×ncol)
%  RefInd      : Reference Image Index Used for Estimating Initial Value of ESR Phase Stack
%% Output
%  SqueePha    : Squeezed Phase Estimates (nslc×nrow×ncol) from TSInCM
%% Description
%  This code implements the maximum likelihood estimation based on nonlinear optimization to achieve the phase linking.
%  If anyone has any questions, please email me (shen-peng@whu.edu.cn) first, and then I will reply in time.
%% Author
%  Created by Peng SHEN, Wuhan University, 2025/3/19, shen-peng@whu.edu.cn.
%  Modified by Yi LUO, Central South University, 2025/4/4.
%% Reference
%  [1] A. Ferretti, A. Fumagalli, F. Novali, C. Prati, F. Rocca, and A. Rucci, “A new algorithm for processing interferometric data-stacks: SqueeSAR,” IEEE Trans. Geosci. Remote Sens., vol. 49, no. 9, pp. 3460–3470, 2011, doi: 10.1109/TGRS.2011.2124465.

%% --- Nomalize TSInCM to estimate TSCohCM ---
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

%% --- Perform PTA method for phase linking ---
SqueePha=repmat(single(0),[nslc,nrow,ncol]);
parfor i=1:nrow
    for j=1:ncol
        try
            TSCohCM_EstCpx=TSCohCM_Est(:,:,i,j);
            TSCohCM_EstCoh=abs(TSCohCM_Est(:,:,i,j));
            
            % Determine a damping factor adaptively according to the positive definiteness
            [~,r] = chol(TSCohCM_EstCoh);
            e=1e-6;
            while ~(r == 0 && rank(TSCohCM_EstCoh)==nslc)
                TSCohCM_EstCoh = TSCohCM_EstCoh+eye(nslc)*e;
                [~,r] = chol(TSCohCM_EstCoh);
                e=2.0*e;
            end
            
            % Initialization for x0 using middlely single-reference interferometric phases
            SR_IntfPha=TSCohCM_EstCpx(:,RefInd);
            IntfPhaEst0=SR_IntfPha(:,1).*conj(SR_IntfPha(1,1));
            x0=angle(exp(1i*double(angle(IntfPhaEst0))));
            
            % Perform the nonlinear optimization
            A=[];b=[];Aeq=[];beq=[];lb=[];ub=[];nonlcon=[];
            WeightCM=double(pinv(TSCohCM_EstCoh).*TSCohCM_EstCpx);% Weight Matrix
            % There exist four nonlinear optimization methods, including trust-region-reflective, active-set, interior-point, and sqp.
            options=optimset('Algorithm','active-set','MaxIter',100,'TolCon',1e-7,'TolFun',1e-7,'TolX',1e-7,'Display','off');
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
