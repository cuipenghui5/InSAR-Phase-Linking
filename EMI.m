function [SqueePha,Factor]=EMI(TSInCM,flag)
%% Function    : Eigendecomposition-based Maximum-likelihood-estimator of Interferometric (EMI) Phase Method
%% Input
%  TSInCM      : Filtered Time-Series Interferometric Coherency Matrices (nslc¡Ánslc¡Ánrow¡Áncol)
%% Output
%  SqueePha    : Squeezed Phase Estimates (nslc¡Ánrow¡Áncol) from TSInCM
%% Description
%  This code implements the maximum likelihood estimation based on eigenvalue decomposition to achieve the phase linking.
%  If anyone has any questions, please email me (shen-peng@whu.edu.cn) first, and then I will reply in time.
%% Author
%  Created by Peng SHEN, Wuhan University, 2025/3/19, shen-peng@whu.edu.cn.
%  Modified by Yi LUO, Central South University, 2025/4/4.
%% Reference
%  [1] H. Ansari, F. De Zan, and R. Bamler, ¡°Efficient Phase Estimation for Interferogram Stacks,¡± IEEE Trans. Geosci. Remote Sens., vol. 56, no. 7, pp. 4109¨C4125, 2018, doi: 10.1109/TGRS.2018.2826045.

%% --- Nomalize TSInCM to estimate TSCohCM ---
[nslc,~,nrow,ncol]=size(TSInCM);
TSCohCM_Est=repmat(single(0),[nslc,nslc,nrow,ncol]);
for i=1:nrow
    for j=1:ncol
        TSIntensity=diag(TSInCM(:,:,i,j));
        TSIntCM1=TSIntensity*ones(1,nslc);TSIntCM2=ones(nslc,1)*TSIntensity.';
        TSCohCM_Est(:,:,i,j)=TSInCM(:,:,i,j)./sqrt(TSIntCM1.*TSIntCM2);
    end
end
clear TSInCM;

%% --- Perform EMI Method for phase linking ---
SqueePha=repmat(single(0),[nslc,nrow,ncol]);
Factor=repmat(single(1),[nrow,ncol]);
parfor i=1:nrow
    for j=1:ncol
        try
            TSCohCM_EstCoh=abs(TSCohCM_Est(:,:,i,j));

            % Determine a damping factor adaptively according to the positive definiteness
            TSCohCM_EstCoh0=TSCohCM_EstCoh;
            [~,r] = chol(TSCohCM_EstCoh0);
            e=1e-6;
            while ~(r == 0 && rank(TSCohCM_EstCoh0)==nslc)% Ensure positive-definite
                TSCohCM_EstCoh0 = TSCohCM_EstCoh0+eye(nslc)*e;
                [~,r] = chol(TSCohCM_EstCoh0);
                e=2.0*e;
            end
            if flag==1
                TSCohCM_EstCoh0=TSCohCM_EstCoh0+eye(nslc)*e;
            end
            Factor(i,j)=e;

            % Perform the eigenvalue decomposition
            [U,E]=eig(pinv(TSCohCM_EstCoh0).*TSCohCM_Est(:,:,i,j));
            absE=real(diag(E));
            minInd=find(absE==min(absE));% The minimum eigenvalue
            SqueePha(:,i,j)=exp(1i*angle(U(:,minInd(1))));% The eigenvector corresponding to the minimum eigenvalue
        catch
            Factor(i,j)=nan;
            SqueePha(:,i,j)=nan;
        end
    end
end
end
