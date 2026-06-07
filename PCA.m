function [SqueePha]=PCA(TSInCM,Flag)
%% Function    : Principal Component Analysis (PCA) Method in Both CAESAR and PD-InSAR Techonology
%% Input
%  TSInCM      : Filtered Time-Series Interferometric Coherency Matrices (nslc¡Ánslc¡Ánrow¡Áncol)
%  Flag        : Processing Method, including CAESAR and PD-InSAR
%% Output
%  SqueePha    : Squeezed Phase Estimates (nslc¡Ánrow¡Áncol) from TSInCM
%% Description
%  This code implements the eigenvalue decomposition to achieve the phase linking.
%  If anyone has any questions, please email me (shen-peng@whu.edu.cn) first, and then I will reply in time.
%% Author
%  Created by Peng SHEN, Wuhan University, 2025/3/19, shen-peng@whu.edu.cn.
%  Modified by Yi LUO, Central South University, 2025/4/4.
%% Reference
%  [1] G. Fornaro, S. Verde, D. Reale, and A. Pauciullo, ¡°CAESAR: An approach based on covariance matrix decomposition to improve multibaseline-multitemporal interferometric SAR processing,¡± IEEE Trans. Geosci. Remote Sens., vol. 53, no. 4, pp. 2050¨C2065, 2015, doi: 10.1109/TGRS.2014.2352853.
%  [2] N. Cao, H. Lee, and H. C. Jung, ¡°A Phase-Decomposition-Based PSInSAR Processing Method,¡± IEEE Trans. Geosci. Remote Sens., vol. 54, no. 2, pp. 1074¨C1090, 2016, doi: 10.1109/TGRS.2015.2473818.

%% --- Estimation TSCohCM based on CAESAR or PD-InSAR algorithm ---
[nslc,~,nrow,ncol]=size(TSInCM);
TSCohCM_Est=repmat(single(1i),[nslc,nslc,nrow,ncol]);
switch Flag
    case 'CAESAR'               % CAESAR use TSInSAR
        TSCohCM_Est=TSInCM;
    case 'PDInSAR'              % PD-InSAR use TSCohCM
        % Nomalize TSInCM to estimate TSCohCM
        for i=1:nrow
            for j=1:ncol
                TSIntensity=diag(TSInCM(:,:,i,j));
                TSIntCM1=TSIntensity*ones(1,nslc);TSIntCM2=ones(nslc,1)*TSIntensity.';
                TSCohCM_Est(:,:,i,j)=TSInCM(:,:,i,j)./sqrt(TSIntCM1.*TSIntCM2);
            end
        end
    otherwise
        disp('The Input Method is Erroreous!')
end
clear TSInCM;

%% --- Perform PCA method for phase linking ---
SqueePha=repmat(single(1i),[nslc,nrow,ncol]);
parfor i=1:nrow
    for j=1:ncol
       try
           [U,E]=eig(TSCohCM_Est(:,:,i,j));
           E(real(E)<0)=0;
           absE=abs(diag(E));
           maxInd=find(absE==max(absE));% The maximum eigenvalue
           SqueePha(:,i,j)=exp(1i*angle(U(:,maxInd(1))));% The eigenvector corresponding to the maximum eigenvalue
       catch
           SqueePha(:,i,j)=nan;
       end
    end
end

end
