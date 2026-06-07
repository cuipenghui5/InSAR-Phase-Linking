clear;clc;close all;

%% Function   : Load Real Sentinel-1 SAR Data Covering Daguangbao Landslide and Perform Multiple Phase Linking Algorithms
%               If anyone wants the code, please email me (shen-peng@whu.edu.cn) attached your personal information,
%               including name, organization and title, and then I will send the password over.
%% Input
%  TSInCM        : Filtered Time-Series Interferometric Coherency Matrices
%  TotalENL      : Equivalent Number of Looks in Full Scene Filtered TSInCM
%% Output
%  IntfPhaEst_ESR: Equivalent Single-Reference (ESR) Interferometric Phase Estimates
%% Description
%  This code loads real SAR data, applies different phase linking methods, computes temporal coherence, and
%  visualizes both interferometric phase and temporal coherence for comparison.

%% --- Load Data and Perform Phase Linking ---
RefInd=44;                                                                    % Reference image index

% 1. Original
load('RealData.mat', 'FAMLTSInCM_VV')
[IntfPhaEst_Ori]=exp(1i*angle(squeeze(FAMLTSInCM_VV(RefInd,:,:,:,1))));        % Get original interferometric phase
figure;imagesc(squeeze(angle(IntfPhaEst_Ori(end,:,:))));axis image;colormap(jet);title('Original Phase');
%clear FAMLTSInCM_VV;

% Load Filtered Data for Phase Linking algorithms
%load('RealData.mat', 'FAMLTSInCM_VV')

% 2. PCA (Replaced BoxCar)
tic;[SqueePhaEst_PCA]=PCA(FAMLTSInCM_VV, 'PDInSAR');toc;                      % Run PCA method ('CAESAR' or 'PDInSAR')
[IntfPhaEst_PCA]=SqueePha_to_IntfPha(SqueePhaEst_PCA,RefInd);                % Convert PCA output to interferometric phase
[TemCohQ_PCA]=Cal_TemporalCoherence(FAMLTSInCM_VV,SqueePhaEst_PCA);          % Compute temporal coherence for PCA
figure;imagesc(squeeze(angle(IntfPhaEst_PCA(end,:,:))));axis image;colormap(jet);title('PCA Phase');

% 3. PTA
tic;[SqueePhaEst_PTA]=PTA(FAMLTSInCM_VV,RefInd);toc;                         % Run PTA method and time it
[IntfPhaEst_PTA]=SqueePha_to_IntfPha(SqueePhaEst_PTA,RefInd);                % Convert PTA output to interferometric phase
[TemCohQ_PTA]=Cal_TemporalCoherence(FAMLTSInCM_VV,SqueePhaEst_PTA);          % Compute temporal coherence for PTA
figure;imagesc(squeeze(angle(IntfPhaEst_PTA(end,:,:))));axis image;colormap(jet);title('PTA Phase');

% 4. EMI
tic;[SqueePhaEst_EMI]=EMI(FAMLTSInCM_VV,1);toc;                              % Run EMI method and time it
[IntfPhaEst_EMI]=SqueePha_to_IntfPha(SqueePhaEst_EMI,RefInd);                % Convert EMI output to interferometric phase
[TemCohQ_EMI]=Cal_TemporalCoherence(FAMLTSInCM_VV,SqueePhaEst_EMI);          % Compute temporal coherence for EMI
figure;imagesc(squeeze(angle(IntfPhaEst_EMI(end,:,:))));axis image;colormap(jet);title('EMI Phase');

% 5. AdpPL
load('RealData.mat', 'TotalENL')
nadj_min=2;nadj_max=57;thres_ratio=1.0;
tic;[SqueePhaEst_AdpPL,OptFactor1,OptFittingErr1,OptFittingCoh1,IntfSelFlagCM1]=AdpPL(FAMLTSInCM_VV,TotalENL,nadj_min,nadj_max,thres_ratio);toc
[IntfPhaEst_AdpPL]=SqueePha_to_IntfPha(SqueePhaEst_AdpPL,RefInd);            % Convert AdpPL output to interferometric phase
[TemCohQ_AdpPL]=Cal_TemporalCoherence(FAMLTSInCM_VV,SqueePhaEst_AdpPL);      % Compute temporal coherence for AdpPL
figure;imagesc(squeeze(angle(IntfPhaEst_AdpPL(end,:,:))));axis image;colormap(jet);title('AdpPL Phase');

% 6. AWPL (Replaced AdpENL)
tic;[SqueePhaEst_AWPL]=AWPL(FAMLTSInCM_VV,RefInd);toc;                       % Run AWPL method and time it
[IntfPhaEst_AWPL]=SqueePha_to_IntfPha(SqueePhaEst_AWPL,RefInd);              % Convert AWPL output to interferometric phase
[TemCohQ_AWPL]=Cal_TemporalCoherence(FAMLTSInCM_VV,SqueePhaEst_AWPL);        % Compute temporal coherence for AWPL
figure;imagesc(squeeze(angle(IntfPhaEst_AWPL(end,:,:))));axis image;colormap(jet);title('AWPL Phase');

% 7. StBAS (Newly Added)
nadj_StBAS = 3;                                                              % Number of Following Adjent Images
tic;[SqueePhaEst_StBAS]=StBAS(FAMLTSInCM_VV,RefInd,nadj_StBAS);toc;          % Run StBAS method and time it
[IntfPhaEst_StBAS]=SqueePha_to_IntfPha(SqueePhaEst_StBAS,RefInd);            % Convert StBAS output to interferometric phase
[TemCohQ_StBAS]=Cal_TemporalCoherence(FAMLTSInCM_VV,SqueePhaEst_StBAS);      % Compute temporal coherence for StBAS
figure;imagesc(squeeze(angle(IntfPhaEst_StBAS(end,:,:))));axis image;colormap(jet);title('StBAS Phase');

clear FAMLTSInCM_VV;


%% --- Interferogram (1,end) Show (2x7 Layout) ---
figure('Position', [50, 100, 1800, 600]); % Set figure width to accommodate 7 columns

% Row 1: Interferometric Phases
subplot(2,7,1);
imagesc(squeeze(angle(IntfPhaEst_Ori(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of Original')

subplot(2,7,2);
imagesc(squeeze(angle(IntfPhaEst_PCA(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of PCA')

subplot(2,7,3);
imagesc(squeeze(angle(IntfPhaEst_PTA(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of PTA')

subplot(2,7,4);
imagesc(squeeze(angle(IntfPhaEst_EMI(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of EMI')

subplot(2,7,5);
imagesc(squeeze(angle(IntfPhaEst_AdpPL(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of AdpPL')

subplot(2,7,6);
imagesc(squeeze(angle(IntfPhaEst_AWPL(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of AWPL')

subplot(2,7,7);
imagesc(squeeze(angle(IntfPhaEst_StBAS(end,:,:))),[-pi pi]);axis image;colormap(jet);title('Intf of StBAS')

% Row 2: Temporal Coherences
subplot(2,7,8);
axis off; title('No TemCoh for Original'); % Original phase does not have squeezed TemCoh

subplot(2,7,9);
imagesc(TemCohQ_PCA,[0 1]);axis image;colormap(jet);title('TemCoh of PCA')

subplot(2,7,10);
imagesc(TemCohQ_PTA,[0 1]);axis image;colormap(jet);title('TemCoh of PTA')

subplot(2,7,11);
imagesc(TemCohQ_EMI,[0 1]);axis image;colormap(jet);title('TemCoh of EMI')

subplot(2,7,12);
imagesc(TemCohQ_AdpPL,[0 1]);axis image;colormap(jet);title('TemCoh of AdpPL')

subplot(2,7,13);
imagesc(TemCohQ_AWPL,[0 1]);axis image;colormap(jet);title('TemCoh of AWPL')

subplot(2,7,14);
imagesc(TemCohQ_StBAS,[0 1]);axis image;colormap(jet);title('TemCoh of StBAS')

linkaxes;