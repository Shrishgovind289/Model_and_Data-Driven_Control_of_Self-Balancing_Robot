function result = SBR_Stage2_Prop2(stage1DataFile, caseFile)
% Stage 2 Proposition 2: new nominal direct data-driven synthesis on ONE plant.
% result = SBR_Stage2_Prop2(stage1DataFile, caseFile);
% With no arguments, search nearby project directories for both MAT files.
% Stage 2 Prop 1 must supply the shared perturbed plant file.
% New SDP synthesis; no model recovery or adaptation to Stage 2 data. True plant is simulation only.
% ONE 30-s evaluation with simultaneous data collection; no added excitation.
% Record each physical transition before the next sample can be reset.
% Signed feedback; phi=0 upright, theta_abs=pi+phi, as in Stage 1.

close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage2_Prop2_Results');

%% 1. Load Stage 1 Prop 1 data and synthesize directly (no A/B)
if nargin<1 || isempty(stage1DataFile)
    stage1DataFile = locateFile('SBR_Stage1_Prop1_DataMatrix.mat', ...
        {scriptDir,pwd,fullfile(scriptDir,'..','..','Stage 1','Proposition 1'), ...
         fullfile(scriptDir,'..','Stage 1','Proposition 1'),fullfile(pwd,'Stage 1','Proposition 1')});
    if isempty(stage1DataFile)
        stage1DataFile=locateProjectFile('SBR_Stage1_Prop1_DataMatrix.mat',scriptDir,'Stage 1','SBR_Stage1_Prop1');
    end
end
assert(~isempty(stage1DataFile) && isfile(stage1DataFile),'Stage 1 Prop 1 dataset missing. Supply exact MAT path.');
[~,sourceName,sourceExt]=fileparts(stage1DataFile);
assert(strcmpi([sourceName,sourceExt],'SBR_Stage1_Prop1_DataMatrix.mat'),'Expected Stage 1 Proposition 1 data.');
D = load(stage1DataFile,'X0','X1','U0','Ts');
X0 = D.X0;
X1 = D.X1;
U0 = D.U0;
Ts = D.Ts;
[n,Tdata] = size(X0);
[nu,Tinput] = size(U0);
assert(n==4 && nu==1,'Expected four states and one input.');
assert(Tdata==Tinput && isequal(size(X1),size(X0)), ...
    'Inconsistent dimensions for X0, X1, U0.');
assert(isfinite(Ts) && Ts>0,'Invalid sample period.');
assert(all(isfinite([X0(:);X1(:);U0(:)])), ...
    'Data must contain only finite measurements.');

%% 2. VERIFY INFORMATIVENESS AND COMPRESS WITHOUT MODEL RECOVERY
Z_data = [U0;X0];
rank_data = rank(Z_data);
required_rank = n+nu;
if rank_data ~= required_rank
    error('Prop. 2 requires rank([U0;X0]) = n+nu = %d.',required_rank);
end

% Data-only SVD compression gives a well-conditioned 5-column basis.
% Each compressed column is a linear combination of measured samples:
% X1c = X1*Wcompress, X0c = X0*Wcompress, U0c = U0*Wcompress.
% The exact noiseless data relation is preserved by this transformation.
[~,Sigma,V] = svd(Z_data,'econ');
s = diag(Sigma);
if numel(s) < required_rank || ...
        s(required_rank) <= max(size(Z_data))*eps(s(1))
    error('Original dataset is numerically rank deficient.');
end
Wcompress = V(:,1:required_rank)*diag(1./s(1:required_rank));
X0c = X0*Wcompress;
X1c = X1*Wcompress;
U0c = U0*Wcompress;
Zc = [U0c;X0c];
Tc = size(Zc,2);
if rank(Zc) ~= required_rank || cond(Zc)>1e6
    error('Compressed data matrix failed rank/conditioning checks.');
end
fprintf('\n=== DATA PREPARATION ===\n');
fprintf('Original samples = %d, compressed = %d, rank = %d\n', ...
    Tdata,Tc,rank_data);
fprintf('cond([U0;X0]) = %.3e, cond(Zc) = %.3e\n', ...
    cond(Z_data),cond(Zc));

%% 3. SAME PHYSICALLY MOTIVATED WEIGHTS AS PROP. 1
% These weights are specified by the experiment; they are not a model.
Q_state = diag([10, 1, 300, 1]);
R_input = eye(nu);
x_init = [0;0;pi/4;0];  % phi=+45 deg, theta_abs=225 deg
x_target = zeros(n,1);
W_regularizer = 1e-4;
W0 = x_init*x_init'+W_regularizer*eye(n);

%% 4. PROPOSITION 2 LMI + CONVEX QUADRATIC-COST OBJECTIVE
if exist('sdpvar','file') ~= 2 || exist('optimize','file') ~= 2
    error('YALMIP is required (with an SDP solver such as SDPT3).');
end

% Proposition 2 uses a data-dependent decision matrix Qdata. Here Qdata
% is parameterized by P and Y=K_data*P. Because compressed Zc is square
% and invertible, ALL P,Y pairs can be represented from data:
%      [U0c;X0c]*Qdata = [Y;P]
% This is an equivalent parameterization, NOT model recovery.
Zc_inverse = Zc\eye(required_rank);   % numeric inverse action, NO A/B
P = sdpvar(n,n,'symmetric');
Y = sdpvar(nu,n,'full');
Z_u = sdpvar(nu,nu,'symmetric');
Qdata = Zc_inverse*[Y;P];
F = X1c*Qdata;                % data-implied (Acl*P), no Ad/Bd

% Paper Proposition 2, Equation (31):
LMI_stability = [P,F;F',P];

% Same performance constraints as Prop. 1, now fully data-dependent.
LMI_gramian = [P-W0,F;F',P];
LMI_effort = [Z_u,Y;Y',P];

% No trace(P)==1: the fixed W0 supplies the performance scale.
eps_P = 1e-7;
eps_stability = 1e-7;
constraints = [P >= eps_P*eye(n), ...
               LMI_stability >= eps_stability*eye(2*n), ...
               LMI_gramian >= 0, ...
               LMI_effort >= 0];
objective = trace(Q_state*P)+trace(R_input*Z_u);

ops = sdpsettings('solver','sdpt3','verbose',1);
sol = optimize(constraints,objective,ops);
if sol.problem ~= 0
    error('Prop. 2 data-driven quadratic-cost SDP failed: %s',sol.info);
end

P_val = value(P);
P_val = (P_val+P_val')/2;
Y_val = value(Y);
Z_val = value(Z_u);
Z_val = (Z_val+Z_val')/2;
Q_val = value(Qdata);
if any(~isfinite([P_val(:);Y_val(:);Z_val(:);Q_val(:)]))
    error('Prop. 2 solver returned nonfinite variables.');
end

F_val = X1c*Q_val;
LMI_stab_val = [P_val,F_val;F_val',P_val];
LMI_gram_val = [P_val-W0,F_val;F_val',P_val];
LMI_effort_val = [Z_val,Y_val;Y_val',P_val];
min_eig_P = min(eig(P_val));
min_eig_stability = min(eig((LMI_stab_val+LMI_stab_val')/2));
min_eig_gramian = min(eig((LMI_gram_val+LMI_gram_val')/2));
min_eig_effort = min(eig((LMI_effort_val+LMI_effort_val')/2));
residual_P = norm(X0c*Q_val-P_val,'fro');
residual_Y = norm(U0c*Q_val-Y_val,'fro');
res_tol = 1e-7*max(1,norm(P_val,'fro')+norm(Y_val,'fro'));
psd_tol = 1e-7*max([1,norm(LMI_gram_val,'fro'),norm(LMI_effort_val,'fro')]);
if min_eig_P<=0 || min_eig_stability<=0 || ...
        min_eig_gramian < -psd_tol || min_eig_effort < -psd_tol || ...
        residual_P>res_tol || residual_Y>res_tol
    error('Prop. 2 numerical certificate/data parameterization check failed.');
end

% Gain and nominal closed-loop map come DIRECTLY from measured data.
K_data = (U0c*Q_val)/P_val;       % exactly paper's Prop. 2 gain
Acl_dd = (X1c*Q_val)/P_val;      % no A/B matrices used
cl_eigs = eig(Acl_dd);
rho_cl = max(abs(cl_eigs));
if rho_cl >= 1
    error('Data-derived closed-loop matrix is not Schur stable.');
end

J_bound = trace(Q_state*P_val)+trace(R_input*Z_val);
assert(abs(Ts-0.01)<1e-12 && Tdata==1000,'Expected 10-second Stage 1 dataset at Ts=0.01.');
K2=K_data; rho_nom=rho_cl;
S=struct('K_data',K2,'P_val',P_val,'Y_val',Y_val,'Z_val',Z_val, ...
    'Q_val',Q_val,'Acl_dd',Acl_dd,'J_bound',J_bound,'Q_state',Q_state, ...
    'R_input',R_input,'Ts',Ts,'x_init',x_init,'W0',W0, ...
    'sourceDataFile',stage1DataFile,'rank_data',rank_data,'cond_data',cond(Z_data), ...
    'X0c',X0c,'X1c',X1c,'U0c',U0c,'solverInfo',sol.info, ...
    'min_eig_P',min_eig_P,'min_eig_stability',min_eig_stability, ...
    'min_eig_gramian',min_eig_gramian,'min_eig_effort',min_eig_effort);

%% 2. Load the SAME perturbed plant produced by Stage 2 Prop 1
if nargin<2 || isempty(caseFile)
    folder = 'SBR_Stage2_Prop1_Results';
    caseFile = locateFile('SBR_Perturbed_Plant_Run01.mat', ...
        {scriptDir,pwd,fullfile(scriptDir,folder),fullfile(pwd,folder), ...
         fullfile(scriptDir,'..',folder),fullfile(scriptDir,'..','Proposition 1',folder), ...
         fullfile(pwd,'Stage 2','Proposition 1',folder)});
    if isempty(caseFile)
        caseFile = locateProjectFile('SBR_Perturbed_Plant_Run01.mat', ...
            scriptDir,'Stage 2','SBR_Stage2_Prop1');
    end
end
assert(~isempty(caseFile) && isfile(caseFile), ...
    'Shared plant missing. Run Stage 2 Prop 1 and supply its case MAT path.');
fields = {'I_test','b_test','I_nom','b_nom','M','m_body','l','g','Ts', ...
    'uncertaintyFraction','randomSeed','caseSource','A_imp','B_imp','Ad_imp','Bd_imp','Delta_imp'};
C = load(caseFile,fields{:});
assert(all(isfield(C,fields)),'Incomplete shared plant file.');
M=C.M; m_body=C.m_body; l=C.l; g=C.g; I_nom=C.I_nom; b_nom=C.b_nom;
I_test=C.I_test; b_test=C.b_test;
uncertaintyFraction=C.uncertaintyFraction; randomSeed=C.randomSeed; caseSource=C.caseSource;
assert(abs(C.Ts-Ts)<1e-12 && all(abs([M,m_body,l,I_nom,b_nom,g]-[.5,.2,.3,.006,.1,9.81])<1e-12), ...
    'Shared plant nominal settings differ from Stage 1.');
assert(abs(uncertaintyFraction-.2)<1e-12 && abs(I_test/I_nom-1)<=.2+1e-12 && ...
    abs(b_test/b_nom-1)<=.2+1e-12,'Invalid uncertainty case.');
[A_imp,B_imp,Ad_imp,Bd_imp,Delta_imp] = buildPlant(M,m_body,l,I_test,b_test,g,Ts);
assert(norm(A_imp-C.A_imp,'fro')<1e-9 && norm(B_imp-C.B_imp,'fro')<1e-9 && ...
    norm(Ad_imp-C.Ad_imp,'fro')<1e-9 && norm(Bd_imp-C.Bd_imp,'fro')<1e-9 && ...
    abs(Delta_imp-C.Delta_imp)<1e-12,'Shared plant matrices inconsistent.');
% Exact shared matrices, used only for simulation and verification.
Ad_imp=C.Ad_imp; Bd_imp=C.Bd_imp;
I_change_percent=100*(I_test/I_nom-1); b_change_percent=100*(b_test/b_nom-1);
numRuns=1; I_cases=I_test; b_cases=b_test;
Acl_imp=Ad_imp+Bd_imp*K2; spectralRadius=max(abs(eig(Acl_imp))); schurStable=spectralRadius<1;
fprintf('Newly synthesized K2 = [%.9g %.9g %.9g %.9g]\n',K2);
fprintf('Shared plant: %s\nI=%.12g, b=%.12g\n',caseFile,I_test,b_test);

%% 3. Original 30-second evaluation protocol
Tend = 30; N = round(Tend/Ts);
t_state = (0:N)*Ts; t_input = (0:N-1)*Ts;
k10 = round(10/Ts)+1; k15 = round(15/Ts)+1;
k20 = round(20/Ts)+1; k30 = N+1;
reference = zeros(4,N+1);
movingMask = (t_state>=10 & t_state<15);
holdingMask = t_state>=15;
reference(1,movingMask) = t_state(movingMask)-10;
reference(2,movingMask) = 1;
reference(1,holdingMask) = 5;
x_initial = S.x_init;
disturbance = [0;0;deg2rad(-20);deg2rad(-80)];
settlingTolerance = [0.01;0.01;deg2rad(1);deg2rad(1)];

%% 4. Evaluate fixed K2; no excitation in evaluation
x_hist = NaN(4,N+1); u_hist = NaN(N,1);
x_hist(:,1) = x_initial;
% Log actual plant transitions, not adjacent history columns across a reset.
Ndata = N;
X0 = NaN(4,Ndata); X1 = NaN(4,Ndata); U0 = NaN(1,Ndata);
validTransitions = false(1,Ndata);
preDisturbanceAt20 = NaN(4,1);
diverged = false;
for k=1:N
    if k==k20
        preDisturbanceAt20 = x_hist(:,k);
        x_hist(:,k) = x_hist(:,k)+disturbance;
    end
    u_hist(k) = K2*(x_hist(:,k)-reference(:,k));
    x_next = Ad_imp*x_hist(:,k)+Bd_imp*u_hist(k);
    if any(~isfinite(x_next)) || max(abs(x_next))>1e10
        diverged = true;
        warning('Simulation diverged at t=%.2f s.',t_state(k+1));
        break;
    end
    X0(:,k) = x_hist(:,k);
    X1(:,k) = x_next;
    U0(:,k) = u_hist(k);
    validTransitions(k) = true;
    x_hist(:,k+1) = x_next;
end

%% 5. Same per-run metrics as original Stage 2 Prop 2
settledAt10 = all(abs(x_hist(:,k10))<=settlingTolerance);
settledAt20BeforeKick = all(abs(preDisturbanceAt20-[5;0;0;0])<=settlingTolerance);
settledAt30 = all(abs(x_hist(:,k30)-[5;0;0;0])<=settlingTolerance);
originSettlingTime_s = segmentSettlingTime(t_state(1:k10),x_hist(:,1:k10),zeros(4,1),settlingTolerance);
holdStates = x_hist(:,k15:k20); holdStates(:,end) = preDisturbanceAt20;
fiveMeterSettlingTime_s = segmentSettlingTime(t_state(k15:k20),holdStates,[5;0;0;0],settlingTolerance);
recoveryTimeAfter20_s = segmentSettlingTime(t_state(k20:k30),x_hist(:,k20:k30),[5;0;0;0],settlingTolerance)-20;
positionErr = x_hist(1,k10:k20-1)-reference(1,k10:k20-1);
velocityErr = x_hist(2,k10:k15-1)-1;
positionTrackingRMSE_10to20_m = sqrt(mean(positionErr.^2));
velocityTrackingRMSE_10to15_mps = sqrt(mean(velocityErr.^2));
finalPositionError_m = x_hist(1,end)-5;
peakAbsForce_N = NaN;
if all(isfinite(u_hist)), peakAbsForce_N = max(abs(u_hist)); end
% Auxiliary tracking-cost metric for later paired comparison.
trackingCost_J30 = NaN;
if ~diverged && all(isfinite(x_hist(:))) && all(isfinite(u_hist))
    E = x_hist(:,1:N)-reference(:,1:N);
    trackingCost_J30 = sum(sum(E.*(S.Q_state*E)))+S.R_input*sum(u_hist.^2);
end
cases = table(1,I_test,b_test,I_change_percent,b_change_percent, ...
    'VariableNames',{'Run','Inertia_kgm2','Friction_Nsm','InertiaChange_pct','FrictionChange_pct'});
metrics = table(1,I_test,b_test,spectralRadius,schurStable,diverged,settledAt10, ...
    settledAt20BeforeKick,settledAt30,originSettlingTime_s,fiveMeterSettlingTime_s, ...
    recoveryTimeAfter20_s,positionTrackingRMSE_10to20_m,velocityTrackingRMSE_10to15_mps, ...
    finalPositionError_m,peakAbsForce_N,trackingCost_J30, ...
    'VariableNames',{'Run','Inertia_kgm2','Friction_Nsm','ClosedLoopSpectralRadius', ...
    'SchurStable','Diverged','SettledAt10','SettledAt20BeforeDisturbance','SettledAt30', ...
    'OriginSettlingTime_s','FiveMeterSettlingTime_s','RecoveryTimeAfter20_s', ...
    'PositionTrackingRMSE_10to20_m','VelocityTrackingRMSE_10to15_mps', ...
    'FinalPositionError_m','PeakAbsForce_N','TrackingCost_J30'});

%% 6. Verify and save the FULL 30-second evaluation dataset
% No second simulation. X0/X1/U0 were logged in the evaluation loop.
% At t=20 s the reset lies BETWEEN transitions: X1(:,k20-1) is
% pre-kick and X0(:,k20) is post-kick. Both are valid plant steps.
% The time-varying reference can provide input variation; rank is tested.
x_data = x_hist; % display history only; do NOT reconstruct X0/X1 from it
u_data = U0;
u_feedback_data = U0; % tracking feedback, no added signal
u_exc = zeros(1,Ndata);
u_amp = 0; hold_steps = 0; excitation_duration = 0;
collection_duration = Tend;
required_rank = 5; rank_data = NaN; cond_data = Inf; data_residual = NaN;
data_valid = false;
singular_values = NaN(5,1);
if all(validTransitions) && ~diverged && all(isfinite([X0(:);X1(:);U0(:)])) && max(abs(X1(:)))<=1e10
    Z_data = [U0;X0];
    rank_data = rank(Z_data); cond_data = cond(Z_data);
    singular_values = svd(Z_data);
    data_residual = norm(X1-Ad_imp*X0-Bd_imp*U0,'fro');
    data_valid = rank_data==required_rank && isfinite(cond_data) && ...
        data_residual<=1e-8*max(1,norm(X1,'fro'));
end
if ~data_valid
    warning('Stage 2 Prop 2 dataset invalid; Stage 3 must reject it.');
elseif cond_data>1e8
    warning('Stage 2 Prop 2 dataset is poorly conditioned.');
end
fprintf('Full evaluation data (no excitation): rank %.0f/5, cond %.3e, residual %.3e, valid %d\n', ...
    rank_data,cond_data,data_residual,data_valid);
if ~exist(outdir,'dir'), mkdir(outdir); end
dataFile = fullfile(outdir,'SBR_Stage2_Prop2_DataMatrix.mat');
% Always overwrite with current status, including failures; never leave stale data.
% No analytical plant matrices in this data file.
sourceProposition = 2; sourceStage = 2;
save(dataFile,'X0','X1','U0','Ts','Ndata','K2','I_test','b_test','caseFile', ...
    'sourceProposition','sourceStage','rank_data','required_rank','cond_data', ...
    'data_residual','data_valid','u_amp','hold_steps','excitation_duration', ...
    'u_exc','u_feedback_data','x_initial','validTransitions', ...
    'collection_duration','singular_values','t_input','t_state','reference', ...
    'preDisturbanceAt20','disturbance','stage1DataFile','Q_state','R_input');

%% 7. Save single-case results
result = struct();
result.stage = 2; result.proposition = 2;
result.stage1DataFile = stage1DataFile;
result.nominalSynthesis = S; % synthesized in Stage 2
result.controller_synthesized = true; result.controller_redesigned = false;
result.evaluation_duration=Tend; result.excitation_duration=0; result.additional_excitation=false;
result.dataFile = dataFile; result.data_valid = data_valid;
result.rank_data = rank_data; result.cond_data = cond_data;
result.data_residual = data_residual; result.x_data = x_data;
result.u_data = u_data; result.u_exc = u_exc;
result.X0 = X0; result.X1 = X1; result.U0 = U0;
result.validTransitions = validTransitions;
result.Ndata = Ndata; result.collection_duration = collection_duration;
result.singular_values = singular_values;
result.K2 = K2; result.rho_nom = rho_nom; result.J_bound = S.J_bound;
result.Ts = Ts; result.M = M; result.m_body = m_body; result.l = l; result.g = g;
result.I_nom = I_nom; result.b_nom = b_nom;
result.I_test = I_test; result.b_test = b_test;
result.I_cases = I_cases; result.b_cases = b_cases; result.numRuns = numRuns;
result.randomSeed = randomSeed; result.uncertaintyFraction = uncertaintyFraction;
result.caseSource = caseSource; result.caseFile = caseFile;
result.A_imp = A_imp; result.B_imp = B_imp; result.Ad_imp = Ad_imp; result.Bd_imp = Bd_imp;
result.Acl_imp = Acl_imp; result.spectralRadius = spectralRadius;
result.cases = cases; result.metrics = metrics;
result.t_state = t_state; result.t_input = t_input; result.reference = reference;
result.disturbance = disturbance; result.x_initial = x_initial;
result.preDisturbanceAt20 = preDisturbanceAt20; result.settlingTolerance = settlingTolerance;
result.x_runs = x_hist; result.u_runs = u_hist;
result.x_sim = x_hist; result.u_sim = u_hist.';
result.phi_deg = rad2deg(x_hist(3,:)); result.phi_dot_deg = rad2deg(x_hist(4,:));
result.theta_abs = pi+x_hist(3,:);
result.outputFolder = outdir;
result.diverged = diverged; result.schurStable = schurStable;
save(fullfile(outdir,'SBR_Stage2_Prop2_Result.mat'),'result');
writetable(cases,fullfile(outdir,'SBR_Stage2_Prop2_UncertaintyCases.csv'));
writetable(metrics,fullfile(outdir,'SBR_Stage2_Prop2_PerRunMetrics.csv'));

%% 8. Five single-run plots (no ensemble statistics)
signalName = {'Position','LinearVelocity','BodyAnglePhi','AngularVelocity','ControlInput'};
ylabelText = {'Position x (m)','Linear velocity xdot (m/s)', ...
    'Body angle deviation phi (deg)','Body angular velocity phidot (deg/s)','Control force u (N)'};
for signal=1:5
    if signal<5
        tp = t_state; values = x_hist(signal,:);
        if signal==3 || signal==4, values = rad2deg(values); end
    else
        tp = t_input; values = u_hist;
    end
    fig = figure('Name',['Stage 2 Prop 2 - ',signalName{signal}],'Color','w');
    hold on;
    h = plot(tp,values,'LineWidth',1.7);
    if signal<=2
        hr = plot(tp,reference(signal,1:numel(tp)),'k--','LineWidth',1.8);
        legend([h,hr],{'Perturbed plant','Reference'},'Location','best');
    else
        legend(h,'Perturbed plant','Location','best');
    end
    stage2EventLines(); grid on; xlim([0,Tend]);
    xlabel('Time (s)'); ylabel(ylabelText{signal});
    title(sprintf('Stage 2 | Prop 2 | %s | I=%+.2f%%, b=%+.2f%%', ...
        signalName{signal},I_change_percent,b_change_percent));
    stage2SaveFigure(fig,fullfile(outdir,sprintf('%02d_%s_Run01.png',signal,signalName{signal})));
end
fprintf('\n===== STAGE 2 PROPOSITION 2 SUMMARY =====\n');
disp(metrics);
fprintf('Shared plant file (loaded): %s\n',caseFile);
fprintf('Saved results and five plots to %s\n',outdir);
end

function [A,B,Ad,Bd,Delta] = buildPlant(M,m,l,I,b,g,Ts)
a = M+m; c = m*l; d = I+m*l^2; Delta = a*d-c^2;
assert(Delta>0,'Invalid mass-matrix determinant.');
A = [0,1,0,0;0,-d*b/Delta,c*m*g*l/Delta,0; ...
     0,0,0,1;0,-c*b/Delta,a*m*g*l/Delta,0];
B = [0;d/Delta;0;c/Delta];
D = expm([A,B;zeros(1,5)]*Ts);
Ad = D(1:4,1:4); Bd = D(1:4,5);
end

function timeFound = segmentSettlingTime(times,states,target,tolerance)
timeFound = NaN;
if any(~isfinite(states(:))), return; end
within = all(bsxfun(@le,abs(bsxfun(@minus,states,target)),tolerance),1);
for k=1:numel(times)
    if all(within(k:end)), timeFound = times(k); return; end
end
end

function stage2EventLines()
xline(10,':','Color',[0.5,0.5,0.5],'HandleVisibility','off');
xline(15,':','Color',[0.5,0.5,0.5],'HandleVisibility','off');
xline(20,'--','Color',[0.8,0.2,0.2],'HandleVisibility','off');
end

function stage2SaveFigure(fig,filename)
if exist('exportgraphics','file')==2
    exportgraphics(fig,filename,'Resolution',250);
else
    saveas(fig,filename);
end
end

function filename = locateFile(name,dirs)
filename = '';
for j=1:numel(dirs)
    candidate = fullfile(dirs{j},name);
    if isfile(candidate), filename=candidate; return; end
end
end


function filename = locateProjectFile(name,scriptDir,stageFolder,producer)
% Search the producer's directory and project stage folders only.
% Reject ambiguous matches instead of silently loading stale results.
filename = '';
roots = {};
producerPath = which(producer);
if ~isempty(producerPath)
    roots{end+1} = fileparts(producerPath);
end
starts = {scriptDir,pwd};
for j=1:numel(starts)
    base = starts{j};
    for level=0:5
        candidate = fullfile(base,stageFolder);
        if isfolder(candidate), roots{end+1} = candidate; end
        [parent,leaf] = fileparts(base);
        if strcmpi(leaf,stageFolder), roots{end+1} = base; end
        if isempty(parent) || strcmp(parent,base), break; end
        base = parent;
    end
end
roots = unique(roots,'stable');
matches = {};
for j=1:numel(roots)
    hits = dir(fullfile(roots{j},'**',name));
    for k=1:numel(hits)
        if ~hits(k).isdir
            matches{end+1} = fullfile(hits(k).folder,hits(k).name);
        end
    end
end
matches = unique(matches,'stable');
if numel(matches)==1
    filename = matches{1};
elseif numel(matches)>1
    error('Multiple copies of %s found. Supply the exact MAT path:\n%s', ...
        name,strjoin(matches,newline));
end
end
