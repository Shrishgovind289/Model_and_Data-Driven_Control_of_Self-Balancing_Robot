function result = SBR_Stage2_Prop1(stage1ResultFile, I_test, b_test)
% STAGE 2 / PROPOSITION 1: new nominal model-based LMI synthesis, one perturbed plant.
% result = SBR_Stage2_Prop1('path/to/SBR_Stage1_Prop1_LQRInspired_Result.mat');
% result = SBR_Stage2_Prop1(stage1ResultFile,I_test,b_test);
% With no explicit pair, select the FIRST pair of the original seed-8202
% ten-case experiment. Only that plant is evaluated. Save its parameters
% for all other Stage 2/3 scripts; do not independently redraw them.
% New nominal synthesis; no excitation, saturation, process noise or feedforward.
% Retain the uploaded Stage 1 coordinates: phi=0 upright, theta_abs=pi+phi.
% Signed feedback u=K1*(x-reference). Delta=a*d-c^2.

close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage2_Prop1_Results');

%% 1. Load nominal model and design settings (not saved gain)
if nargin < 1 || isempty(stage1ResultFile)
    name = 'SBR_Stage1_Prop1_LQRInspired_Result.mat';
    dirs = {scriptDir,pwd,fullfile(scriptDir,'..','Proposition 1'), ...
        fullfile(scriptDir,'..','..','Stage 1','Proposition 1'), ...
        fullfile(scriptDir,'..','Stage 1','Proposition 1'), ...
        fullfile(pwd,'Stage 1','Proposition 1')};
    stage1ResultFile = '';
    for j=1:numel(dirs)
        candidate = fullfile(dirs{j},name);
        if isfile(candidate), stage1ResultFile = candidate; break; end
    end
end
assert(~isempty(stage1ResultFile) && isfile(stage1ResultFile), ...
    'Stage 1 result missing. Run Stage 1 Prop 1 and pass its saved MAT path.');
fields = {'Ad','Bd','Q_state','R_input', ...
    'M','m_body','l','I_body','b','g','Ts','x_init','Delta'};
S = load(stage1ResultFile,fields{:});
assert(all(isfield(S,fields)),'Incorrect or incomplete Stage 1 Prop 1 result.');
Ad = S.Ad; Bd = S.Bd;
M = S.M; m_body = S.m_body; l = S.l; g = S.g;
I_nom = S.I_body; b_nom = S.b; Ts = S.Ts;
assert(isequal(size(Ad),[4,4]) && isequal(size(Bd),[4,1]),'Invalid nominal matrices.');
assert(abs(Ts-0.01)<1e-12 && norm(S.x_init-[0;0;pi/4;0])<1e-12, ...
    'Stage 1 sample time or initial condition differs from the experiment.');
assert(all(abs([M,m_body,l,I_nom,b_nom,g]-[0.5,0.2,0.3,0.006,0.1,9.81])<1e-12), ...
    'Nominal physical parameters differ from the uploaded Stage 1 script.');
assert(norm(S.Q_state-diag([10,1,300,1]),'fro')<1e-12 && abs(S.R_input-1)<1e-12, ...
    'Stage 1 design weights differ from the uploaded script.');
[A_nom,B_nom,Ad_check,Bd_check,Delta_nom] = buildPlant(M,m_body,l,I_nom,b_nom,g,Ts);
assert(abs(S.Delta-Delta_nom)<1e-12 && norm(Ad-Ad_check,'fro')<1e-9 && ...
    norm(Bd-Bd_check,'fro')<1e-9,'Stage 1 model does not match the expected equations.');
% Synthesize before selecting the perturbed plant.
n=4; nu=1; Q_state=S.Q_state; R_input=S.R_input;
W0=S.x_init*S.x_init'+1e-4*eye(n);
if exist('sdpvar','file') ~= 2 || exist('optimize','file') ~= 2
    error('YALMIP is required (with an SDP solver such as SDPT3).');
end

P = sdpvar(n,n,'symmetric');
Y = sdpvar(nu,n,'full');      % Y=K1*P; feedback sign is in Y
Z_u = sdpvar(nu,nu,'symmetric');
F = Ad*P + Bd*Y;

% Paper Proposition 1, Equation (17):
LMI_stability = [P, F; F', P];

% Performance state-Gramian bound (Schur complement):
LMI_gramian = [P-W0, F; F', P];

% Control-effort bound: Z_u >= Y*P^{-1}*Y'.
LMI_effort = [Z_u, Y; Y', P];

% This is a performance SDP, not the paper's bare feasibility problem.
% Unlike a homogeneous feasibility problem, DO NOT use trace(P)==1.
eps_P = 1e-7;
eps_stability = 1e-7;
constraints = [P >= eps_P*eye(n), ...
               LMI_stability >= eps_stability*eye(2*n), ...
               LMI_gramian >= 0, ...
               LMI_effort >= 0];
objective = trace(Q_state*P) + trace(R_input*Z_u);

ops = sdpsettings('solver','sdpt3','verbose',1);
sol = optimize(constraints,objective,ops);
if sol.problem ~= 0
    error('Prop. 1 performance SDP failed: %s',sol.info);
end

P_val = value(P);
P_val = (P_val+P_val')/2;
Y_val = value(Y);
Z_val = value(Z_u);
Z_val = (Z_val+Z_val')/2;
if any(~isfinite([P_val(:);Y_val(:);Z_val(:)]))
    error('Solver returned nonfinite SDP variables.');
end

F_val = Ad*P_val + Bd*Y_val;
LMI_stab_val = [P_val,F_val;F_val',P_val];
LMI_gram_val = [P_val-W0,F_val;F_val',P_val];
LMI_effort_val = [Z_val,Y_val;Y_val',P_val];
min_eig_P = min(eig(P_val));
min_eig_stability = min(eig((LMI_stab_val+LMI_stab_val')/2));
min_eig_gramian = min(eig((LMI_gram_val+LMI_gram_val')/2));
min_eig_effort = min(eig((LMI_effort_val+LMI_effort_val')/2));

% Small negative eigenvalues in PSD constraints may arise from SDP solver
% precision; reject violations larger than a relative numerical tolerance.
psd_tol = 1e-7*max([1,norm(LMI_gram_val,'fro'),norm(LMI_effort_val,'fro')]);
if min_eig_P <= 0 || min_eig_stability <= 0 || ...
        min_eig_gramian < -psd_tol || min_eig_effort < -psd_tol
    error('Prop. 1 SDP numerical certificate check failed.');
end

K1 = Y_val/P_val;           % u(k) = K1*x(k) (NEVER add a minus sign)
Acl = Ad + Bd*K1;
cl_eigs = eig(Acl);
rho_cl = max(abs(cl_eigs));
if rho_cl >= 1
    error('The extracted Prop. 1 controller is not Schur stable.');
end

J_bound = trace(Q_state*P_val)+trace(R_input*Z_val);
Acl_nom=Acl; rho_nom=rho_cl;
S.K1=K1; S.P_val=P_val; S.Y_val=Y_val; S.Z_val=Z_val; S.J_bound=J_bound;
S.W0=W0; S.min_eig_P=min_eig_P; S.min_eig_stability=min_eig_stability;
S.min_eig_gramian=min_eig_gramian; S.min_eig_effort=min_eig_effort;
S.solverInfo=sol.info;

%% 2. Select one shared uncertainty case
uncertaintyFraction = 0.20;
randomSeed = 8202;
if nargin < 2 || (nargin == 3 && isempty(I_test) && isempty(b_test))
    % Preserve the original first pair exactly: MATLAB fills rand(10,2)
    % column-wise. rand(1,2) would select a different friction draw.
    priorRng = rng;
    rng(randomSeed,'twister');
    draws = 2*rand(10,2)-1;
    rng(priorRng);
    I_test = I_nom*(1+uncertaintyFraction*draws(1,1));
    b_test = b_nom*(1+uncertaintyFraction*draws(1,2));
    caseSource = 'First pair of original seed-8202 experiment';
elseif nargin == 3 && ~isempty(I_test) && ~isempty(b_test)
    caseSource = 'Explicit parameter pair';
else
    error('Supply both I_test and b_test, or neither.');
end
validateattributes(I_test,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(b_test,{'numeric'},{'real','finite','scalar','positive'});
assert(abs(I_test/I_nom-1)<=uncertaintyFraction+1e-12 && ...
    abs(b_test/b_nom-1)<=uncertaintyFraction+1e-12,'Parameters must be within +/-20%%.');
I_change_percent = 100*(I_test/I_nom-1);
b_change_percent = 100*(b_test/b_nom-1);
numRuns = 1;
I_cases = I_test; b_cases = b_test;
[A_imp,B_imp,Ad_imp,Bd_imp,Delta_imp] = buildPlant(M,m_body,l,I_test,b_test,g,Ts);
Acl_imp = Ad_imp+Bd_imp*K1;
spectralRadius = max(abs(eig(Acl_imp)));
schurStable = spectralRadius<1;
fprintf('\n===== STAGE 2 / PROP 1: ONE PERTURBED PLANT =====\n');
fprintf('Stage 1 source: %s\n',stage1ResultFile);
fprintf('Newly synthesized signed K1 = [%.9g %.9g %.9g %.9g]\n',K1);
fprintf('I = %.12g (%+.4f%%), b = %.12g (%+.4f%%)\n', ...
    I_test,I_change_percent,b_test,b_change_percent);
fprintf('Nominal rho = %.9f; perturbed rho = %.9f\n',rho_nom,spectralRadius);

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

%% 4. Evaluate fixed K1; no data collection for redesign
x_hist = NaN(4,N+1); u_hist = NaN(N,1);
x_hist(:,1) = x_initial;
preDisturbanceAt20 = NaN(4,1);
diverged = false;
for k=1:N
    if k==k20
        preDisturbanceAt20 = x_hist(:,k);
        x_hist(:,k) = x_hist(:,k)+disturbance;
    end
    u_hist(k) = K1*(x_hist(:,k)-reference(:,k));
    x_next = Ad_imp*x_hist(:,k)+Bd_imp*u_hist(k);
    if any(~isfinite(x_next)) || max(abs(x_next))>1e10
        diverged = true;
        warning('Simulation diverged at t=%.2f s.',t_state(k+1));
        break;
    end
    x_hist(:,k+1) = x_next;
end

%% 5. Same per-run metrics as original Stage 2 Prop 1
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

%% 6. Save single-case results and common plant parameters
if ~exist(outdir,'dir'), mkdir(outdir); end
% This file is for simulation/verification, NEVER Stage 3 synthesis.
caseFile = fullfile(outdir,'SBR_Perturbed_Plant_Run01.mat');
save(caseFile,'I_test','b_test','I_nom','b_nom','M','m_body','l','g','Ts', ...
    'uncertaintyFraction','randomSeed','caseSource','I_change_percent','b_change_percent', ...
    'A_imp','B_imp','Ad_imp','Bd_imp','Delta_imp');
result = struct();
result.stage = 2; result.proposition = 1;
result.stage1ResultFile = stage1ResultFile;
result.nominalSynthesis = S; % synthesized in Stage 2
result.controller_synthesized = true; result.controller_redesigned = false;
result.evaluation_duration = Tend; result.excitation_duration = 0; result.additional_excitation = false;
result.K1 = K1; result.rho_nom = rho_nom; result.J_bound = S.J_bound;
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
save(fullfile(outdir,'SBR_Stage2_Prop1_Result.mat'),'result');
writetable(cases,fullfile(outdir,'SBR_Stage2_Prop1_UncertaintyCases.csv'));
writetable(metrics,fullfile(outdir,'SBR_Stage2_Prop1_PerRunMetrics.csv'));

%% 7. Five single-run plots (no ensemble statistics)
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
    fig = figure('Name',['Stage 2 Prop 1 - ',signalName{signal}],'Color','w');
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
    title(sprintf('Stage 2 | Prop 1 | %s | I=%+.2f%%, b=%+.2f%%', ...
        signalName{signal},I_change_percent,b_change_percent));
    stage2SaveFigure(fig,fullfile(outdir,sprintf('%02d_%s_Run01.png',signal,signalName{signal})));
end
fprintf('\n===== STAGE 2 PROPOSITION 1 SUMMARY =====\n');
disp(metrics);
fprintf('Shared plant file: %s\n',caseFile);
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
