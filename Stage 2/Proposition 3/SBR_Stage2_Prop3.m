function result = SBR_Stage2_Prop3(stage1ResultFile, caseFile)
% Stage 2 Proposition 3: new nominal model-based dissipativity synthesis on ONE plant.
% result = SBR_Stage2_Prop3(stage1ResultFile, caseFile);
% With no arguments, search nearby project directories for both MAT files.
% Stage 2 Prop 1 must supply the shared perturbed plant file.
% New nominal SDP; no adaptation to Stage 2 data. True perturbed plant is simulation only.
% State reset at 20 s is not the bounded-real process input w(k).
% Single 30-s evaluation, no additional excitation.
% No redesign dataset required for this fixed model-based baseline.
% Signed feedback; phi=0 upright, theta_abs=pi+phi, as in Stage 1.

close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage2_Prop3_Results');

%% 1. Load nominal model/settings and solve model-based BRL
if nargin<1 || isempty(stage1ResultFile)
    folder = 'SBR_Stage1_Prop3_Results';
    stage1ResultFile = locateFile('SBR_Stage1_Prop3_Result.mat', ...
        {scriptDir,pwd,fullfile(scriptDir,folder),fullfile(pwd,folder), ...
         fullfile(scriptDir,'..','..','Stage 1','Proposition 3',folder), ...
         fullfile(scriptDir,'..','Stage 1','Proposition 3',folder), ...
         fullfile(pwd,'Stage 1','Proposition 3',folder), ...
         fullfile(scriptDir,'..','Proposition 3',folder)});
    if isempty(stage1ResultFile)
        stage1ResultFile = locateProjectFile('SBR_Stage1_Prop3_Result.mat', ...
            scriptDir,'Stage 1','SBR_Stage1_Prop3');
    end
end
assert(~isempty(stage1ResultFile) && isfile(stage1ResultFile), ...
    'Stage 1 Prop 3 result missing. Supply its exact MAT path.');
loaded = load(stage1ResultFile,'result');
assert(isfield(loaded,'result') && isstruct(loaded.result),'Missing result struct.');
S = loaded.result;
fields = {'Ad','Bd','Ew','Cz','Q_state','R_input','Ts','x_init','M','m_body','l','I_body','b','g'};
assert(all(isfield(S,fields)),'Incomplete Stage 1 Prop 3 result.');
assert(isfield(S,'stage') && isequal(S.stage,1) && isfield(S,'proposition') && isequal(S.proposition,3),'Expected Stage 1 Prop 3 result.');
Ad=S.Ad; Bd=S.Bd; Ts=S.Ts; Ew=S.Ew; Cz=S.Cz;
n=4; nu=1; nw=size(Ew,2); nz=size(Cz,1);
assert(isequal(size(Ad),[4,4]) && isequal(size(Bd),[4,1]) && all(isfinite([Ad(:);Bd(:)])),'Invalid nominal model.');
assert(abs(Ts-0.01)<1e-12 && norm(S.x_init-[0;0;pi/4;0])<1e-12,'Invalid nominal settings.');
assert(norm(Ew-0.05*eye(4),'fro')<1e-12 && norm(Cz-diag([0.2,0.05,1,0.2]),'fro')<1e-12,'Unexpected channels.');
assert(norm(S.Q_state-diag([10,1,300,1]),'fro')<1e-12 && abs(S.R_input-1)<1e-12,'Unexpected evaluation weights.');
design_objective = 'quadratic_cost_with_fixed_dissipativity_bound';
assert(isfield(S,'design_objective') && strcmp(S.design_objective,design_objective) && isfield(S,'gamma_bound'), ...
    'Run revised Stage 1 Prop 3 first.');
gamma_bound = S.gamma_bound;
Q_state = S.Q_state; R_input = S.R_input; x_init = S.x_init;
W_regularizer = 1e-4;
W0 = x_init*x_init' + W_regularizer*eye(n);
assert(isfield(S,'W0') && norm(W0-S.W0,'fro')<1e-12,'Stage 1 Gramian settings mismatch.');
eps_P = 1e-7;
eps_stability = 1e-7;
eps_X = 1e-5;
eps_BRL = 1e-5;
% No separate bound on Y: it is scale-dependent, not a force bound.
% Fixed gamma_bound and positive tau allow the original BRL certificate
% X=P/tau to share the gain K=Y/P without imposing a fixed scale on P.
assert(isscalar(gamma_bound) && isfinite(gamma_bound) && gamma_bound>0, ...
    'Invalid common disturbance attenuation bound.');
if exist('sdpvar','file')~=2 || exist('optimize','file')~=2
    error('YALMIP and SDPT3 are required.');
end
P = sdpvar(n,n,'symmetric');
Y = sdpvar(nu,n,'full');
Z_u = sdpvar(nu,nu,'symmetric');
tau = sdpvar(1,1);
F = Ad*P + Bd*Y; % analytical model only
LMI_stability = [P,F; F',P];
LMI_gramian = [P-W0,F; F',P];
LMI_effort = [Z_u,Y; Y',P];
% Multiply the standard BRL in X=P/tau, Y_brl=Y/tau by tau>0.
% gamma_bound is fixed, so every block is affine in the SDP variables.
BRL_scaled = [P,F,tau*Ew,zeros(n,nz); ...
              F',P,zeros(n,nw),P*Cz'; ...
              tau*Ew',zeros(nw,n),gamma_bound*tau*eye(nw),zeros(nw,nz); ...
              zeros(nz,n),Cz*P,zeros(nz,nw),gamma_bound*tau*eye(nz)];
constraints = [P >= eps_P*eye(n), ...
    LMI_stability >= eps_stability*eye(2*n), ...
    LMI_gramian >= 0, LMI_effort >= 0, ...
    tau >= 1e-8, P >= eps_X*tau*eye(n), ...
    BRL_scaled >= eps_BRL*tau*eye(2*n+nw+nz)];
objective = trace(Q_state*P) + trace(R_input*Z_u);
ops = sdpsettings('solver','sdpt3','verbose',1);
sol = optimize(constraints,objective,ops);
if sol.problem ~= 0
    error('Prop. 3 quadratic-cost/dissipativity SDP failed at gamma=%g: %s. Do not silently relax the shared bound.', ...
        gamma_bound,sol.info);
end

%% 4. VERIFY QUADRATIC-COST AND DISSIPATIVITY CERTIFICATES
P_val = value(P); P_val = (P_val+P_val')/2;
Y_cost = value(Y);
Z_val = value(Z_u); Z_val = (Z_val+Z_val')/2;
tau_val = value(tau);
if any(~isfinite([P_val(:);Y_cost(:);Z_val(:);tau_val])) || tau_val<=0
    error('Invalid numerical SDP certificate.');
end
F_cost = Ad*P_val+Bd*Y_cost;
LMI_stab_val = [P_val,F_cost;F_cost',P_val];
LMI_gram_val = [P_val-W0,F_cost;F_cost',P_val];
LMI_effort_val = [Z_val,Y_cost;Y_cost',P_val];
min_eig_P = min(eig(P_val));
min_eig_stability = min(eig((LMI_stab_val+LMI_stab_val')/2));
min_eig_gramian = min(eig((LMI_gram_val+LMI_gram_val')/2));
min_eig_effort = min(eig((LMI_effort_val+LMI_effort_val')/2));
psd_tol = 1e-7*max([1,norm(LMI_gram_val,'fro'),norm(LMI_effort_val,'fro')]);
if min_eig_P<=0 || min_eig_stability<=0 || min_eig_gramian < -psd_tol || ...
        min_eig_effort < -psd_tol || rcond(P_val)<=1e-12
    error('Quadratic-cost SDP numerical certificate check failed.');
end
% Export normalized BRL variables under the original result.X/result.Y
% names for compatibility. result.P_val/result.Y_val are cost variables.
X_val = P_val/tau_val;
Y_val = Y_cost/tau_val;
F_val = F_cost/tau_val;
gamma_val = gamma_bound;
BRL_val = [X_val,F_val,Ew,zeros(n,nz); ...
           F_val',X_val,zeros(n,nw),X_val*Cz'; ...
           Ew',zeros(nw,n),gamma_val*eye(nw),zeros(nw,nz); ...
           zeros(nz,n),Cz*X_val,zeros(nz,nw),gamma_val*eye(nz)];
BRL_val = (BRL_val+BRL_val')/2;
min_eig_X = min(eig(X_val));
min_eig_BRL = min(eig(BRL_val));
max_abs_Y = max(abs(Y_val(:)));
if min_eig_X < eps_X/2 || min_eig_BRL < eps_BRL/2 || rcond(X_val)<=1e-12
    error('Normalized bounded-real certificate failed its numerical margin check.');
end
K3 = Y_cost/P_val; % SIGNED FEEDBACK u=K*x
P_storage = gamma_val*(X_val\eye(n));
J_bound = trace(Q_state*P_val)+trace(R_input*Z_val);
fprintf('Quadratic-cost bound J_bound = %.9g; fixed gamma bound = %.9g\n',J_bound,gamma_val);

Acl = Ad + Bd*K3;         % NEVER use Ad-Bd*K3
cl_eigs = eig(Acl);
rho_cl = max(abs(cl_eigs));
if ~(rho_cl<1)
    error('Extracted model-based dissipativity controller is not Schur stable.');
end

% Independent numerical, frequency-grid induced-gain check.
% This approximates max_omega sigma_max(Cz*(exp(j*omega)I-Acl)^-1*Ew).
% It is NOT a proof; the LMI is the certificate.
omega_grid = linspace(0,pi,1001);
gain_grid = nan(size(omega_grid));
for iw = 1:numel(omega_grid)
    Gw = Cz*((exp(1i*omega_grid(iw))*eye(n)-Acl)\Ew);
    gain_grid(iw) = max(svd(Gw));
end
gamma_frequency_grid = max(gain_grid);
if gamma_frequency_grid > gamma_val+1e-4*max(1,gamma_val)
    error('Frequency-grid gain exceeds prescribed gamma: inspect BRL solution.');
end

fprintf('\n=== STAGE 2 / PROPOSITION 3: NOMINAL MODEL-BASED DISSIPATIVITY ===\n');
fprintf('Feedback law: u(k) = K3*x(k), signed K3 =\n'); disp(K3);
fprintf('gamma (certified discrete-time l2-gain upper bound) = %.9g\n',gamma_val);
fprintf('Frequency-grid lower estimate of Hinf norm = %.9g\n',gamma_frequency_grid);
fprintf('rho(Ad+Bd*K3) = %.9f\n',rho_cl);
fprintf('Min eig(X) = %.3e; min eig(BRL) = %.3e; max |Y| = %.3e\n', ...
    min_eig_X,min_eig_BRL,max_abs_Y);

Acl_nom=Acl; rho_nom=rho_cl; gamma_nominal=gamma_val;
% Replace old certificate with the new Stage 2 solution.
S.K3=K3; S.X=X_val; S.Y=Y_val; S.gamma=gamma_val; S.Acl=Acl;
S.rho_cl=rho_cl; S.gamma_frequency_grid=gamma_frequency_grid;
S.min_eig_X=min_eig_X; S.min_eig_BRL=min_eig_BRL; S.max_abs_Y=max_abs_Y;
S.solverInfo=sol.info; S.solver_info=sol.info; S.cl_eigs=cl_eigs;
S.design_objective = design_objective;
S.gamma_bound = gamma_bound;
S.gamma_is_optimized = false;
S.P_val = P_val;
S.Y_val = Y_cost;
S.Z_val = Z_val;
S.F_cost = F_cost;
S.J_bound = J_bound;
S.tau = tau_val;
S.P_storage = P_storage;
S.BRL = BRL_val;
S.W0 = W0;
S.W_regularizer = W_regularizer;
S.min_eig_P = min_eig_P;
S.min_eig_stability = min_eig_stability;
S.min_eig_gramian = min_eig_gramian;
S.min_eig_effort = min_eig_effort;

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
assert(abs(C.Ts-Ts)<1e-12 && all(abs([M,m_body,l,I_nom,b_nom,g]-[S.M,S.m_body,S.l,S.I_body,S.b,S.g])<1e-12), ...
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
Acl_imp=Ad_imp+Bd_imp*K3; spectralRadius=max(abs(eig(Acl_imp))); schurStable=spectralRadius<1;
fprintf('Newly synthesized K3 = [%.9g %.9g %.9g %.9g]\n',K3);
fprintf('Shared plant: %s\nI=%.12g, b=%.12g\n',caseFile,I_test,b_test);

% Frequency-grid diagnostic only, NOT a new dissipativity certificate.
% The nominal gamma applies to the nominal zero-initial-state system.
omega_grid = linspace(0,pi,1001);
gain_grid = NaN(size(omega_grid));
gammaGridUncertain = NaN; gammaExceedsNominal = NaN;
if schurStable
    for iw=1:numel(omega_grid)
        G = Cz*((exp(1i*omega_grid(iw))*eye(4)-Acl_imp)\Ew);
        gain_grid(iw) = max(svd(G));
    end
    gammaGridUncertain = max(gain_grid);
    gammaExceedsNominal = double(gammaGridUncertain>gamma_nominal);
end
fprintf('Nominal gamma = %.9g; perturbed frequency-grid estimate = %.9g\n', ...
    gamma_nominal,gammaGridUncertain);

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

%% 4. Evaluate fixed K3; no excitation in evaluation
x_hist = NaN(4,N+1); u_hist = NaN(N,1);
x_hist(:,1) = x_initial;
preDisturbanceAt20 = NaN(4,1);
diverged = false;
for k=1:N
    if k==k20
        preDisturbanceAt20 = x_hist(:,k);
        x_hist(:,k) = x_hist(:,k)+disturbance;
    end
    u_hist(k) = K3*(x_hist(:,k)-reference(:,k));
    x_next = Ad_imp*x_hist(:,k)+Bd_imp*u_hist(k);
    if any(~isfinite(x_next)) || max(abs(x_next))>1e10
        diverged = true;
        warning('Simulation diverged at t=%.2f s.',t_state(k+1));
        break;
    end
    x_hist(:,k+1) = x_next;
end

%% 5. Same per-run metrics as original Stage 2 Prop 3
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
    finalPositionError_m,peakAbsForce_N,trackingCost_J30,gammaGridUncertain,gammaExceedsNominal, ...
    'VariableNames',{'Run','Inertia_kgm2','Friction_Nsm','ClosedLoopSpectralRadius', ...
    'SchurStable','Diverged','SettledAt10','SettledAt20BeforeDisturbance','SettledAt30', ...
    'OriginSettlingTime_s','FiveMeterSettlingTime_s','RecoveryTimeAfter20_s', ...
    'PositionTrackingRMSE_10to20_m','VelocityTrackingRMSE_10to15_mps', ...
    'FinalPositionError_m','PeakAbsForce_N','TrackingCost_J30', ...
    'GammaGridUncertain','GammaExceedsNominal'});

%% 6. Save single-case results
if ~exist(outdir,'dir'), mkdir(outdir); end
result = struct();
result.stage = 2; result.proposition = 3;
result.stage1ResultFile = stage1ResultFile;
result.nominalSynthesis = S; % synthesized in Stage 2
result.controller_synthesized = true;
result.design_objective = design_objective;
result.gamma_bound = gamma_bound;
result.gamma_is_optimized = false;
result.P_val = P_val;
result.Y_val = Y_cost;
result.Z_val = Z_val;
result.F_cost = F_cost;
result.J_bound = J_bound;
result.tau = tau_val;
result.P_storage = P_storage;
result.BRL = BRL_val;
result.W0 = W0;
result.W_regularizer = W_regularizer;
result.Q_state = Q_state;
result.R_input = R_input;
result.min_eig_P = min_eig_P;
result.min_eig_stability = min_eig_stability;
result.min_eig_gramian = min_eig_gramian;
result.min_eig_effort = min_eig_effort;
result.K3 = K3; result.rho_nom = rho_nom; result.Acl_nom = Acl_nom;
result.gamma_nominal = gamma_nominal; result.Ew = Ew; result.Cz = Cz;
result.gammaGridUncertain = gammaGridUncertain;
result.gammaExceedsNominal = gammaExceedsNominal;
result.omega_grid = omega_grid; result.gain_grid = gain_grid;
result.trackingCost_J30 = trackingCost_J30;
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
result.evaluation_duration = Tend; result.excitation_duration = 0;
result.additional_excitation = false; result.controller_redesigned = false;
save(fullfile(outdir,'SBR_Stage2_Prop3_Result.mat'),'result');
writetable(cases,fullfile(outdir,'SBR_Stage2_Prop3_UncertaintyCases.csv'));
writetable(metrics,fullfile(outdir,'SBR_Stage2_Prop3_PerRunMetrics.csv'));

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
    fig = figure('Name',['Stage 2 Prop 3 - ',signalName{signal}],'Color','w');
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
    title(sprintf('Stage 2 | Prop 3 | %s | I=%+.2f%%, b=%+.2f%%', ...
        signalName{signal},I_change_percent,b_change_percent));
    stage2SaveFigure(fig,fullfile(outdir,sprintf('%02d_%s_Run01.png',signal,signalName{signal})));
end
fprintf('\n===== STAGE 2 PROPOSITION 3 SUMMARY =====\n');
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
