function result = SBR_Stage3_Prop5(stage2DataFile, stage2ResultFile, caseFile)
% Single-plant direct data-driven dissipativity redesign using full 30 s Stage 2 Prop 5 data.
% No model recovery, added excitation, multi-scenario LMI or holdout plant.
% Physical model and old gain are used only AFTER synthesis for validation.
% Same quadratic objective and fixed attenuation bound as revised Stage 2.
close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage3_Prop5_Results');
if nargin<1 || isempty(stage2DataFile)
    stage2DataFile = locateProjectFile('SBR_Stage2_Prop5_DataMatrix.mat',scriptDir,'Stage 2','SBR_Stage2_Prop5');
    if isempty(stage2DataFile)
        stage2DataFile = locateFile('SBR_Stage2_Prop5_DataMatrix.mat',{pwd,scriptDir,fullfile(pwd,'SBR_Stage2_Prop5_Results'),fullfile(scriptDir,'..','SBR_Stage2_Prop5_Results')});
    end
end
assert(~isempty(stage2DataFile) && isfile(stage2DataFile),'Stage 2 Prop 5 data missing. Supply exact MAT path.');
D = load(stage2DataFile);
design_objective = 'quadratic_cost_with_fixed_dissipativity_bound';
assert(all(isfield(D,{'stage1DataFile','Q_state','R_input','W0','W_regularizer','gamma_bound','gamma_nominal','design_objective','J_bound','x_initial'})) && ...
    strcmp(D.design_objective,design_objective),'Run the revised Stage 2 quadratic-cost synthesis script first.');
gamma_bound = D.gamma_bound;
assert(isscalar(gamma_bound) && isfinite(gamma_bound) && gamma_bound>0 && ...
    isequal(D.gamma_nominal,gamma_bound),'Invalid Stage 2 prescribed gamma bound.');
assert(isscalar(D.J_bound) && isfinite(D.J_bound) && D.J_bound>0,'Invalid Stage 2 quadratic-cost bound.');
fields = {'X0','X1','U0','Ts','sourceStage','sourceProposition','data_valid','validTransitions','collection_duration','u_amp','excitation_duration','I_test','b_test','K5','caseFile'};
assert(all(isfield(D,fields)),'Incomplete updated Stage 2 dataset.');
assert(D.sourceStage==2 && D.sourceProposition==5 && D.data_valid && all(D.validTransitions(:)), 'Invalid Stage 2 Prop 5 dataset.');
assert(abs(D.Ts-.01)<1e-12 && D.collection_duration==30 && D.u_amp==0 && D.excitation_duration==0,'Expected full 30 s data with no excitation.');
assert(isfield(D,'Ew') && isfield(D,'Cz'),'Missing performance channels.');
X0=D.X0; X1=D.X1; U0=D.U0; Ts=D.Ts;
[n,Tdata]=size(X0); [nu,Tinput]=size(U0);
assert(n==4 && nu==1 && Tdata==3000 && Tinput==Tdata && isequal(size(X1),size(X0)),'Invalid data dimensions.');
assert(all(isfinite([X0(:);X1(:);U0(:)])),'Nonfinite data.');
%% 2. RANK TEST AND SVD COMPRESSION -- NO MODEL RECOVERY
Z = [U0;X0];  % 5-by-3000, ORDER MUST BE [input; state]
requiredRank = n+nu;
[~,Sigma,V] = svd(Z,'econ');
singularValues = diag(Sigma);
rankTol = max(size(Z))*eps(singularValues(1));
rankData = sum(singularValues > rankTol);
if rankData ~= requiredRank
    error('rank([U0;X0])=%d, but %d is required.',rankData,requiredRank);
end
condData = singularValues(1)/singularValues(requiredRank);
if ~isfinite(condData)
    error('Unacceptable conditioning of the perturbed input-state matrix.');
elseif condData > 1e8
    warning('Original dataset is poorly conditioned: cond=%.3e.',condData);
end

% Whitening compression: each column is a LINEAR COMBINATION of samples.
% This preserves X1 = A_d*X0 + B_d*U0 for exact perturbed data.
% The resulting 5x5 Zc is orthonormal (up to floating-point precision).
Wcompress = V(:,1:requiredRank)*diag(1./singularValues(1:requiredRank));
X0c = X0*Wcompress;
X1c = X1*Wcompress;
U0c = U0*Wcompress;
Zc = [U0c;X0c];
rankCompressed = rank(Zc);
condCompressed = cond(Zc);
if rankCompressed ~= requiredRank || ~isfinite(condCompressed) || ...
        condCompressed > 1e6
    error('Compressed data are rank deficient or poorly conditioned.');
end
fprintf('Original data: %d samples, rank %d/%d, cond %.3e\n', ...
    Tdata,rankData,requiredRank,condData);
fprintf('SVD compression: %d basis columns, rank %d/%d, cond %.3e\n', ...
    size(Zc,2),rankCompressed,requiredRank,condCompressed);

%% 3. DIRECT-DATA QUADRATIC-COST SDP WITH DISSIPATIVITY
% IMPORTANT: NO A OR B MATRICES ARE RECOVERED IN THE DESIGN.
% With rank(Zc)=5, the identity Zc*Q=[Y; P] determines Q uniquely.
% Eliminate Q algebraically BEFORE constructing the SDP. This removes
% 20 redundant SDP unknowns plus the 16 scalar equalities X0c*Q=P.
% The controller remains DIRECT DATA-DRIVEN:
%       Q = Zc^{-1}*[Y;P], F = X1c*Q, K5=Y/P.
% This change is exactly equivalent for full-rank, noiseless data.
Ew = 0.05*eye(n);
Cz = diag([0.2,0.05,1,0.2]);
assert(isequal(D.Ew,Ew) && isequal(D.Cz,Cz),'Stage 2 performance channels mismatch.');
nw = size(Ew,2);
nz = size(Cz,1);
Q_state = diag([10,1,300,1]); % common synthesis weights
R_input = eye(nu);           % common synthesis weights
x_init = [0;0;pi/4;0];
x_target = zeros(n,1);

assert(isequal(D.Q_state,Q_state) && isequal(D.R_input,R_input),'Stage 2 synthesis weights mismatch.');
assert(isequal(D.x_initial,x_init),'Stage 2 initial condition mismatch.');
W_regularizer = 1e-4;
assert(isequal(D.W_regularizer,W_regularizer),'Stage 2 regularizer mismatch.');
W0 = x_init*x_init' + W_regularizer*eye(n);
assert(norm(W0-D.W0,'fro')<1e-12,'Stage 2 Gramian settings mismatch.');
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
Zc_inv = Zc\eye(requiredRank);
Qexpr = Zc_inv*[Y;P];
F = X1c*Qexpr; % direct data only; no A/B recovery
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
    error('Prop. 5 quadratic-cost/dissipativity SDP failed at gamma=%g: %s. Do not silently relax the shared bound.', ...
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
Q_cost = Zc_inv*[Y_cost;P_val];
F_cost = X1c*Q_cost;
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
K5 = Y_cost/P_val; % SIGNED FEEDBACK u=K*x
P_storage = gamma_val*(X_val\eye(n));
J_bound = trace(Q_state*P_val)+trace(R_input*Z_val);
fprintf('Quadratic-cost bound J_bound = %.9g; fixed gamma bound = %.9g\n',J_bound,gamma_val);
Q_val = Q_cost/tau_val;
equality_residual = norm(X0c*Q_val-X_val,'fro');
assert(equality_residual<=1e-7*max(1,norm(X_val,'fro')) && ...
    norm(U0c*Q_val-Y_val,'fro')<=1e-7*max(1,norm(Y_val,'fro')), ...
    'Direct-data parameterization failed numerical validation.');
Acl_data = F_val/X_val;
cl_eigs_data = eig(Acl_data);
rho_data = max(abs(cl_eigs_data));
assert(rho_data<1,'Data-implied closed loop is not Schur stable.');
gamma_is_optimized = false;
solve_mode = 'quadratic-cost minimization at prescribed gamma';
solver_info = sol.info;


% Numerical check of the induced gain. A grid test is NOT a proof:
% the independently validated bounded-real LMI is the certificate.
omegaGrid = linspace(0,pi,1001);
gainGridData = nan(size(omegaGrid));
for iw=1:numel(omegaGrid)
    Gz = Cz*((exp(1i*omegaGrid(iw))*eye(n)-Acl_data)\Ew);
    gainGridData(iw) = max(svd(Gz));
end
gamma_data_grid = max(gainGridData);
if gamma_data_grid>gamma_val+1e-4*max(1,gamma_val)
    error('Data-implied frequency-grid gain exceeds the verified BRL bound.');
end
fprintf('\n=== DIRECT-DATA PERTURBED CONTROLLER ===\n');
fprintf('Signed K5 (u=K5*x) =\n'); disp(K5);
fprintf('Bounded-real gamma = %.9g; status: %s\n',gamma_val,solve_mode);
fprintf('Data-implied frequency-grid gain estimate = %.9g\n',gamma_data_grid);
fprintf('rho(Acl_data) = %.9f\n',rho_data);
fprintf('Minimum eig(X)=%.3e; min eig(BRL)=%.3e\n', ...
    min_eig_X,min_eig_BRL);
fprintf('||X0c*Q-X||_F=%.3e; max|U0c*Q|=%.3e\n', ...
    equality_residual,max_abs_Y);

%% 5. Load Stage 2 baseline and shared plant ONLY after synthesis
K5_new = K5;
if nargin<2 || isempty(stage2ResultFile)
    stage2ResultFile=fullfile(fileparts(stage2DataFile),'SBR_Stage2_Prop5_Result.mat');
end
assert(isfile(stage2ResultFile),'Stage 2 baseline result missing.');
L=load(stage2ResultFile,'result'); S2=L.result;
assert(S2.stage==2 && S2.proposition==5 && S2.data_valid && ~S2.diverged,'Invalid baseline.');
assert(isfield(S2,'controller_synthesized') && S2.controller_synthesized,'Expected revised Stage 2 synthesis results.');
assert(all(isfield(S2,{'design_objective','gamma_bound','gamma_is_optimized','J_bound','W0','W_regularizer','Q_state','R_input'})) && ...
    strcmp(S2.design_objective,design_objective) && isequal(S2.gamma_bound,gamma_bound) && ...
    isequal(S2.gamma_nominal,gamma_bound) && ~S2.gamma_is_optimized && ...
    isequal(S2.W0,W0) && isequal(S2.W_regularizer,W_regularizer) && ...
    isequal(S2.Q_state,Q_state) && isequal(S2.R_input,R_input) && ...
    isequal(S2.J_bound,D.J_bound),'Stage 2 baseline synthesis settings or cost bound mismatch.');
assert(isequal(S2.X0,X0) && isequal(S2.X1,X1) && isequal(S2.U0,U0),'Baseline and dataset differ.');
K5_old=S2.K5;
assert(norm(K5_old-D.K5)<1e-9*max(1,norm(K5_old)),'Baseline gain mismatch.');
if nargin<3 || isempty(caseFile)
    caseFile=D.caseFile;
    if ~isfile(caseFile)
        caseFile=locateProjectFile('SBR_Perturbed_Plant_Run01.mat',scriptDir,'Stage 2','SBR_Stage2_Prop1');
    end
end
assert(~isempty(caseFile) && isfile(caseFile),'Shared plant missing. Supply exact case path.');
C=load(caseFile);
assert(abs(C.I_test-D.I_test)<1e-12 && abs(C.b_test-D.b_test)<1e-12 && abs(C.Ts-Ts)<1e-12,'Wrong perturbed plant.');
Ad_imp=C.Ad_imp; Bd_imp=C.Bd_imp;
assert(norm(Ad_imp-S2.Ad_imp,'fro')<1e-12 && norm(Bd_imp-S2.Bd_imp,'fro')<1e-12,'Plant differs from baseline.');
data_residual=norm(X1-Ad_imp*X0-Bd_imp*U0,'fro');
assert(data_residual<=1e-8*max(1,norm(X1,'fro')),'Data relation failed.');
Acl_imp=Ad_imp+Bd_imp*K5_new;
acl_mismatch=norm(Acl_imp-Acl_data,'fro');
assert(acl_mismatch<=1e-7*max(1,norm(Acl_imp,'fro')),'Data-implied closed loop disagrees with physical plant.');
I_test=C.I_test; b_test=C.b_test;
I_change_percent=100*(I_test/C.I_nom-1); b_change_percent=100*(b_test/C.b_nom-1);
spectralRadius=max(abs(eig(Acl_imp))); schurStable=spectralRadius<1;
assert(schurStable,'Redesigned physical closed loop is not Schur stable.');
assert(isequal(S2.Ew,Ew) && isequal(S2.Cz,Cz),'Baseline performance channels mismatch.');
gammaGridUncertain=NaN; gammaExceedsNominal=NaN;
omega_grid=linspace(0,pi,1001); gain_grid=NaN(size(omega_grid));
if schurStable
    for iw=1:numel(omega_grid)
        G=Cz*((exp(1i*omega_grid(iw))*eye(n)-Acl_imp)\Ew);
        gain_grid(iw)=max(svd(G));
    end
    gammaGridUncertain=max(gain_grid);
    % Match Stage 2 metric: compare BOTH physical grid gains to Stage 2 bound.
    gammaExceedsNominal=double(gammaGridUncertain>S2.gamma_nominal);
end

K5=K5_new; S=struct('x_init',x_init,'Q_state',Q_state,'R_input',R_input);
%% 6. Original 30-second evaluation protocol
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

%% 7. Evaluate redesigned K5; no excitation
x_hist = NaN(4,N+1); u_hist = NaN(N,1);
x_hist(:,1) = x_initial;
% Log actual plant transitions, not adjacent history columns across a reset.

preDisturbanceAt20 = NaN(4,1);
diverged = false;
for k=1:N
    if k==k20
        preDisturbanceAt20 = x_hist(:,k);
        x_hist(:,k) = x_hist(:,k)+disturbance;
    end
    u_hist(k) = K5*(x_hist(:,k)-reference(:,k));
    x_next = Ad_imp*x_hist(:,k)+Bd_imp*u_hist(k);
    if any(~isfinite(x_next)) || max(abs(x_next))>1e10
        diverged = true;
        warning('Simulation diverged at t=%.2f s.',t_state(k+1));
        break;
    end
    x_hist(:,k+1) = x_next;
end

%% 8. Same per-run metrics as original Stage 2 Prop 5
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
    trackingCost_J30 = sum(sum(E.*(Q_state*E)))+R_input*sum(u_hist.^2);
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

%% 9. Paired comparison against the recorded Stage 2 baseline
assert(isequal(t_state,S2.t_state) && isequal(reference,S2.reference) && isequal(disturbance,S2.disturbance),'Evaluation protocol mismatch.');
assert(isequal(x_initial,S2.x_initial) && isequal(settlingTolerance,S2.settlingTolerance),'Evaluation settings mismatch.');
comparison=[S2.metrics;metrics];
comparison.Controller={'Stage 2 synthesized K5';'Stage 3 redesigned K5'};
comparison=movevars(comparison,'Controller','Before',1);
if ~exist(outdir,'dir'), mkdir(outdir); end
comparison.DesignGamma=[S2.gamma_nominal;gamma_val];
comparison.GammaOptimized=[false;false];
comparison.DesignJBound=[S2.J_bound;J_bound];
% Re-evaluate the old controller on the same perturbed dynamics for a
% like-for-like quadratic regulation cost (including the regularizer).
% The Stage 2 design bound was computed on the nominal model, not this plant.
K_old = S2.K5;
Acl_old = Ad_imp+Bd_imp*K_old;
J_old_perturbed = NaN;
if max(abs(eig(Acl_old)))<1
    G_old = reshape((eye(n*n)-kron(Acl_old,Acl_old))\W0(:),n,n);
    J_old_perturbed = trace((Q_state+K_old'*R_input*K_old)*G_old);
end
G_new = reshape((eye(n*n)-kron(Acl_imp,Acl_imp))\W0(:),n,n);
J_new_perturbed = trace((Q_state+K5_new'*R_input*K5_new)*G_new);
comparison.PerturbedRegulationCost=[J_old_perturbed;J_new_perturbed];
result=struct('robust_disturbed_data_LMI_implemented',false,'stage',3,'proposition',5,'K5_old',K5_old,'K5_new',K5_new,'X',X_val,'Y',Y_val,'gamma',gamma_val,'gamma_old',S2.gamma_nominal, ...
    'Ew',Ew,'Cz',Cz,'BRL',BRL_val,'min_eig_X',min_eig_X,'min_eig_BRL',min_eig_BRL, ...
    'gammaGridUncertain',gammaGridUncertain,'gammaGridStage2',S2.gammaGridUncertain, ...
    'omega_grid',omega_grid,'gain_grid',gain_grid,'gain_change_norm',norm(K5_new-K5_old), ...
    'Q',Q_val,'F',F_val,'P_storage',P_storage,'Acl_data',Acl_data,'gamma_is_optimized',gamma_is_optimized,'solve_mode',solve_mode,'solver_info',solver_info, ...
    'Acl_imp',Acl_imp,'acl_mismatch',acl_mismatch,'data_residual',data_residual, ...
    'rank_data',rankData,'cond_data',condData,'singular_values',singularValues,'Ts',Ts,'Ndata',Tdata, ...
    'stage2DataFile',stage2DataFile,'stage2ResultFile',stage2ResultFile,'caseFile',caseFile, ...
    'I_test',I_test,'b_test',b_test,'Ad_imp',Ad_imp,'Bd_imp',Bd_imp, ...
    'spectralRadius',spectralRadius,'schurStable',schurStable,'diverged',diverged, ...
    'metrics',metrics,'comparison',comparison,'cases',cases,'t_state',t_state,'t_input',t_input, ...
    'reference',reference,'disturbance',disturbance,'x_initial',x_initial, ...
    'x_sim',x_hist,'u_sim',u_hist.','x_runs',x_hist,'u_runs',u_hist, ...
    'x_old',S2.x_sim,'u_old',S2.u_sim,'phi_deg',rad2deg(x_hist(3,:)), ...
    'phi_dot_deg',rad2deg(x_hist(4,:)),'theta_abs',pi+x_hist(3,:), ...
    'Q_state',Q_state,'R_input',R_input,'controller_redesigned',true,'additional_excitation',false,'outputFolder',outdir);
result.design_objective = design_objective;
result.gamma_bound = gamma_bound;
result.gamma_is_optimized = false;
result.J_bound = J_bound;
result.J_bound_old = S2.J_bound;
result.P_val = P_val;
result.Y_val = Y_cost;
result.Z_val = Z_val;
result.F_cost = F_cost;
result.tau = tau_val;
result.P_storage = P_storage;
result.W0 = W0;
result.W_regularizer = W_regularizer;
result.min_eig_P = min_eig_P;
result.min_eig_stability = min_eig_stability;
result.min_eig_gramian = min_eig_gramian;
result.min_eig_effort = min_eig_effort;
result.J_old_perturbed = J_old_perturbed;
result.J_new_perturbed = J_new_perturbed;
result.solver_info = sol.info;
result.Q_cost = Q_cost;
result.equality_residual = equality_residual;
save(fullfile(outdir,'SBR_Stage3_Prop5_Result.mat'),'result');
writetable(comparison,fullfile(outdir,'SBR_Stage3_Prop5_Comparison.csv'));
writetable(metrics,fullfile(outdir,'SBR_Stage3_Prop5_PerRunMetrics.csv'));
writetable(cases,fullfile(outdir,'SBR_Stage3_Prop5_UncertaintyCases.csv'));
disp(comparison);
fprintf('Physical vs synthesis closed-loop mismatch: %.3e\n',acl_mismatch);
%% 10. Paired plots
signalName={'Position','LinearVelocity','BodyAnglePhi','AngularVelocity','ControlInput'};
ylabelText={'Position x (m)','Linear velocity (m/s)','Body angle deviation phi (deg)','Angular velocity (deg/s)','Control force (N)'};
for signal=1:5
    if signal<5
        tp=t_state; old=S2.x_sim(signal,:); new=x_hist(signal,:);
        if signal>=3, old=rad2deg(old); new=rad2deg(new); end
    else
        tp=t_input; old=S2.u_sim; new=u_hist;
    end
    fig=figure('Name',['Stage 3 Prop 5 - ',signalName{signal}],'Color','w'); hold on;
    h1=plot(tp,old,'LineWidth',1.6); h2=plot(tp,new,'LineWidth',1.6);
    if signal<=2
        h3=plot(tp,reference(signal,:),'k--','LineWidth',1.2);
        legend([h1,h2,h3],{'Stage 2 synthesized K5','Stage 3 redesigned K5','Reference'},'Location','best');
    else
        legend([h1,h2],{'Stage 2 synthesized K5','Stage 3 redesigned K5'},'Location','best');
    end
    stage2EventLines(); grid on; xlim([0,30]); xlabel('Time (s)'); ylabel(ylabelText{signal});
    title(['Stage 3 Prop 5 | ',signalName{signal}]);
    stage2SaveFigure(fig,fullfile(outdir,sprintf('%02d_%s_Comparison.png',signal,signalName{signal})));
end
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
