function result = SBR_Stage1_Prop5(dataFile)
% SBR_STAGE1_PROP5  Nominal DIRECT DATA-DRIVEN dissipativity (Stage 1).
%
% USAGE
%   result = SBR_Stage1_Prop5;
%   result = SBR_Stage1_Prop5('C:\path\SBR_Stage1_Prop3_DataMatrix.mat');
%
% PREREQUISITE
%   Run SBR_Stage1_Prop3 once to generate:
%       SBR_Stage1_Prop3_Results/SBR_Stage1_Prop3_DataMatrix.mat
%   It contains EXACT nominal X0, X1, U0, Ts, collected under
%       u(k) = K3*x(k) + u_exc(k), with u_exc active for the first 2 s.
%   The dataset is reused by both Prop. 4 and Prop. 5 for fair comparison.
%
% THIS SCRIPT DOES NOT RECOVER A_est OR B_est DURING SYNTHESIS:
%   X = X0c*Q;  F = X1c*Q;  Y = U0c*Q.
%   Minimize the common quadratic cost subject to the direct-data BRL,
%   then K5 = Y/X and Acl_data = F/X.
%
% CRITICAL DISTINCTION FROM THE PAPER'S ROBUST PROPOSITION 5:
%   This is the NOMINAL, NOISELESS direct-data bounded-real implementation.
%   It does NOT solve the robust disturbed-data LMI involving Phi_w, lambda,
%   and delta_w. No robust guarantee for uncertain plants is claimed.
%   The analytical true plant is created only AFTER the SDP, for a separate
%   physical-plant validation of the nominal controller.
%
% MATCH STAGE 1 PROP. 3 / PROP. 4:
%   State x = [position; position_rate; phi; phi_rate].
%   Absolute angle theta = pi + phi; upright phi = 0.
%   Feedback u(k) = K5*x(k); the sign is INSIDE K5 (NO -K5*x).
%   E_w = 0.05*eye(4); C_z = diag([0.2 0.05 1 0.2]).
%   LMI: [ X, F, Ew, 0; F', X, 0, X*Cz';
%          Ew', 0, gamma*I, 0; 0, Cz*X, 0, gamma*I ] > 0.
%   The earlier legacy Prop. 5 numerical code used different E_w/C_z,
%   an extra trace(X)=1 constraint, and a Y bound. Those are
%   intentionally not carried into this FAIR-COMPARISON Stage 1 version.
%   No saturation, disturbance reset, or reference ramp during Stage 1.
%
% REQUIRES: MATLAB, YALMIP, SDPT3. No Control System Toolbox required.

close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage1_Prop5_Results');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% 1. LOAD ONLY THE NOMINAL INPUT-STATE MATRICES FROM STAGE 1 PROP. 3
% Do NOT load a MAT file containing recovered/analytical A or B for design.
if nargin < 1 || isempty(dataFile)
    dataFile = '';
    fileName = 'SBR_Stage1_Prop3_DataMatrix.mat';
    searchDirs = { ...
        fullfile(scriptDir,'SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','Proposition 3','SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','..','Stage 1','Proposition 3','SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','..','Stage 1','Proposition 3'), ...
        fullfile(pwd,'SBR_Stage1_Prop3_Results'), ...
        fullfile(pwd,'Stage 1','Proposition 3','SBR_Stage1_Prop3_Results'), ...
        scriptDir, pwd};
    prop3File = which('SBR_Stage1_Prop3');
    if ~isempty(prop3File)
        searchDirs{end+1} = fullfile(fileparts(prop3File), ...
                                      'SBR_Stage1_Prop3_Results');
    end
    for ii = 1:numel(searchDirs)
        candidate = fullfile(searchDirs{ii},fileName);
        if isfile(candidate)
            dataFile = candidate;
            break;
        end
    end
end
if isempty(dataFile) || ~isfile(dataFile)
    error(['Stage 1 Prop. 3 nominal data not found. Run ' ...
           'SBR_Stage1_Prop3 first, or supply the full path to ' ...
           'SBR_Stage1_Prop3_DataMatrix.mat.']);
end
dataFile = char(dataFile);
D = load(dataFile,'X0','X1','U0','Ts','gamma_bound','design_objective');
required = {'X0','X1','U0','Ts'};
assert(all(isfield(D,required)), ...
    'Data file must contain X0, X1, U0, and Ts.');
assert(isfield(D,'gamma_bound') && isfield(D,'design_objective') && ...
    strcmp(D.design_objective,'quadratic_cost_with_fixed_dissipativity_bound'), ...
    'Regenerate the dataset with the revised Stage 1 Proposition 3 script.');
gamma_bound = D.gamma_bound; % identical bound, no independent tuning
X0 = D.X0; X1 = D.X1; U0 = D.U0; Ts = D.Ts;
[n,Tdata] = size(X0);
[nu,Tu] = size(U0);
assert(n == 4 && nu == 1, 'Expected 4-state, single-input data.');
assert(Tdata == 1000 && Tu == Tdata && isequal(size(X1),size(X0)), ...
    'Expected 1000 transitions with X0/X1 = 4x1000, U0 = 1x1000.');
assert(isscalar(Ts) && isfinite(Ts) && abs(Ts-0.01)<1e-12, ...
    'Stage 1 requires Ts=0.01 s.');
assert(isreal(X0) && isreal(X1) && isreal(U0), ...
    'Nominal input-state data must be real-valued.');
assert(all(isfinite([X0(:);X1(:);U0(:)])), ...
    'The imported dataset contains NaN or Inf.');
fprintf('\n=== STAGE 1 / PROPOSITION 5: DIRECT DATA-DRIVEN DISSIPATIVITY ===\n');
fprintf('Nominal data file: %s\n',dataFile);

%% 2. RANK TEST AND SVD COMPRESSION -- NO MODEL RECOVERY
Z = [U0;X0];  % 5-by-1000, ORDER MUST BE [input; state]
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
    error('Unacceptable conditioning of the nominal input-state matrix.');
elseif condData > 1e8
    warning('Original dataset is poorly conditioned: cond=%.3e.',condData);
end

% Whitening compression: each column is a LINEAR COMBINATION of samples.
% This preserves X1 = A_d*X0 + B_d*U0 for exact nominal data.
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
Ew = 0.05*eye(n);
Cz = diag([0.2,0.05,1,0.2]);
nw = size(Ew,2); nz = size(Cz,1);
Q_state = diag([10,1,300,1]); R_input = eye(nu);
x_init = [0;0;pi/4;0]; x_target = zeros(n,1);
% Same quadratic-cost SDP as Stage 1 Props. 1 and 2.
% P is the state Gramian bound, Y=K*P, Z_u bounds K*P*K'.
W_regularizer = 1e-4;
W0 = x_init*x_init' + W_regularizer*eye(n);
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
fprintf('\n=== DIRECT-DATA NOMINAL CONTROLLER ===\n');
fprintf('Signed K5 (u=K5*x) =\n'); disp(K5);
fprintf('Bounded-real gamma = %.9g; status: %s\n',gamma_val,solve_mode);
fprintf('Data-implied frequency-grid gain estimate = %.9g\n',gamma_data_grid);
fprintf('rho(Acl_data) = %.9f\n',rho_data);
fprintf('Minimum eig(X)=%.3e; min eig(BRL)=%.3e\n', ...
    min_eig_X,min_eig_BRL);
fprintf('||X0c*Q-X||_F=%.3e; max|U0c*Q|=%.3e\n', ...
    equality_residual,max_abs_Y);

%% 5. CONSTRUCT TRUE NOMINAL PLANT ONLY FOR POST-DESIGN VALIDATION
% No A/B estimation is done here. This physical model is NEVER fed into
% the SDP and exists only to validate the data-implied model and propagate
% the applied control input during the common Stage 1 test.
M = 0.5; m_body = 0.2; l = 0.3; I_body = 0.006;
b = 0.1; g = 9.81;
a = M+m_body;
c = m_body*l;
d = I_body+m_body*l^2;
Delta = a*d-c^2;  % CORRECT determinant: minus c^2
assert(Delta>0,'Invalid mass-matrix determinant.');
A_true = [0,1,0,0;
          0,-d*b/Delta,c*m_body*g*l/Delta,0;
          0,0,0,1;
          0,-c*b/Delta,a*m_body*g*l/Delta,0];
B_true = [0;d/Delta;0;c/Delta];
Maug = [A_true,B_true;zeros(nu,n+nu)];
Mdisc = expm(Maug*Ts);
Ad = Mdisc(1:n,1:n);
Bd = Mdisc(1:n,n+1:n+nu);

% Under exact nominal data, these two closed-loop matrices must agree.
Acl_true = Ad+Bd*K5;
acl_mismatch = norm(Acl_data-Acl_true,'fro');
dataResidual = norm(X1-Ad*X0-Bd*U0,'fro');
relativeDataResidual = dataResidual/max(1,norm(X1,'fro'));
cl_eigs = eig(Acl_true);
rho_cl = max(abs(cl_eigs));
if relativeDataResidual>1e-7 || acl_mismatch>1e-5
    error(['Imported data are not compatible with the corrected nominal ' ...
           'physical plant. Relative data residual %.3e, ' ...
           'closed-loop mismatch %.3e.'],relativeDataResidual,acl_mismatch);
end
if ~(rho_cl<1)
    error('The signed K5 does not stabilize the physical nominal plant.');
end

gainGridTrue = nan(size(omegaGrid));
for iw = 1:numel(omegaGrid)
    Gz = Cz*((exp(1i*omegaGrid(iw))*eye(n)-Acl_true)\Ew);
    gainGridTrue(iw) = max(svd(Gz));
end
gamma_true_grid = max(gainGridTrue);
if gamma_true_grid>gamma_val+1e-4*max(1,gamma_val)
    error('Physical nominal plant frequency gain exceeds the nominal bound.');
end
fprintf('Post-design physical validation: rho(Ad+Bd*K5)=%.9f\n',rho_cl);
fprintf('||Acl_data-(Ad+Bd*K5)||_F=%.3e\n',acl_mismatch);
fprintf('Relative nominal data residual = %.3e\n',relativeDataResidual);

%% 6. SEPARATE 10-SECOND STABILIZATION, NO EXCITATION/DISTURBANCE
Tend = 10;
N = round(Tend/Ts);
t_state = (0:N)*Ts;
t_input = (0:N-1)*Ts;
x_sim = zeros(n,N+1);
u_sim = zeros(nu,N);
x_sim(:,1) = x_init;
for k = 1:N
    u_sim(:,k) = K5*x_sim(:,k);
    x_sim(:,k+1) = Ad*x_sim(:,k)+Bd*u_sim(:,k);
end

phi_deg = rad2deg(x_sim(3,:));
phi_dot_deg = rad2deg(x_sim(4,:));
theta_abs = pi+x_sim(3,:);
final_state = x_sim(:,end);
final_state_norm = norm(final_state);
peak_u = max(abs(u_sim(:)));
state_cost = sum(sum(x_sim(:,1:N).*(Q_state*x_sim(:,1:N))));
control_cost = sum(sum(u_sim.*(R_input*u_sim)));
J_10s = state_cost+control_cost; % REALIZED finite-horizon cost only
settling_tolerances = [0.01;0.01;deg2rad(1);deg2rad(1)];
within = all(bsxfun(@le,abs(x_sim),settling_tolerances),1);
settling_time = NaN;
for k=1:numel(t_state)
    if all(within(k:end))
        settling_time = t_state(k);
        break;
    end
end
fprintf('\n=== TEN-SECOND NOMINAL PHYSICAL-PLANT EVALUATION ===\n');
fprintf('J_10s = %.9g (state %.9g; input %.9g)\n', ...
    J_10s,state_cost,control_cost);
fprintf('Final phi = %.6f deg; final position = %.6f m\n', ...
    phi_deg(end),final_state(1));
fprintf('Peak |u| = %.6f N (unsaturated); settling time = %.4f s\n', ...
    peak_u,settling_time);
if peak_u>20
    warning('Peak |u| exceeds 20 N; Stage 1 deliberately has NO saturation.');
end

%% 7. SAVE FIVE PLOTS -- SAME OUTPUT SIGNALS AS STAGE 1 PROPS. 1-4
plot_t = {t_state,t_state,t_state,t_state,t_input};
plot_y = {x_sim(1,:),x_sim(2,:),phi_deg,phi_dot_deg,u_sim(1,:)};
labels = {'Position x (m)','Velocity xdot (m/s)', ...
          'phi = theta-pi (deg)','phi dot (deg/s)','Input force u (N)'};
titles = {'Position','Linear Velocity','Body Angle Deviation', ...
          'Angular Velocity','Control Input'};
names = {'01_Position.png','02_LinearVelocity.png', ...
         '03_BodyAnglePhi.png','04_AngularVelocity.png', ...
         '05_ControlInput.png'};
for ii = 1:5
    fig = figure('Name',['Stage 1 - Prop. 5 - ',titles{ii}],'Color','w');
    plot(plot_t{ii},plot_y{ii},'LineWidth',1.7);
    grid on; xlim([0 Tend]);
    xlabel('Time (s)'); ylabel(labels{ii});
    title(['Stage 1 - Proposition 5 - ',titles{ii}]);
    if exist('exportgraphics','file')==2
        exportgraphics(fig,fullfile(outdir,names{ii}),'Resolution',300);
    else
        saveas(fig,fullfile(outdir,names{ii}));
    end
end

%% 8. SAVE GAIN, CERTIFICATE, VALIDATION, METRICS FOR STAGE 2 PROP. 5
result = struct();
% Common objective and its complete certificate (not gamma minimization).
result.design_objective = 'quadratic_cost_with_fixed_dissipativity_bound';
result.gamma_bound = gamma_bound;
result.gamma_is_optimized = false;
result.P_val = P_val; result.Y_val = Y_cost; result.Z_val = Z_val;
result.W0 = W0; result.W_regularizer = W_regularizer;
result.J_bound = J_bound; result.tau = tau_val;
result.P_storage = P_storage; result.BRL = BRL_val;
result.eps_P = eps_P; result.eps_stability = eps_stability;
result.min_eig_P = min_eig_P;
result.min_eig_stability = min_eig_stability;
result.min_eig_gramian = min_eig_gramian;
result.min_eig_effort = min_eig_effort;
result.solver_info = sol.info;

result.stage=1; result.proposition=5;
result.design_type='nominal direct-data quadratic-cost SDP with fixed bounded-real constraint';
result.robust_disturbed_data_LMI_implemented=false;
result.K5=K5; result.gamma=gamma_val;
result.gamma_is_optimized=gamma_is_optimized;
result.solve_mode=solve_mode; result.solver_info=solver_info;
result.X=X_val; result.Q=Q_val; result.Y=Y_val;
result.F=F_val; result.P_storage=P_storage;
result.Acl_data=Acl_data; result.rho_data=rho_data;
result.cl_eigs_data=cl_eigs_data;
result.Ad=Ad; result.Bd=Bd; % POST-DESIGN validation ONLY
result.A=A_true; result.B=B_true;
result.Acl=Acl_true; result.rho_cl=rho_cl; result.cl_eigs=cl_eigs;
result.Ew=Ew; result.Cz=Cz;
result.gamma_data_grid=gamma_data_grid;
result.gamma_true_grid=gamma_true_grid;
result.min_eig_X=min_eig_X; result.min_eig_BRL=min_eig_BRL;
result.equality_residual=equality_residual;
result.acl_mismatch=acl_mismatch;
result.data_residual=dataResidual;
result.data_relative_residual=relativeDataResidual;
result.rank_data=rankData; result.rank_compressed=rankCompressed;
result.cond_data=condData; result.cond_compressed=condCompressed;
result.singular_values=singularValues;
result.eps_X=eps_X;
result.eps_BRL=eps_BRL;
result.data_file=dataFile;
result.Q_state=Q_state; result.R_input=R_input;
result.x_init=x_init; result.x_target=x_target;
result.x_sim=x_sim; result.u_sim=u_sim;
result.t_state=t_state; result.t_input=t_input;
result.phi_deg=phi_deg; result.phi_dot_deg=phi_dot_deg;
result.theta_abs=theta_abs;
result.final_state=final_state; result.final_state_norm=final_state_norm;
result.peak_u=peak_u; result.J_10s=J_10s;
result.state_cost=state_cost; result.control_cost=control_cost;
result.settling_tolerances=settling_tolerances;
result.settling_time=settling_time;
result.Ts=Ts; result.Tend=Tend; result.N=N;
result.M=M; result.m_body=m_body; result.l=l;
result.I_body=I_body; result.b=b; result.g=g; result.Delta=Delta;
result.outdir=outdir;

resultFilename = fullfile(outdir,'SBR_Stage1_Prop5_Result.mat');
save(resultFilename,'result');
% Optional export of the exact nominal input-state data used for this design.
usedDataFilename = fullfile(outdir,'SBR_Stage1_Prop5_UsedData.mat');
save(usedDataFilename,'X0','X1','U0','Ts','Wcompress', ...
    'X0c','X1c','U0c','rankData','condData','dataFile','gamma_bound');
fprintf('Saved Stage 1 Prop. 5 result: %s\n',resultFilename);
fprintf('Saved used data / SVD basis: %s\n',usedDataFilename);
fprintf('Saved five nominal plots in: %s\n',outdir);
end

