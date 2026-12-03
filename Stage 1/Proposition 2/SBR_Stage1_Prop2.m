clc;
clear;
close all;

%% STAGE 1 - PROPOSITION 2: DATA-DRIVEN LMI WITH QUADRATIC-COST OBJECTIVE
% INPUT: SBR_Stage1_Prop1_DataMatrix.mat (X0, X1, U0, Ts ONLY).
% NO loading/using Ad, Bd, A, B, or the Prop. 1 result file.
% NO use of dlqr, lqr, dare, Riccati iterations, or model identification.
%
% PAPER CONVENTIONS:
%   theta = pi+phi, upright at theta=pi and phi=0.
%   State x=[position; velocity; phi; phi_rate].
%   Signed feedback u(k)=K_data*x(k).
%
% The nominal noiseless data relation and full-row-rank condition must
% hold for the computed data-dependent closed-loop map to be valid.
% This is a DATA-IMPLIED nominal simulation, NOT hardware validation.
% State/effort objectives and evaluation conditions MATCH Prop. 1.

%% 1. LOAD ONLY THE DATA MATRICES PRODUCED BY STAGE 1 PROP. 1
script_dir = fileparts(mfilename('fullpath'));
candidate_dirs = {script_dir, pwd, ...
    fullfile(script_dir,'..','Proposition 1'), ...
    fullfile(script_dir,'Proposition 1'), ...
    fullfile(pwd,'..','Proposition 1'), ...
    'C:\Users\shris\Desktop\CPE 800 Project\Stage 1\Proposition 1'};
file_data = '';
for id = 1:numel(candidate_dirs)
    candidate = fullfile(candidate_dirs{id},'SBR_Stage1_Prop1_DataMatrix.mat');
    if isfile(candidate)
        file_data = candidate;
        break;
    end
end
if isempty(file_data)
    error('Missing Stage 1 data matrix MAT file. Run Proposition 1 first.');
end
fprintf('Loading data ONLY from %s\n',file_data);
D = load(file_data,'X0','X1','U0','Ts');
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
fprintf('\n=== STAGE 1 / PROP. 2: DATA-DRIVEN QUADRATIC-COST LMI ===\n');
fprintf('Signed K2 (u=K2*x):\n'); disp(K_data);
fprintf('Data-implied closed-loop spectral radius: %.9f\n',rho_cl);
fprintf('Optimized quadratic-cost upper bound J_bound = %.9g\n',J_bound);
fprintf('min eig(P) = %.3e; stab = %.3e; gramian = %.3e; effort = %.3e\n', ...
    min_eig_P,min_eig_stability,min_eig_gramian,min_eig_effort);
fprintf('Residuals (X0c*Q-P, U0c*Q-Y) = (%.3e, %.3e)\n', ...
    residual_P,residual_Y);

%% 5. DATA-ONLY NOMINAL 10-SECOND BALANCING TEST (NO EXCITATION)
Tend = 10;
Ntest = round(Tend/Ts);
t_state = (0:Ntest)*Ts;
t_input = (0:Ntest-1)*Ts;
x_sim = zeros(n,Ntest+1);
u_sim = zeros(nu,Ntest);
x_sim(:,1) = x_init;
for k = 1:Ntest
    u_sim(:,k) = K_data*x_sim(:,k);   % signed feedback
    x_sim(:,k+1) = Acl_dd*x_sim(:,k); % data-implied nominal dynamics
end

phi_deg = rad2deg(x_sim(3,:));
phi_dot_deg = rad2deg(x_sim(4,:));
theta_abs = pi+x_sim(3,:);
final_state = x_sim(:,end);
final_state_norm = norm(final_state);
peak_u = max(abs(u_sim(:)));
state_cost = sum(sum(x_sim(:,1:Ntest).*(Q_state*x_sim(:,1:Ntest))));
control_cost = sum(sum(u_sim.*(R_input*u_sim)));
J_10s = state_cost+control_cost;

settling_tolerances = [0.01;0.01;deg2rad(1);deg2rad(1)];
within = all(abs(x_sim)<=settling_tolerances,1);
settling_time = NaN;
for k = 1:numel(t_state)
    if all(within(k:end))
        settling_time = t_state(k);
        break;
    end
end

fprintf('10-second feedback-only cost J_10s = %.9g (state %.9g, input %.9g)\n', ...
    J_10s,state_cost,control_cost);
fprintf('Final phi = %.6f deg; absolute theta = %.6f deg\n', ...
    phi_deg(end),rad2deg(theta_abs(end)));
fprintf('Peak |u| = %.4f N (NO saturation); settling time = %.4f s\n', ...
    peak_u,settling_time);
if peak_u > 20
    warning('Peak |u| exceeds 20 N. Stage 1 intentionally has NO saturation.');
end

save('SBR_Stage1_Prop2_LQRInspired_Result.mat', ...
    'K_data','Q_val','P_val','Y_val','Z_val','Acl_dd', ...
    'cl_eigs','rho_cl','J_bound','J_10s','state_cost','control_cost', ...
    'Q_state','R_input','W0','W_regularizer','rank_data','required_rank', ...
    'Tc','min_eig_P','min_eig_stability','min_eig_gramian', ...
    'min_eig_effort','residual_P','residual_Y','x_sim','u_sim', ...
    't_state','t_input','Ts','Tend','Ntest','x_init','x_target', ...
    'theta_abs','phi_deg','phi_dot_deg','final_state','final_state_norm', ...
    'peak_u','settling_tolerances','settling_time');

%% 6. FIVE PLOTS: SAME 10-SECOND NO-EXCITATION TEST AS PROP. 1
outdir = 'SBR_Stage1_Prop2_LQRInspired_Plots';
if ~exist(outdir,'dir'), mkdir(outdir); end
plot_t = {t_state,t_state,t_state,t_state,t_input};
plot_y = {x_sim(1,:),x_sim(2,:),phi_deg,phi_dot_deg,u_sim(1,:)};
labels = {'Position x (m)','Velocity xdot (m/s)', ...
          'phi = theta-pi (deg)','phi dot (deg/s)','Input force u (N)'};
titles = {'Position','Linear Velocity','Body Angle Deviation', ...
          'Angular Velocity','Control Input'};
names = {'01_Position.png','02_LinearVelocity.png', ...
         '03_BodyAnglePhi.png','04_AngularVelocity.png', ...
         '05_ControlInput.png'};
for i = 1:5
    fig = figure('Name',['Prop. 2 - ',titles{i}],'Color','w');
    plot(plot_t{i},plot_y{i},'LineWidth',1.7);
    grid on; xlim([0 Tend]); xlabel('Time (s)'); ylabel(labels{i});
    title(['Stage 1 - Proposition 2 - ',titles{i}]);
    if exist('exportgraphics','file') == 2
        exportgraphics(fig,fullfile(outdir,names{i}),'Resolution',300);
    else
        saveas(fig,fullfile(outdir,names{i}));
    end
end
fprintf('Saved Prop. 2 result and five plots. No Prop. 1 Result MAT was loaded.\n');
