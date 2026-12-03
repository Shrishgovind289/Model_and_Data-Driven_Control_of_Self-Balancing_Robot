clc;
clear;
close all;

%% STAGE 1 - PROPOSITION 1: MODEL-BASED LMI WITH QUADRATIC-COST OBJECTIVE
% This script DOES NOT use dlqr, lqr, dare, or a Riccati iteration.
%
% PAPER CONVENTIONS:
%   Absolute angle theta = pi + phi; upright is theta = pi, phi = 0.
%   Controller state x = [position; position_rate; phi; phi_rate].
%   Signed feedback law u(k) = K1*x(k), Acl = Ad + Bd*K1.
%
% Synthesis uses ONLY the known discrete-time plant (Ad,Bd).
% Proposition 1's stability LMI is retained. An LQR-inspired convex
% performance objective and two performance LMIs select a gain among
% the stabilizing solutions. This is NOT merely minimizing trace(P).
%
% TWO SEPARATE IDEAL 10-SECOND RUNS:
%   1. Data collection: K1 feedback + known binary excitation (0-2 s),
%      then K1 feedback only (2-10 s). Saves X0, X1, U0 for Prop. 2.
%   2. Fair evaluation: K1 feedback ONLY for all 10 s; no excitation.
%      Its plots and metrics can be compared to Prop. 2's evaluation.
% No process disturbance, measurement noise, or actuator saturation.
% NOTE: The paper's older Ktemp-based collection description will need
% updating if this K1-based collection procedure is used in the paper.

%% 1. PAPER'S PHYSICAL PARAMETERS AND UPRIGHT LINEARIZED MODEL
M = 0.5;                       % kg, wheel/base mass
m_body = 0.2;                  % kg, body mass
l = 0.3;                       % m, axle to body center of mass
I_body = 0.006;                % kg*m^2, body inertia about COM
b = 0.1;                       % N*s/m, viscous drag
g = 9.81;                      % m/s^2
Ts = 0.01;                     % seconds
Tend = 10;                     % seconds
N = round(Tend/Ts);

% Paper equations (113)-(124), with theta = pi + phi:
%   (M+m)*xdd - (m*l)*phidd + b*xd = u
%   -(m*l)*xdd + (I+m*l^2)*phidd = m*g*l*phi

a = M + m_body;
c = m_body*l;
d = I_body + m_body*l^2;
Delta = a*d - c^2;           % IMPORTANT: minus, not plus
assert(Delta > 0,'Invalid physical model determinant.');

A = [0, 1, 0, 0;
     0, -d*b/Delta, c*m_body*g*l/Delta, 0;
     0, 0, 0, 1;
     0, -c*b/Delta, a*m_body*g*l/Delta, 0];
B = [0; d/Delta; 0; c/Delta];

n = size(A,1);
nu = size(B,2);
x_init = [0; 0; pi/4; 0];    % phi=+45 deg; theta_abs=225 deg
x_target = zeros(n,1);

%% 2. EXACT ZERO-ORDER HOLD (NO TOOLBOX DEPENDENCY)
Maug = [A, B; zeros(nu,n+nu)];
Mdisc = expm(Maug*Ts);
Ad = Mdisc(1:n,1:n);
Bd = Mdisc(1:n,n+1:n+nu);

%% 3. COMMON PHYSICALLY MOTIVATED PERFORMANCE WEIGHTS
% Both Prop. 1 and Prop. 2 use EXACTLY these settings.
% State weight order = [position, velocity, upright-angle error, rate].
% Large angle weighting prioritizes upright regulation.
% Control weight discourages unnecessarily large wheel force.
Q_state = diag([10, 1, 300, 1]);
R_input = eye(nu);

% W0 specifies the initial-condition Gramian used to design for x_init.
% The small positive-definite regularizer avoids degeneracy and means
% the objective also considers small perturbations of the initial state.
W_regularizer = 1e-4;
W0 = x_init*x_init' + W_regularizer*eye(n);

% For F=(Ad+Bd*K)*P, the covariance inequality
%   P >= W0 + (Ad+Bd*K)*P*(Ad+Bd*K)'
% bounds the infinite-horizon state Gramian from W0.
% With Y=K*P and Z >= K*P*K', the convex objective
%   trace(Q_state*P) + trace(R_input*Z)
% bounds the corresponding infinite-horizon quadratic cost.
% With positive-definite W0, these constraints also enforce stability.

%% 4. PROPOSITION 1 LMI + LQR-INSPIRED CONVEX OBJECTIVE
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
fprintf('\n=== STAGE 1 / PROP. 1: QUADRATIC-COST LMI ===\n');
fprintf('Signed K1 (u=K1*x):\n'); disp(K1);
fprintf('rho(Ad+Bd*K1) = %.9f\n',rho_cl);
fprintf('Optimal quadratic-cost upper bound J_bound = %.9g\n',J_bound);
fprintf('min eig(P) = %.3e; stability = %.3e; gramian = %.3e; effort = %.3e\n', ...
    min_eig_P,min_eig_stability,min_eig_gramian,min_eig_effort);

%% 5. SEPARATE 10-SECOND DATA-COLLECTION EXPERIMENT
% Data are exact LTI data; excitation is a KNOWN applied input, not noise.
% The final LMI gain is used for collection here, not paper's Ktemp.
rng(8001,'twister');
u_amp = 0.15;
hold_steps = 8;
excitation_duration = 2;
Nexc = round(excitation_duration/Ts);
assert(Nexc <= N,'Invalid excitation duration.');
u_exc = zeros(nu,N);
num_blocks = ceil(Nexc/hold_steps);
u_blocks = u_amp*(2*(rand(1,num_blocks)>0.5)-1);
if Nexc > 0
    exc_repeated = repelem(u_blocks,hold_steps);
    u_exc(1,1:Nexc) = exc_repeated(1:Nexc);
end

x_data = zeros(n,N+1);
u_feedback_data = zeros(nu,N);
u_data = zeros(nu,N);
x_data(:,1) = x_init;
for k = 1:N
    u_feedback_data(:,k) = K1*x_data(:,k);
    u_data(:,k) = u_feedback_data(:,k) + u_exc(:,k);
    x_data(:,k+1) = Ad*x_data(:,k)+Bd*u_data(:,k);
end

X0 = x_data(:,1:N);
X1 = x_data(:,2:N+1);
U0 = u_data(:,1:N);       % ACTUAL applied input, includes excitation
Z_data = [U0;X0];
rank_data = rank(Z_data);
required_rank = n+nu;
cond_data = cond(Z_data);
data_residual = norm(X1-Ad*X0-Bd*U0,'fro');
fprintf('Data rank = %d (required %d), cond = %.3e, model residual = %.3e\n', ...
    rank_data,required_rank,cond_data,data_residual);
if rank_data < required_rank || ~isfinite(cond_data) || ...
        data_residual > 1e-8*max(1,norm(X1,'fro'))
    error('Prop. 1 data are not usable for Prop. 2.');
end

% ONLY the measured dataset and sampling time need to be loaded by Prop. 2.
save('SBR_Stage1_Prop1_DataMatrix.mat', ...
    'X0','X1','U0','Ts','N','rank_data','required_rank', ...
    'cond_data','data_residual','u_amp','hold_steps','excitation_duration');

%% 6. FAIR, EXCITATION-FREE 10-SECOND BALANCING EVALUATION
% This matches Proposition 2's nominal evaluation conditions.
t_state = (0:N)*Ts;
t_input = (0:N-1)*Ts;
x_sim = zeros(n,N+1);
u_sim = zeros(nu,N);
x_sim(:,1) = x_init;
for k = 1:N
    u_sim(:,k) = K1*x_sim(:,k);
    x_sim(:,k+1) = Ad*x_sim(:,k)+Bd*u_sim(:,k);
end

theta_abs = pi+x_sim(3,:);
phi_deg = rad2deg(x_sim(3,:));
phi_dot_deg = rad2deg(x_sim(4,:));
final_state = x_sim(:,end);
final_state_norm = norm(final_state);
peak_u = max(abs(u_sim(:)));

% Evaluate the SAME finite-horizon quadratic cost in both scripts.
state_cost = sum(sum(x_sim(:,1:N).*(Q_state*x_sim(:,1:N))));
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

save('SBR_Stage1_Prop1_LQRInspired_Result.mat', ...
    'K1','P_val','Y_val','Z_val','J_bound','J_10s','state_cost', ...
    'control_cost','Q_state','R_input','W0','W_regularizer', ...
    'min_eig_P','min_eig_stability','min_eig_gramian', ...
    'min_eig_effort','rho_cl','cl_eigs','Acl','A','B','Ad','Bd', ...
    'M','m_body','l','I_body','b','g','a','c','d','Delta', ...
    'x_init','x_target','x_sim','u_sim','theta_abs','phi_deg', ...
    'phi_dot_deg','x_data','u_data','u_feedback_data','u_exc', ...
    't_state','t_input','Ts','Tend','N','final_state','final_state_norm', ...
    'peak_u','settling_tolerances','settling_time','rank_data','cond_data');

%% 7. FIVE PLOTS: EXCITATION-FREE TEST (FAIR PROP. 1/2 COMPARISON)
outdir = 'SBR_Stage1_Prop1_LQRInspired_Plots';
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
    fig = figure('Name',['Prop. 1 - ',titles{i}],'Color','w');
    plot(plot_t{i},plot_y{i},'LineWidth',1.7);
    grid on; xlim([0 Tend]); xlabel('Time (s)'); ylabel(labels{i});
    title(['Stage 1 - Proposition 1 - ',titles{i}]);
    if exist('exportgraphics','file') == 2
        exportgraphics(fig,fullfile(outdir,names{i}),'Resolution',300);
    else
        saveas(fig,fullfile(outdir,names{i}));
    end
end
fprintf('Saved dataset, Prop. 1 LQR-inspired result, and five evaluation plots.\n');
