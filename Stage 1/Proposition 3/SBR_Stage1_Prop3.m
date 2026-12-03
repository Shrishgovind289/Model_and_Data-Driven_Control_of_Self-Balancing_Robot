function result = SBR_Stage1_Prop3(gamma_bound)
% SBR_STAGE1_PROP3  Nominal model-based dissipativity controller, Stage 1.
%
% Run in MATLAB:
%   result = SBR_Stage1_Prop3;
%
% PURPOSE
%   1. Obtain ONE nominal model-based bounded-real controller K3 using
%      the known ZOH-discretized plant (Ad,Bd), disturbance channel Ew,
%      and performance output Cz. Minimize the common quadratic-cost bound
%      subject to a fixed l2-gain bound (default gamma=2.5).
%   2. Evaluate K3 in a SEPARATE, excitation-free, disturbance-free,
%      unsaturated 10-second stabilization experiment from +45 deg.
%   3. Collect an OPTIONAL nominal 10-second excited input-state dataset
%      using K3 + binary excitation, reserved for later Props. 4 and 5.
%
% PAPER CONVENTIONS (MATCH STAGE 1 PROPOSITIONS 1 AND 2)
%   theta_abs = pi + phi; upright is theta_abs=pi, phi=0.
%   x = [position; velocity; phi; phi_rate].
%   u(k) = K3*x(k) with the feedback sign INCLUDED in K3.
%   Acl = Ad + Bd*K3. NEVER prepend another negative sign.
%   Delta=(M+m)*(I+m*l^2)-(m*l)^2: MINUS c^2, NOT plus.
%
% IMPORTANT
%   Proposition 3 in the paper is a continuous-time dissipativity
%   result; the NUMERICAL IMPLEMENTATION below is a distinct
%   discrete-time bounded-real LMI, as explained in the paper.
%   Ew = 0.05*eye(4), Cz = diag([0.2 0.05 1 0.2]) are selected
%   directly in discrete time (not derived from a continuous-time Ew).
%   The gain bound is for the zero-initial-state input-output map;
%   the +45-degree stabilization test is NOT an induced-gain proof.
%   No actuator saturation or disturbance resets in Stage 1.
%
% DEPENDENCIES
%   YALMIP and SDPT3 for controller design. No Control System Toolbox.

% Choose once for all dissipativity controllers; Prop. 4/5 inherit this
% value from the generated dataset. Never tune independently per proposition.
if nargin<1 || isempty(gamma_bound), gamma_bound = 2.5; end
close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage1_Prop3_Results');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% 1. NOMINAL UPRIGHT LINEARIZED MODEL: SAME AS STAGE 1 PROP. 1
M = 0.5;                % kg, wheel/base mass
m_body = 0.2;           % kg, body mass
l = 0.3;                % m, axle to center of mass
I_body = 0.006;         % kg*m^2, body inertia at COM
b = 0.1;                % N*s/m, viscous drag
g = 9.81;               % m/s^2
Ts = 0.01;              % s
Tend = 10;              % s
N = round(Tend/Ts);

n = 4;
nu = 1;
x_init = [0;0;pi/4;0]; % phi=+45 deg forward lean, upright phi=0
x_target = zeros(n,1);
a = M + m_body;
c = m_body*l;
d = I_body + m_body*l^2;
Delta = a*d-c^2;
assert(Delta>0,'Invalid robot mass-matrix determinant.');

% Linearization about theta_abs = pi + phi, phi = 0.
A = [0, 1, 0, 0;
     0, -d*b/Delta, c*m_body*g*l/Delta, 0;
     0, 0, 0, 1;
     0, -c*b/Delta, a*m_body*g*l/Delta, 0];
B = [0; d/Delta; 0; c/Delta];

% Exact ZOH discretization of the open-loop plant via matrix exponential.
Maug = [A, B; zeros(nu,n+nu)];
Mdisc = expm(Maug*Ts);
Ad = Mdisc(1:n,1:n);
Bd = Mdisc(1:n,n+1:n+nu);

%% 2. DISSIPATIVITY PERFORMANCE SETTINGS FROM THE PRIOR PROP. 3 DESIGN
% w is a four-component discrete-time external process input.
% z = Cz*x is the four-component regulated performance output.
Ew = 0.05*eye(n);
Cz = diag([0.2,0.05,1,0.2]);
nw = size(Ew,2);
nz = size(Cz,1);

% EXACT same synthesis weights as Props. 1 and 2.
Q_state = diag([10,1,300,1]);
R_input = eye(nu);

%% 3. MODEL-BASED QUADRATIC-COST SDP WITH DISSIPATIVITY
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

fprintf('\n=== STAGE 1 / PROPOSITION 3: MODEL-BASED DISSIPATIVITY ===\n');
fprintf('Feedback law: u(k) = K3*x(k), signed K3 =\n'); disp(K3);
fprintf('gamma (certified discrete-time l2-gain upper bound) = %.9g\n',gamma_val);
fprintf('Frequency-grid lower estimate of Hinf norm = %.9g\n',gamma_frequency_grid);
fprintf('rho(Ad+Bd*K3) = %.9f\n',rho_cl);
fprintf('Min eig(X) = %.3e; min eig(BRL) = %.3e; max |Y| = %.3e\n', ...
    min_eig_X,min_eig_BRL,max_abs_Y);

%% 5. NOMINAL 10-SECOND, EXCITATION-FREE STABILIZATION TEST
% No imposed disturbance at 10 s; that belongs to Stage 2/Stage 3.
% No actuator saturation, no position ramp, no parameter variations.
t_state = (0:N)*Ts;
t_input = (0:N-1)*Ts;
x_sim = zeros(n,N+1);
u_sim = zeros(nu,N);
x_sim(:,1) = x_init;
for k = 1:N
    u_sim(:,k) = K3*x_sim(:,k);
    x_sim(:,k+1) = Ad*x_sim(:,k)+Bd*u_sim(:,k);
end

phi_deg = rad2deg(x_sim(3,:));
phi_dot_deg = rad2deg(x_sim(4,:));
theta_abs = pi+x_sim(3,:);
final_state = x_sim(:,end);
final_state_norm = norm(final_state);
peak_u = max(abs(u_sim(:)));

% Same auxiliary 10-second realized cost as Prop. 1/2; no Ts multiplier.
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

fprintf('Nominal 10-second realized quadratic cost J_10s = %.9g\n',J_10s);
fprintf('Final phi = %.6f deg; final position = %.6f m\n', ...
    phi_deg(end),final_state(1));
fprintf('Peak |u| = %.4f N; settling time = %.4f s\n',peak_u,settling_time);
if peak_u>20
    warning('Peak |u| exceeds 20 N; Stage 1 deliberately has NO saturation.');
end

%% 6. OPTIONAL NOMINAL DATA COLLECTION FOR FUTURE PROP. 4 / PROP. 5
% This is a separately documented new design choice, analogous to the
% Stage 1 Prop. 1 -> Prop. 2 data-generation workflow. K3 is NOT
% synthesized from this dataset; it is obtained from known Ad and Bd.
%
% For future direct-data control, U0 MUST contain the actual applied
% input and the dataset must meet rank([U0;X0])=n+nu.
rng(8003,'twister');
u_amp = 0.15;
hold_steps = 8;
excitation_duration = 2;
Nexc = round(excitation_duration/Ts);
num_blocks = ceil(Nexc/hold_steps);
u_blocks = u_amp*(2*(rand(1,num_blocks)>0.5)-1);
u_exc = zeros(nu,N);
if Nexc>0
    exc_repeated = repelem(u_blocks,hold_steps);
    u_exc(1,1:Nexc) = exc_repeated(1:Nexc);
end

x_data = zeros(n,N+1);
u_feedback_data = zeros(nu,N);
u_data = zeros(nu,N);
x_data(:,1) = x_init;
for k = 1:N
    u_feedback_data(:,k) = K3*x_data(:,k);
    u_data(:,k) = u_feedback_data(:,k)+u_exc(:,k);
    x_data(:,k+1) = Ad*x_data(:,k)+Bd*u_data(:,k);
end
X0 = x_data(:,1:N);
X1 = x_data(:,2:N+1);
U0 = u_data;
Z_data = [U0;X0];
rank_data = rank(Z_data);
required_rank = n+nu;
cond_data = cond(Z_data);
data_residual = norm(X1-Ad*X0-Bd*U0,'fro');

fprintf('Auxiliary Prop. 4/5 nominal data: rank %d/%d, cond %.3e, residual %.3e\n', ...
    rank_data,required_rank,cond_data,data_residual);
if rank_data ~= required_rank || ~isfinite(cond_data) || ...
        data_residual > 1e-8*max(1,norm(X1,'fro'))
    error('Auxiliary Prop. 3 data unsuitable for nominal Props. 4/5.');
end

% These matrices are specifically generated with K3 + u_exc, unlike
% the OLD Prop. 4/5 Ktemp data. Do not silently mix the protocols.
dataFilename = fullfile(outdir,'SBR_Stage1_Prop3_DataMatrix.mat');
design_objective = 'quadratic_cost_with_fixed_dissipativity_bound';
save(dataFilename,'X0','X1','U0','Ts','N','rank_data', ...
    'required_rank','cond_data','data_residual','u_amp', ...
    'hold_steps','excitation_duration','u_exc','gamma_bound','design_objective', ...
    'Q_state','R_input','W0','W_regularizer','K3');

%% 7. FIVE STAGE 1 NOMINAL PLOTS (SAME SIGNALS AS PROP. 1/2)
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
    fig = figure('Name',['Stage 1 - Prop. 3 - ',titles{i}],'Color','w');
    plot(plot_t{i},plot_y{i},'LineWidth',1.7);
    grid on; xlim([0 Tend]); xlabel('Time (s)'); ylabel(labels{i});
    title(['Stage 1 - Proposition 3 - ',titles{i}]);
    if exist('exportgraphics','file')==2
        exportgraphics(fig,fullfile(outdir,names{i}),'Resolution',300);
    else
        saveas(fig,fullfile(outdir,names{i}));
    end
end

%% 8. SAVE DESIGN AND SIMULATION RESULTS FOR STAGE 2 REUSE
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

result.stage = 1;
result.proposition = 3;
result.K3 = K3;
result.gamma = gamma_val;
result.gamma_frequency_grid = gamma_frequency_grid;
result.A = A; result.B = B;
result.Ad = Ad; result.Bd = Bd;
result.Ew = Ew; result.Cz = Cz;
result.X = X_val; result.Y = Y_val;
result.Acl = Acl; result.cl_eigs = cl_eigs; result.rho_cl = rho_cl;
result.min_eig_X = min_eig_X;
result.min_eig_BRL = min_eig_BRL;
result.max_abs_Y = max_abs_Y;
result.eps_X = eps_X;
result.eps_BRL = eps_BRL;
result.Q_state = Q_state; result.R_input = R_input;
result.x_init = x_init; result.x_target = x_target;
result.x_sim = x_sim; result.u_sim = u_sim;
result.t_state = t_state; result.t_input = t_input;
result.theta_abs = theta_abs;
result.phi_deg = phi_deg; result.phi_dot_deg = phi_dot_deg;
result.final_state = final_state;
result.final_state_norm = final_state_norm;
result.peak_u = peak_u;
result.J_10s = J_10s;
result.state_cost = state_cost;
result.control_cost = control_cost;
result.settling_tolerances = settling_tolerances;
result.settling_time = settling_time;
result.Ts = Ts; result.Tend = Tend; result.N = N;
result.M = M; result.m_body = m_body; result.l = l;
result.I_body = I_body; result.b = b; result.g = g;
result.Delta = Delta;
result.dataFilename = dataFilename;
result.rank_data = rank_data;
result.cond_data = cond_data;
result.data_residual = data_residual;
result.outdir = outdir;

resultFilename = fullfile(outdir,'SBR_Stage1_Prop3_Result.mat');
save(resultFilename,'result');
fprintf('Saved result: %s\n',resultFilename);
fprintf('Saved nominal data: %s\n',dataFilename);
fprintf('Saved five nominal plots in %s\n',outdir);
end
