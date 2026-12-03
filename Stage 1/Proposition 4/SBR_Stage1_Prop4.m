function result = SBR_Stage1_Prop4(dataFile)
% SBR_STAGE1_PROP4  Data-assisted dissipativity controller: nominal Stage 1.
%
% USAGE:
%   result = SBR_Stage1_Prop4;
%   result = SBR_Stage1_Prop4('C:\path\SBR_Stage1_Prop3_DataMatrix.mat');
%
% REQUIRED INPUT (RUN SBR_Stage1_Prop3 FIRST):
%   SBR_Stage1_Prop3_Results/SBR_Stage1_Prop3_DataMatrix.mat
%   containing X0, X1, U0 and Ts, generated using K3 + binary excitation.
%
% PROPOSITION 4 IS DATA-ASSISTED, NOT DIRECT DATA-DRIVEN:
%   (1) Recover [B_est A_est] = X1*pinv([U0;X0]) from NOMINAL data.
%   (2) Design a discrete-time bounded-real LMI controller on A_est,B_est.
%   (3) Verify and evaluate the signed gain K4 on the TRUE nominal plant.
%   The true model is built ONLY AFTER the synthesis for an independent
%   evaluation; it is NEVER an input to the Proposition 4 optimization.
%
% CONSISTENT CONVENTIONS (STAGE 1 PROPS 1-3):
%   theta_absolute = pi + phi; upright phi = 0.
%   x=[position; velocity; phi; phi_dot]; initial phi=+45 deg.
%   u(k)=K4*x(k); closed-loop Acl=Ad+Bd*K4. NO EXTRA MINUS SIGN.
%   Delta=(M+m)*(I+m*l^2)-(m*l)^2, with MINUS c^2.
%   Ts=0.01 seconds; 10-second nominal stabilization experiment.
%   No disturbance kick, no process noise, no saturation, no tracking ramp.
%
% PERFORMANCE FORMULATION:
%   E_w=0.05*I4; z=Cz*x; Cz=diag([0.2 0.05 1 0.2]).
%   Minimize gamma with the SAME discrete-time scaled bounded-real LMI
%   and Y elementwise bound as SBR_Stage1_Prop3.m.
%   The gain bound is for zero initial state. The +45-degree test is not
%   a verification of an induced l2 gain or a nonlinear recovery test.
%
% DEPENDENCIES: MATLAB, YALMIP, SDPT3. Control System Toolbox not needed.

close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage1_Prop4_Results');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% 1. LOAD NOMINAL EXCITED DATA PRODUCED BY STAGE 1 PROP. 3
if nargin < 1 || isempty(dataFile)
    fileName = 'SBR_Stage1_Prop3_DataMatrix.mat';
    dataFile = '';
    searchDirs = { ...
        fullfile(scriptDir,'SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','Proposition 3','SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','..','Stage 1','Proposition 3','SBR_Stage1_Prop3_Results'), ...
        fullfile(scriptDir,'..','..','Stage 1','Proposition 3'), ...
        fullfile(pwd,'SBR_Stage1_Prop3_Results'), ...
        fullfile(pwd,'Stage 1','Proposition 3','SBR_Stage1_Prop3_Results'), ...
        scriptDir, pwd};
    prop3Script = which('SBR_Stage1_Prop3');
    if ~isempty(prop3Script)
        searchDirs{end+1} = fullfile(fileparts(prop3Script),'SBR_Stage1_Prop3_Results');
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
    error(['Stage 1 Prop. 3 data not found. Run SBR_Stage1_Prop3, ' ...
           'then pass the path to SBR_Stage1_Prop3_DataMatrix.mat ' ...
           'explicitly if the two scripts are in different folders.']);
end
dataFile = char(dataFile);
fprintf('\nLoading nominal input-state data: %s\n',dataFile);
D = load(dataFile,'X0','X1','U0','Ts');  % DO NOT import Ad or Bd.
required = {'X0','X1','U0','Ts'};
assert(all(isfield(D,required)), 'Input MAT must contain X0, X1, U0, Ts.');
X0 = D.X0; X1 = D.X1; U0 = D.U0; Ts = D.Ts;
[n,Tdata] = size(X0);
[nu,Tu] = size(U0);
assert(n==4 && nu==1,'Expected four states and one input.');
assert(Tdata==1000 && Tu==Tdata && isequal(size(X1),size(X0)), ...
    'Expected 1000 nominal 4-state/1-input transitions.');
assert(isscalar(Ts) && isfinite(Ts) && abs(Ts-0.01)<1e-12, ...
    'Expected Ts=0.01 seconds to match the Stage 1 experiment.');
assert(all(isfinite([X0(:);X1(:);U0(:)])), ...
    'Loaded data contain NaN or Inf.');

%% 2. VERIFY DATA INFORMATIVENESS AND RECOVER THE DISCRETE-TIME MODEL
% This identification step DEFINES data-assisted Proposition 4.
% DO NOT skip it, and do not substitute the analytical plant here.
Z_data = [U0;X0];  % ordering [input; state] is essential
requiredRank = n+nu;
singularValues = svd(Z_data);
rankTol = max(size(Z_data))*eps(singularValues(1));
rankData = sum(singularValues > rankTol);
condData = singularValues(1)/singularValues(end);
if rankData ~= requiredRank
    error('Data is not informative: rank([U0;X0])=%d, required=%d.', ...
        rankData,requiredRank);
end
if ~isfinite(condData) || condData>1e8
    warning('Input-state matrix is poorly conditioned (cond=%.3e).',condData);
end

% X1=[B_est A_est]*[U0;X0]; pinv returns the minimum-norm LS estimate.
AB_est = X1*pinv(Z_data,rankTol);
B_est = AB_est(:,1:nu);
A_est = AB_est(:,nu+1:nu+n);
residualMatrix = X1 - A_est*X0 - B_est*U0;
residualFro = norm(residualMatrix,'fro');
relativeResidual = residualFro/max(1,norm(X1,'fro'));
if relativeResidual>1e-7
    error(['The imported data are not consistent with a single exact ' ...
           'nominal LTI model (relative LS residual %.3e).'],relativeResidual);
end

fprintf('\n=== STAGE 1 / PROP. 4: NOMINAL MODEL RECOVERY ===\n');
fprintf('Data samples %d; rank([U0;X0])=%d/%d; cond=%.3e\n', ...
    Tdata,rankData,requiredRank,condData);
fprintf('Recovery residual ||X1-Aest*X0-Best*U0||_F = %.3e\n',residualFro);
fprintf('Recovered A_est = \n'); disp(A_est);
fprintf('Recovered B_est = \n'); disp(B_est);

%% 3. PROPOSITION 4 DATA-ASSISTED BOUNDED-REAL OPTIMIZATION
% SAME performance channels and discrete-time LMI as nominal Prop. 3.
Ew = 0.05*eye(n);
Cz = diag([0.2,0.05,1,0.2]);
nw = size(Ew,2);
nz = size(Cz,1);
Q_state = diag([10,1,300,1]);   % evaluation metric only
R_input = eye(nu);              % evaluation metric only
x_init = [0;0;pi/4;0];
x_target = zeros(n,1);

if exist('sdpvar','file')~=2 || exist('optimize','file')~=2
    error('YALMIP with SDPT3 is required for the bounded-real LMI.');
end
X = sdpvar(n,n,'symmetric');
Y = sdpvar(nu,n,'full');       % Y=K4*X, signed feedback
Gamma = sdpvar(1,1);
F = A_est*X + B_est*Y;       % DATA-ASSISTED recovered model
BRL = [ X,             F,              Ew,              zeros(n,nz);
        F',            X,              zeros(n,nw),   X*Cz';
        Ew',           zeros(nw,n),    Gamma*eye(nw), zeros(nw,nz);
        zeros(nz,n),  Cz*X,           zeros(nz,nw),  Gamma*eye(nz) ];

eps_X = 1e-5;
eps_BRL = 1e-5;
gamma_min = 1e-4;
Ymax = 5;  % identical to Stage 1 Prop. 3 (elementwise, not gain bound)
constraints = [X >= eps_X*eye(n), ...
               Gamma >= gamma_min, ...
               BRL >= eps_BRL*eye(size(BRL,1)), ...
               -Ymax <= Y <= Ymax];
ops = sdpsettings('solver','sdpt3','verbose',1);
sol = optimize(constraints,Gamma,ops);
if sol.problem ~= 0
    error('Stage 1 Prop. 4 data-assisted SDP failed: %s',sol.info);
end

%% 4. VERIFY THE RECOVERED-MODEL CERTIFICATE AND GAIN
X_val = value(X); X_val = (X_val+X_val')/2;
Y_val = value(Y);
gamma_val = value(Gamma);
if any(~isfinite([X_val(:);Y_val(:);gamma_val]))
    error('Solver returned a nonfinite certificate.');
end
F_val = A_est*X_val+B_est*Y_val;
BRL_val = [ X_val,         F_val,             Ew,               zeros(n,nz);
            F_val',        X_val,             zeros(n,nw),     X_val*Cz';
            Ew',           zeros(nw,n),       gamma_val*eye(nw), zeros(nw,nz);
            zeros(nz,n),   Cz*X_val,          zeros(nz,nw),    gamma_val*eye(nz) ];
BRL_val = (BRL_val+BRL_val')/2;
min_eig_X = min(eig(X_val));
min_eig_BRL = min(eig(BRL_val));
max_abs_Y = max(abs(Y_val(:)));
constraintTol = 1e-6*max(1,norm(BRL_val,'fro'));
if min_eig_X < eps_X-constraintTol || ...
        min_eig_BRL < eps_BRL-constraintTol || ...
        gamma_val < gamma_min-constraintTol || max_abs_Y>Ymax+constraintTol
    error('Prop. 4 bounded-real certificate failed numerical checks.');
end
if rcond(X_val)<=1e-12
    error('Recovered X is too ill-conditioned to obtain K4.');
end

K4 = Y_val/X_val;         % SIGNED GAIN: u(k)=K4*x(k)
Acl_est = A_est+B_est*K4;
cl_eigs_est = eig(Acl_est);
rho_est = max(abs(cl_eigs_est));
if ~(rho_est<1)
    error('Recovered-model closed loop is not Schur stable.');
end

omegaGrid = linspace(0,pi,1001);
gainGridEst = nan(size(omegaGrid));
for iw=1:numel(omegaGrid)
    G = Cz*((exp(1i*omegaGrid(iw))*eye(n)-Acl_est)\Ew);
    gainGridEst(iw) = max(svd(G));
end
gamma_est_grid = max(gainGridEst);
if gamma_est_grid>gamma_val+1e-4*max(1,gamma_val)
    error('Estimated-model frequency-grid gain exceeds the SDP bound.');
end

fprintf('\n=== PROPOSITION 4 BOUNDED-REAL CONTROLLER ===\n');
fprintf('Feedback law: u(k)=K4*x(k), signed gain K4 = \n'); disp(K4);
fprintf('Bound gamma (RECOVERED model) = %.9g\n',gamma_val);
fprintf('Recovered-model grid gain estimate = %.9g\n',gamma_est_grid);
fprintf('rho(A_est+B_est*K4)=%.9f\n',rho_est);
fprintf('Minimum eigenvalues: X=%.3e; BRL=%.3e\n',min_eig_X,min_eig_BRL);

%% 5. INDEPENDENT PHYSICAL PLANT FOR NOMINAL EVALUATION ONLY
% IMPORTANT: Ad and Bd are constructed AFTER the SDP solved. Neither
% matrix was used in recovery or synthesis. We propagate the ACTUAL
% nominal plant here, not just the estimated-model closed-loop map.
M = 0.5; m_body = 0.2; l = 0.3; I_body = 0.006; b = 0.1; g = 9.81;
a = M+m_body;
c = m_body*l;
d = I_body+m_body*l^2;
Delta = a*d-c^2;
assert(Delta>0,'Invalid physical mass-matrix determinant.');
A_true = [0,1,0,0;
          0,-d*b/Delta,c*m_body*g*l/Delta,0;
          0,0,0,1;
          0,-c*b/Delta,a*m_body*g*l/Delta,0];
B_true = [0;d/Delta;0;c/Delta];
Maug = [A_true,B_true;zeros(nu,n+nu)];
Mdisc = expm(Maug*Ts);
Ad = Mdisc(1:n,1:n);
Bd = Mdisc(1:n,n+1:n+nu);

modelErrorA = norm(A_est-Ad,'fro');
modelErrorB = norm(B_est-Bd,'fro');
Acl_true = Ad+Bd*K4;
cl_eigs_true = eig(Acl_true);
rho_true = max(abs(cl_eigs_true));
if ~(rho_true<1)
    error('K4 stabilizes estimated model but not actual nominal plant.');
end

% Numerical only: gamma above certifies estimated model. For exact data,
% recovered and physical models should agree within numeric tolerance.
gainGridTrue = nan(size(omegaGrid));
for iw=1:numel(omegaGrid)
    G = Cz*((exp(1i*omegaGrid(iw))*eye(n)-Acl_true)\Ew);
    gainGridTrue(iw) = max(svd(G));
end
gamma_true_grid = max(gainGridTrue);
if modelErrorA>1e-5 || modelErrorB>1e-5
    error(['Nominal Stage 1 model recovery does not agree with the ' ...
           'corrected physical plant (||dA||=%.3e, ||dB||=%.3e). ' ...
           'Check the data-generation model and its angle convention.'], ...
          modelErrorA,modelErrorB);
end
fprintf('Model recovery errors: ||Aest-Ad||_F=%.3e, ||Best-Bd||_F=%.3e\n', ...
    modelErrorA,modelErrorB);
fprintf('rho(Ad+Bd*K4)=%.9f; physical-plant grid gain=%.9g\n', ...
    rho_true,gamma_true_grid);

%% 6. TEN-SECOND NOMINAL STABILIZATION: TRUE PLANT, NO EXCITATION
Tend = 10;
N = round(Tend/Ts);
t_state = (0:N)*Ts;
t_input = (0:N-1)*Ts;
x_sim = zeros(n,N+1);
u_sim = zeros(nu,N);
x_sim(:,1) = x_init;
for k=1:N
    u_sim(:,k) = K4*x_sim(:,k);  % signed feedback, NO saturation
    x_sim(:,k+1) = Ad*x_sim(:,k) + Bd*u_sim(:,k);
end

phi_deg = rad2deg(x_sim(3,:));
phi_dot_deg = rad2deg(x_sim(4,:));
theta_abs = pi+x_sim(3,:);
final_state = x_sim(:,end);
final_state_norm = norm(final_state);
peak_u = max(abs(u_sim(:)));
state_cost = sum(sum(x_sim(:,1:N).*(Q_state*x_sim(:,1:N))));
control_cost = sum(sum(u_sim.*(R_input*u_sim)));
J_10s = state_cost+control_cost; % actual realized cost, NOT the objective
settling_tolerances = [0.01;0.01;deg2rad(1);deg2rad(1)];
within = all(bsxfun(@le,abs(x_sim),settling_tolerances),1);
settling_time = NaN;
for k=1:numel(t_state)
    if all(within(k:end))
        settling_time = t_state(k);
        break;
    end
end
fprintf('\n=== TEN-SECOND NOMINAL EVALUATION ON PHYSICAL PLANT ===\n');
fprintf('J_10s = %.9g (state %.9g, input %.9g)\n', ...
    J_10s,state_cost,control_cost);
fprintf('Final phi = %.6f deg; position = %.6f m\n', ...
    phi_deg(end),final_state(1));
fprintf('Peak |u| = %.6f N (NO saturation); settling time = %.4f s\n', ...
    peak_u,settling_time);
if peak_u>20
    warning('Peak |u| exceeds 20 N. Stage 1 intentionally has NO saturation.');
end

%% 7. FIVE PLOTS: SAME NOMINAL SIGNALS AS STAGE 1 PROPS. 1-3
plot_t = {t_state,t_state,t_state,t_state,t_input};
plot_y = {x_sim(1,:),x_sim(2,:),phi_deg,phi_dot_deg,u_sim(1,:)};
labels = {'Position x (m)','Velocity xdot (m/s)', ...
          'phi = theta-pi (deg)','phi dot (deg/s)','Input force u (N)'};
titles = {'Position','Linear Velocity','Body Angle Deviation', ...
          'Angular Velocity','Control Input'};
names = {'01_Position.png','02_LinearVelocity.png', ...
         '03_BodyAnglePhi.png','04_AngularVelocity.png', ...
         '05_ControlInput.png'};
for ii=1:5
    fig=figure('Name',['Stage 1 - Prop. 4 - ',titles{ii}],'Color','w');
    plot(plot_t{ii},plot_y{ii},'LineWidth',1.7);
    grid on;
    xlim([0 Tend]);
    xlabel('Time (s)'); ylabel(labels{ii});
    title(['Stage 1 - Proposition 4 - ',titles{ii}]);
    if exist('exportgraphics','file')==2
        exportgraphics(fig,fullfile(outdir,names{ii}),'Resolution',300);
    else
        saveas(fig,fullfile(outdir,names{ii}));
    end
end

%% 8. SAVE FOR LATER STAGE 2 PROP. 4 (SAME STYLE AS PROP. 3)
result = struct();
result.stage=1; result.proposition=4;
result.K4=K4; result.gamma=gamma_val;
result.A_est=A_est; result.B_est=B_est;
result.Acl_est=Acl_est; result.rho_est=rho_est;
result.cl_eigs_est=cl_eigs_est;
result.A=A_true; result.B=B_true;
result.Ad=Ad; result.Bd=Bd;       % post-design evaluation models ONLY
result.Acl=Acl_true; result.cl_eigs=cl_eigs_true; result.rho_cl=rho_true;
result.Ew=Ew; result.Cz=Cz;
result.X=X_val; result.Y=Y_val;
result.min_eig_X=min_eig_X; result.min_eig_BRL=min_eig_BRL;
result.Ymax=Ymax; result.eps_X=eps_X;
result.eps_BRL=eps_BRL; result.gamma_min=gamma_min;
result.gamma_est_grid=gamma_est_grid;
result.gamma_true_grid=gamma_true_grid;
result.rank_data=rankData; result.cond_data=condData;
result.data_residual=residualFro;
result.data_relative_residual=relativeResidual;
result.model_error_A=modelErrorA; result.model_error_B=modelErrorB;
result.data_file=dataFile;
result.Q_state=Q_state; result.R_input=R_input;
result.x_init=x_init; result.x_target=x_target;
result.x_sim=x_sim; result.u_sim=u_sim;
result.t_state=t_state; result.t_input=t_input;
result.theta_abs=theta_abs;
result.phi_deg=phi_deg; result.phi_dot_deg=phi_dot_deg;
result.final_state=final_state; result.final_state_norm=final_state_norm;
result.peak_u=peak_u; result.J_10s=J_10s;
result.state_cost=state_cost; result.control_cost=control_cost;
result.settling_tolerances=settling_tolerances;
result.settling_time=settling_time;
result.Ts=Ts; result.Tend=Tend; result.N=N;
result.M=M; result.m_body=m_body; result.l=l;
result.I_body=I_body; result.b=b; result.g=g; result.Delta=Delta;
result.outdir=outdir;

resultFilename = fullfile(outdir,'SBR_Stage1_Prop4_Result.mat');
save(resultFilename,'result');
modelFilename = fullfile(outdir,'SBR_Stage1_Prop4_RecoveredModel.mat');
save(modelFilename,'A_est','B_est','Ts','rankData','condData', ...
    'relativeResidual','modelErrorA','modelErrorB','dataFile');
fprintf('Saved Stage 1 Proposition 4 results: %s\n',resultFilename);
fprintf('Saved recovered data-assisted model: %s\n',modelFilename);
fprintf('Saved five nominal plots in: %s\n',outdir);
end
