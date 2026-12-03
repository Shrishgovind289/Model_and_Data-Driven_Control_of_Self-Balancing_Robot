function result = SBR_Stage3_Prop2(stage2DataFile, stage2ResultFile, caseFile)
% Single-plant direct data-driven redesign using full 30 s Stage 2 Prop 2 data.
% No model recovery, added excitation, multi-scenario LMI or holdout plant.
% Physical model and old gain are used only AFTER synthesis for validation.
close all;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
outdir = fullfile(scriptDir,'SBR_Stage3_Prop2_Results');
if nargin<1 || isempty(stage2DataFile)
    stage2DataFile = locateProjectFile('SBR_Stage2_Prop2_DataMatrix.mat',scriptDir,'Stage 2','SBR_Stage2_Prop2');
    if isempty(stage2DataFile)
        stage2DataFile = locateFile('SBR_Stage2_Prop2_DataMatrix.mat',{pwd,scriptDir,fullfile(pwd,'SBR_Stage2_Prop2_Results'),fullfile(scriptDir,'..','SBR_Stage2_Prop2_Results')});
    end
end
assert(~isempty(stage2DataFile) && isfile(stage2DataFile),'Stage 2 Prop 2 data missing. Supply exact MAT path.');
D = load(stage2DataFile);
assert(isfield(D,'stage1DataFile') && isfield(D,'Q_state') && isfield(D,'R_input'), 'Run the revised Stage 2 synthesis script first.');
fields = {'X0','X1','U0','Ts','sourceStage','sourceProposition','data_valid','validTransitions','collection_duration','u_amp','excitation_duration','I_test','b_test','K2','caseFile'};
assert(all(isfield(D,fields)),'Incomplete updated Stage 2 dataset.');
assert(D.sourceStage==2 && D.sourceProposition==2 && D.data_valid && all(D.validTransitions(:)), 'Invalid Stage 2 Prop 2 dataset.');
assert(abs(D.Ts-.01)<1e-12 && D.collection_duration==30 && D.u_amp==0 && D.excitation_duration==0,'Expected full 30 s data with no excitation.');
X0=D.X0; X1=D.X1; U0=D.U0; Ts=D.Ts;
[n,Tdata]=size(X0); [nu,Tinput]=size(U0);
assert(n==4 && nu==1 && Tdata==3000 && Tinput==Tdata && isequal(size(X1),size(X0)),'Invalid data dimensions.');
assert(all(isfinite([X0(:);X1(:);U0(:)])),'Nonfinite data.');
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
assert(isequal(D.Q_state,Q_state) && isequal(D.R_input,R_input),'Stage 2 design weights mismatch.');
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

% Gain and redesigned closed-loop map come DIRECTLY from measured data.
K_data = (U0c*Q_val)/P_val;       % exactly paper's Prop. 2 gain
Acl_dd = (X1c*Q_val)/P_val;      % no A/B matrices used
cl_eigs = eig(Acl_dd);
rho_cl = max(abs(cl_eigs));
if rho_cl >= 1
    error('Data-derived closed-loop matrix is not Schur stable.');
end

J_bound = trace(Q_state*P_val)+trace(R_input*Z_val);
fprintf('\n=== STAGE 3 / PROP. 2: DATA-DRIVEN QUADRATIC-COST LMI ===\n');
fprintf('Signed K2 (u=K2*x):\n'); disp(K_data);
fprintf('Data-implied closed-loop spectral radius: %.9f\n',rho_cl);
fprintf('Optimized quadratic-cost upper bound J_bound = %.9g\n',J_bound);
fprintf('min eig(P) = %.3e; stab = %.3e; gramian = %.3e; effort = %.3e\n', ...
    min_eig_P,min_eig_stability,min_eig_gramian,min_eig_effort);
fprintf('Residuals (X0c*Q-P, U0c*Q-Y) = (%.3e, %.3e)\n', ...
    residual_P,residual_Y);


%% 5. Load Stage 2 baseline and shared plant ONLY after synthesis
K2_new = K_data;
if nargin<2 || isempty(stage2ResultFile)
    stage2ResultFile=fullfile(fileparts(stage2DataFile),'SBR_Stage2_Prop2_Result.mat');
end
assert(isfile(stage2ResultFile),'Stage 2 baseline result missing.');
L=load(stage2ResultFile,'result'); S2=L.result;
assert(S2.stage==2 && S2.proposition==2 && S2.data_valid && ~S2.diverged,'Invalid baseline.');
assert(isfield(S2,'controller_synthesized') && S2.controller_synthesized,'Expected revised Stage 2 synthesis results.');
assert(isequal(S2.X0,X0) && isequal(S2.X1,X1) && isequal(S2.U0,U0),'Baseline and dataset differ.');
K2_old=S2.K2;
assert(norm(K2_old-D.K2)<1e-9*max(1,norm(K2_old)),'Baseline gain mismatch.');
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
Acl_imp=Ad_imp+Bd_imp*K2_new;
acl_mismatch=norm(Acl_imp-Acl_dd,'fro');
assert(acl_mismatch<=1e-7*max(1,norm(Acl_imp,'fro')),'Data-implied closed loop disagrees with physical plant.');
I_test=C.I_test; b_test=C.b_test;
I_change_percent=100*(I_test/C.I_nom-1); b_change_percent=100*(b_test/C.b_nom-1);
spectralRadius=max(abs(eig(Acl_imp))); schurStable=spectralRadius<1;
assert(schurStable,'Redesigned physical closed loop is not Schur stable.');
K2=K2_new; S=struct('x_init',x_init,'Q_state',Q_state,'R_input',R_input);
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

%% 7. Evaluate redesigned K2; no excitation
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
    u_hist(k) = K2*(x_hist(:,k)-reference(:,k));
    x_next = Ad_imp*x_hist(:,k)+Bd_imp*u_hist(k);
    if any(~isfinite(x_next)) || max(abs(x_next))>1e10
        diverged = true;
        warning('Simulation diverged at t=%.2f s.',t_state(k+1));
        break;
    end
    x_hist(:,k+1) = x_next;
end

%% 8. Same per-run metrics as original Stage 2 Prop 2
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


%% 9. Paired comparison against the recorded Stage 2 baseline
assert(isequal(t_state,S2.t_state) && isequal(reference,S2.reference) && isequal(disturbance,S2.disturbance),'Evaluation protocol mismatch.');
assert(isequal(x_initial,S2.x_initial) && isequal(settlingTolerance,S2.settlingTolerance),'Evaluation settings mismatch.');
comparison=[S2.metrics;metrics];
comparison.Controller={'Stage 2 synthesized K2';'Stage 3 redesigned K2'};
comparison=movevars(comparison,'Controller','Before',1);
if ~exist(outdir,'dir'), mkdir(outdir); end
result=struct('stage',3,'proposition',2,'K2_old',K2_old,'K2_new',K2_new,'K_data',K2_new, ...
    'J_bound_old',S2.J_bound,'gain_change_norm',norm(K2_new-K2_old),'P_val',P_val,'Y_val',Y_val,'Z_val',Z_val,'Q_val',Q_val,'J_bound',J_bound, ...
    'Acl_dd',Acl_dd,'Acl_imp',Acl_imp,'acl_mismatch',acl_mismatch,'data_residual',data_residual, ...
    'rank_data',rank_data,'cond_data',cond(Z_data),'singular_values',s,'Ts',Ts,'Ndata',Tdata, ...
    'stage2DataFile',stage2DataFile,'stage2ResultFile',stage2ResultFile,'caseFile',caseFile, ...
    'I_test',I_test,'b_test',b_test,'Ad_imp',Ad_imp,'Bd_imp',Bd_imp, ...
    'spectralRadius',spectralRadius,'schurStable',schurStable,'diverged',diverged, ...
    'metrics',metrics,'comparison',comparison,'cases',cases,'t_state',t_state,'t_input',t_input, ...
    'reference',reference,'disturbance',disturbance,'x_initial',x_initial, ...
    'x_sim',x_hist,'u_sim',u_hist.','x_runs',x_hist,'u_runs',u_hist, ...
    'x_old',S2.x_sim,'u_old',S2.u_sim,'phi_deg',rad2deg(x_hist(3,:)), ...
    'phi_dot_deg',rad2deg(x_hist(4,:)),'theta_abs',pi+x_hist(3,:), ...
    'Q_state',Q_state,'R_input',R_input,'controller_redesigned',true,'additional_excitation',false,'outputFolder',outdir);
save(fullfile(outdir,'SBR_Stage3_Prop2_Result.mat'),'result');
writetable(comparison,fullfile(outdir,'SBR_Stage3_Prop2_Comparison.csv'));
writetable(metrics,fullfile(outdir,'SBR_Stage3_Prop2_PerRunMetrics.csv'));
writetable(cases,fullfile(outdir,'SBR_Stage3_Prop2_UncertaintyCases.csv'));
disp(comparison);
fprintf('Physical vs data-implied closed-loop mismatch: %.3e\n',acl_mismatch);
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
    fig=figure('Name',['Stage 3 Prop 2 - ',signalName{signal}],'Color','w'); hold on;
    h1=plot(tp,old,'LineWidth',1.6); h2=plot(tp,new,'LineWidth',1.6);
    if signal<=2
        h3=plot(tp,reference(signal,:),'k--','LineWidth',1.2);
        legend([h1,h2,h3],{'Stage 2 synthesized K2','Stage 3 redesigned K2','Reference'},'Location','best');
    else
        legend([h1,h2],{'Stage 2 synthesized K2','Stage 3 redesigned K2'},'Location','best');
    end
    stage2EventLines(); grid on; xlim([0,30]); xlabel('Time (s)'); ylabel(ylabelText{signal});
    title(['Stage 3 Prop 2 | ',signalName{signal}]);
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
