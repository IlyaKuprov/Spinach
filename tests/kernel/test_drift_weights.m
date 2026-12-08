% Test: kernel/optimcon_weights | Weighted ensemble objectives
% Checks drift-weighted ensemble objectives and derivatives. Syntax:
%
%                  result=test_drift_weights()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% The reference averages the three offsets at each drift, then applies
% the two drift weights. Fidelity, derivatives, and trajectories are
% compared to an absolute tolerance of 1e-12. Explicit uniform weights
% must reproduce the default fidelity and derivatives exactly.
%
% Talos <talos@spindynamics.org>

function result=test_drift_weights()

% Build a quiet one-spin Hilbert-space problem
sys.isotopes={'1H'};
sys.magnet=1;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,struct(),bas);

% Spin operators and Cartesian test waveform
S=pauli(2);
waveform=[3 -1 2;2 4 -3];

% Control channels and states for the power-correlated drift ensemble
control.isotopes={'1H'};
control.channels=[1;1];
control.operators={S.x,S.y};
control.rho_init={S.x};
control.rho_targ={S.y+0.3*S.z};

% Replicate each drift and its matched power over three offsets
control.drifts={{-1.7*S.z},{2.9*S.z}};
control.pwr_levels=[0.8 1.2];
control.offsets={[-0.5 0.1 0.3]};
control.off_ops={S.z};
control.ens_corrs={'power_drift'};

% Phase cycle, freeze mask, and pulse timing
control.phase_cycle=[0 0.7 0];
control.freeze=[true false false;false false false];
control.pulse_dt=[0.04 0.05 0.06];

% Newton settings and average trajectory output
control.method='newton';
control.max_iter=0;
control.plotting={};
control.traj_opts={'average'};

% Waveform penalty and bounds
control.penalties={'NS'};
control.p_weights=0.2;
control.l_bound=-100;
control.u_bound=100;

% Evaluate each isolated drift, offset, and correlated power combination
drift_means=cell(4,2);
raw_traj=cell(6,1);
for n=1:2

    % Fix the drift and its matched power
    local_control=control;
    local_control.drifts=control.drifts(n);
    local_control.pwr_levels=control.pwr_levels(n);
    local_control.traj_opts={};

    % Reference outputs at the three individual offsets
    offset_results=cell(4,3);
    for k=1:3

        % Evaluate a single member, including the wrapper penalty channels
        local_control.offsets={control.offsets{1}(k)};
        local_system=optimcon(spin_system,local_control);
        local_system.control.return_traj=true;
        [traj,offset_results{2:4,k}]=grape_xy(waveform,local_system);

        % Store the raw trajectory by case and its forward history by offset
        raw_traj{n+2*(k-1)}=traj{1};
        offset_results{1,k}=traj{1}.forward;

    end

    % Average the three equally replicated offsets before applying drift weights
    for k=1:4
        drift_means{k,n}=(1/3)*(offset_results{k,1}+offset_results{k,2}+...
                                offset_results{k,3});
    end

end

% Test an unequal quadrature, a uniform quadrature, and a zero-weight member
result=new_test_result('kernel/optimcon_weights',...
                       'Weighted ensemble objectives',...
                       ['Checks case-order weighting after physical '...
                        'waveform transformations.']);

% Raw weights and normalised fractions for each two-drift mixture
weights=[1 1 1;...
         3 1 0];
norm_weights=weights./sum(weights,1);
abs_tol=1e-12;

% Even the closest mixtures must have disjoint fidelity tolerance intervals
mix_step=min(diff(sort(norm_weights(1,:))));
drift_gap=abs(drift_means{2,1}(1)-drift_means{2,2}(1));
result=test_true(result,'distinct objectives',drift_gap*mix_step>2*abs_tol,...
                 'The drift fidelities must distinguish the three mixtures.');

% Compare each quadrature with explicit weighted sums
for n=1:size(weights,2)

    % Construct and evaluate the ensemble for this pair of drift weights
    local_control=control;
    local_control.drift_weights=weights(:,n);
    local_system=optimcon(spin_system,local_control);
    local_system.control.return_traj=true;
    [traj,fid,grad,hess]=grape_xy(waveform,local_system);

    % Form the reference sums over the two drifts
    expected=norm_weights(1,n)*drift_means(:,1)+...
             norm_weights(2,n)*drift_means(:,2);
    label=sprintf('%g:%g',weights(:,n));

    % Compare the physical and penalty channels for fidelity and derivatives
    result=test_close(result,[label ' fidelity'],fid,expected{2},abs_tol,0,...
                      ['Weighted physical fidelities and unchanged '...
                       'penalty channels.']);
    result=test_close(result,[label ' gradient'],grad,expected{3},abs_tol,0,...
                      'The weights multiply the pulled-back gradients.');
    result=test_close(result,[label ' Hessian'],hess,expected{4},abs_tol,0,...
                      'The weights multiply the transformed Hessians.');

    % Compare the average forward trajectory with the weighted reference
    result=test_close(result,[label ' trajectory'],...
                      horzcat(traj{1}.forward{:}),horzcat(expected{1}{:}),...
                      abs_tol,0,...
                      'Average trajectory weights match the objective.');

end

% Verify reordered diagnostic trajectories without applying case weights
local_control.drift_weights=[1;3];
local_control.traj_opts={};
local_system=optimcon(spin_system,local_control);
local_system.control.return_traj=true;

% Check that drift sorting changes the case order
order=[local_system.control.worker_cases{:}];
result=test_true(result,'nontrivial worker ordering',~isequal(order,1:6),...
                 ['The fixture must exercise drift sorting on a '...
                  'non-drift-major catalogue.']);

% Check the unweighted trajectories in catalogue order
[traj,~]=grape_xy(waveform,local_system);
for n=1:numel(traj)
    result=test_close(result,sprintf('raw trajectory %d',n),...
                      horzcat(traj{n}.forward{:}),...
                      horzcat(raw_traj{n}.forward{:}),abs_tol,0,...
                      'Raw trajectories retain catalogue order and scale.');
end

% Check that explicit uniform weights reproduce the default
uniform=control;
uniform.drift_weights=[1;1];
[~,fid_u,grad_u,hess_u]=grape_xy(waveform,optimcon(spin_system,uniform));
[~,fid_d,grad_d,hess_d]=grape_xy(waveform,optimcon(spin_system,control));

% Require identical fidelity, gradient, and Hessian with either specification
result=test_close(result,'default fidelity',fid_u,fid_d,0,0,...
                  'The default gives equal weight to all retained cases.');
result=test_close(result,'default gradient',grad_u,grad_d,0,0,...
                  'Uniform explicit and default gradients agree.');
result=test_close(result,'default Hessian',hess_u,hess_d,0,0,...
                  'Uniform explicit and default Hessians agree.');

% Reject stochastic budgets and invalid weight values, counts, or shapes
for n=1:4

    % Select the invalid input and expected error
    invalid=control;
    if n==1
        invalid.drift_weights=[1;3];
        invalid.budget=0.5;
        err_id='Spinach:optimcon:weightedBudget';
    elseif n==2
        invalid.drift_weights=[0;0];
        err_id='Spinach:optimcon:zeroDriftWeight';
    elseif n==3
        invalid.drift_weights=1;
        err_id='Spinach:optimcon:badDriftWeights';
    else
        invalid.drift_weights=[1 3];
        err_id='Spinach:optimcon:badDriftWeights';
    end

    % Check the public setup rejection
    refused=false;
    try
        optimcon(spin_system,invalid);
    catch err
        refused=strcmp(err.identifier,err_id);
    end
    result=test_true(result,err_id,refused,...
                     'Invalid weighted quadrature must fail at setup.');

end

end


