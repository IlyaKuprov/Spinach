% Test: optimcon/ens_weight_traj | Weighted state trajectories
% Checks individual and averaged Hilbert and Liouville trajectories against rotations at every slice. Syntax:
%
%    result=test_ens_weight_traj()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_ens_weight_traj()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/ens_weight_traj',...
                       'Weighted state trajectories',...
                       'Checks individual and averaged Hilbert and Liouville trajectories against rotations at every slice.');

% Request parallel coverage without replacing the caller's pool
[spin_system,control,pool_guard]=hades_fixture(); %#ok<ASGLU>

% Use two distinct active powers and a worker block with no active cases
control=rmfield(control,{'hades_length','hades_sigma','hades_step'});
control.method='lbfgs';
control.pulse_dt=[0.25 0.75];
control.pwr_levels=1:4;
control.ens_weights=@(c)(2*c(:,3)-1).*(c(:,3)<=2);
waveform=[0.4 -0.3];
theta=[0 cumsum(waveform.*control.pulse_dt)];
S=pauli(2);
for k=1:2

    % Run the second calculation in Liouville space
    if k==2

        % Vectorise the same physical density and commutator
        spin_system.bas.formalism='zeeman-liouv';
        control.operators={kron(speye(2),S.y)-kron(S.y.',speye(2))};
        control.drifts={{sparse(4,4)}};
        control.rho_init={control.rho_init{1}(:)};
        control.rho_targ={control.rho_targ{1}(:)};

    end

    % Collect individual paths and their weighted average
    system=optimcon(spin_system,control);
    rng(71,'twister');
    system.control.return_traj=true;
    [paths,~]=grape_xy(waveform,system);
    system.control.traj_opts={'average'};
    [average,~]=grape_xy(waveform,system);
    result=test_true(result,'inactive cases',isequal(size(paths),[4 1])&&...
                     all(cellfun(@isempty,paths(3:4))),'inactive catalogue rows remain empty');

    % Count nodes in the native matrix-list or vector-stack representation
    if k==1
        node_count=@(p)numel(p.forward);
    else
        node_count=@(p)size(p.forward,2);
    end
    result=test_true(result,'one average',isscalar(average),'one collapsed ensemble trajectory');
    result=test_close(result,'node count',cellfun(node_count,[paths(1:2);average(:)]),...
                      repmat(numel(theta),3,1),0,0,'initial state and each propagated node');

    % Compare the complete trajectory with the exact rotated density matrices
    for t=1:numel(theta)

        % Check each member and accumulate the weighted mean
        mean_state=zeros(2);
        for n=1:2

            % Analytic state of this member and its share of the mean
            rho=sqrt(2)*(cos(n*theta(t))*S.z+sin(n*theta(t))*S.x);
            mean_state=mean_state+(2*n-1)*rho/4;

            % Read the node in the native representation
            if k==1
                obs=paths{n}.forward{t};
            else
                obs=reshape(paths{n}.forward(:,t),2,2);
            end
            result=test_close(result,'individual state',obs,rho,1e-12,0,'analytic rotation');

        end

        % Check the averaged trajectory against the analytic mean
        if k==1
            obs=average{1}.forward{t};
        else
            obs=reshape(average{1}.forward(:,t),2,2);
        end
        result=test_close(result,'mean state',obs,mean_state,1e-12,0,'normalised physical weights');

    end

    % Suppress storage even when requesting the average reduction
    system.control.return_traj=false;
    [average,~]=grape_xy(waveform,system);
    result=test_true(result,'suppressed',isempty(average{1}.forward),'no trajectory requested');

end

end


