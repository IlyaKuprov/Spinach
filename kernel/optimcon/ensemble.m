% A parallel wrapper around GRAPE that enables ensemble optimal control
% optimisations. This function handles systems with multiple control po-
% wer levels, multiple resonance offsets, multistate transfers, ensemb-
% les of drift Liouvillians, etc. Syntax:
%
%          [traj_data,fidelity,...
%           gradient,hessian]=ensemble(waveform,spin_system)
%
% Parameters:
%
%   waveform  - normalised coefficients for each control operator
%
% Outputs:
%
%   traj_data    - trajectory data for subsequent diagnostic plotting
%
%   fidelity     - figure of merit for the overlap of the current state
%                  of the system and the desired state(s). When penalty
%                  methods are specified, fidelity is returned as an ar-
%                  ray separating the penalties from the simulation
%                  fidelity.
%
%   gradient     - gradient of the fidelity with respect to the control
%                  sequence. When penalty methods are specified, gradi-
%                  ent is returned as an array separating penalty gra-
%                  dients from the fidelity gradient.
%
%   hessian      - Hessian of the fidelity with respect to the control
%                  sequence. When penalty methods are specified, gradi-
%                  ent is returned as an array separating penalty Hes-
%                  sians from the fidelity Hessian.
%
% david.goodwin@inano.au.dk
% ilya.kuprov@weizmann.ac.il
% m.keitel@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=ensemble.m>

function [traj_data,fidelity,gradient,hessian]=ensemble(waveform,spin_system)

% Check consistency
grumble(spin_system,waveform,nargout);

% Worker-resident problem data handles
invariants=spin_system.control.invariants;
drift_slices=spin_system.control.drift_slices;

% Live problem data is the client-side control structure less what the workers already hold
control=rmfield(spin_system.control,{'invariants','drift_slices','basis'});
control.return_traj=isfield(control,'return_traj')&&control.return_traj;

% Leave client-side sampling maps off the workers
if isfield(control,'hades_groups')
    control=rmfield(control,{'hades_groups','hades_check'});
end

% Filter the existing worker assignments without moving any drift generators
weights=zeros(size(control.ens_weights),'like',sum(control.ens_weights));
weights(:)=full(control.ens_weights);
active=(weights>0);
cases=cellfun(@(rows)rows(active(rows)),control.worker_cases,'UniformOutput',false);
order=[cases{:}];

% Pack only active cases, rescaling weights to keep the trajectory normalisation finite
weights=weights/max(weights);
mass=sum(weights(active));
control.catalog=control.catalog(order,:);
control.ens_weights=weights(order);
control.worker_cases=mat2cell(1:numel(order),1,cellfun(@numel,cases))';

% Keep active group labels in catalogue order for the client and worker order for the blocks
if isfield(control,'gamma_groups')
    groups=control.gamma_groups(active);
    control.gamma_groups=control.gamma_groups(order);
end

% Pack cooperative impurity targets in the same order as the active rows
if isfield(control,'case_targets')
    control.case_targets=control.case_targets(order);
end

% Send only distortion rows used by the active cases, retaining stage and case order
used=false(size(control.distortion,1),1);
used(control.catalog(:,6))=true;
if ~all(used)
    row_map=cumsum(used);
    control.catalog(:,6)=row_map(control.catalog(:,6));
    control.distortion=control.distortion(used,:);
end
n_outputs=max(nargout,2);

% Run the ensemble loop, each worker over its own case block
spmd (poolsize)

    % Evaluate the block of cases assigned to this worker
    [traj_local,fid_local,grad_local,hess_local]=ens_block(invariants.Value,drift_slices.Value,...
                                                           control,spmdIndex,waveform,n_outputs);

    % Reduce to the first worker and pack
    results=struct('traj',{spmdCat(traj_local,1,1)},'fid',spmdCat(fid_local,2,1),...
                   'grad',spmdPlus(grad_local,1),'hess',spmdPlus(hess_local,1));

end

% Collect from the first worker, fidelities back into catalog order
results=results{1}; gradient=results.grad; hessian=results.hess;
fidelities=zeros(1,numel(active)); fidelities(order)=results.fid;
fidelities=fidelities(active);

% Average the block trajectory sums, or put the trajectories back into catalog order
if ismember('average',control.traj_opts)
    ave_traj=results.traj{1}.forward;
    for n=2:numel(results.traj)
        ave_traj=ave_traj+results.traj{n}.forward;
    end
    traj_data={struct('forward',{(1/mass)*ave_traj})};
else
    traj_data=cell(numel(active),1); traj_data(order)=results.traj;
end

% Ensemble averages of fidelity, gradient, and Hessian
if isfield(control,'gamma_groups')

    % Sum weights and weighted complex overlaps within each physical group
    group_count=max(control.gamma_groups);
    group_mass=accumarray(groups,weights(active),[group_count 1]);
    overlaps=accumarray(groups,fidelities(:).*weights(active),...
                        [group_count 1]);

    % Normalise the overlap in each group with positive weight
    means=zeros(size(group_mass),'like',overlaps);
    populated=group_mass>0;
    means(populated)=overlaps(populated)./group_mass(populated);

    % Take a weighted average of the squared magnitudes of the group means
    fidelity=sum(group_mass.*abs(means).^2)/mass;

    % Differentiate the squared overlap magnitudes after the coherent sum
    if n_outputs>2
        gradient=2*real(gradient*conj(means));
    end

else

    % Incoherently average individual case scores
    fidelity=sum(weights(active)'.*fidelities)/mass;

end

% Restore the dimensions of the requested derivatives
if n_outputs>2
    gradient=reshape(gradient/mass,size(waveform));
end
if n_outputs>3
    hessian=reshape(hessian/mass,numel(waveform)*[1 1]);
end

% Run diagnostic plotting (expensive!)
if ~isempty(spin_system.control.plotting)

    % Use individual squared magnitudes, not complex amplitudes, for plotting
    if isfield(control,'gamma_groups')
        fidelities=abs(fidelities).^2;
    end

    % Plot raw active cases or the single averaged trajectory
    plot_traj=traj_data;
    if ~ismember('average',control.traj_opts)
        plot_traj=plot_traj(active);
    end

    % With or without instrumental distortions
    if ~isempty(spin_system.control.distplot)

        % Apply the distortions
        dist_waveform=waveform;
        for k=1:numel(spin_system.control.distplot)

            % Extract and apply distortion function
            dist_function=spin_system.control.distplot{k};
            dist_waveform=dist_function(dist_waveform);

        end

        % Real-life trajectory and the distorted control sequence
        ctrl_trajan(spin_system,dist_waveform,plot_traj,fidelities);

    else

        % Real-life trajectory but the ideal control sequence
        ctrl_trajan(spin_system,waveform,plot_traj,fidelities);

    end

end

end

% Consistency enforcement
function grumble(spin_system,waveform,n_outputs)
if ~isfield(spin_system,'control')
    error('control data missing from spin_system, run optimcon() first.');
end
if ~all(isfield(spin_system.control,{'catalog','ens_sizes','invariants','drift_slices','frozen_fields','worker_cases','pool_id'}))
    error('ensemble catalog missing from spin_system, run optimcon() first.');
end
if ~isfield(spin_system.control,'ens_weights')
    error('ensemble weights missing, run optimcon() first.');
end
weights=spin_system.control.ens_weights;
if (~isnumeric(weights))||(~isreal(weights))||...
   (~isequal(size(weights),[size(spin_system.control.catalog,1) 1]))||...
   any(~isfinite(weights))||any(weights<0)||(~any(weights>0))||(~isfinite(sum(weights)))
    error('control.ens_weights must be a finite nonnegative column in catalog order with finite positive mass.');
end
current_pool=gcp('nocreate'); pool_id=0;
if ~isempty(current_pool), pool_id=current_pool.ID; end
if pool_id~=spin_system.control.pool_id
    error('ensemble() must run with the parallel pool that was open when optimcon() ran; re-run optimcon() after changing the pool, and inside the parfor body when running on a worker.');
end
if any(isfield(spin_system.control,spin_system.control.frozen_fields))
    error('generators and operators are frozen after optimcon(), re-run optimcon() to change them.');
end
if (n_outputs>3)&&isfield(spin_system.control,'gate_targets')
    error('gate Hessians are not implemented.');
end
if (n_outputs>3)&&(~all(cellfun(@(f)isequal(f,@no_dist),spin_system.control.distortion(:))))
    error('Hessians are not available with waveform distortions.');
end
if (n_outputs>3)&&(~strcmp(spin_system.control.integrator,'rectangle'))
    error('Hessians are only available with the rectangle integrator.');
end
if (n_outputs>3)&&isfield(spin_system.control,'gamma_groups')
    error('gamma-coherent fidelity does not return a Hessian.');
end
if (~isnumeric(waveform))||(~isreal(waveform))
    error('waveform must be an array of real numbers.');
end
if size(waveform,1)~=spin_system.control.ncontrols
    error('the number of rows in waveform must equal to the number of controls.');
end
switch spin_system.control.integrator
    case 'rectangle'
        if size(waveform,2)~=spin_system.control.pulse_nsteps
            error('the number of columns in waveform must be equal to the number of time steps.');
        end
    case 'trapezium'
        if size(waveform,2)~=(spin_system.control.pulse_nsteps+1)
            error('the number of columns in waveform must be (number of time steps)+1.');
        end
    otherwise
        error('unknown time propagation algorithm.');
end
if numel(spin_system.control.pulse_dt)~=spin_system.control.pulse_nsteps
    error('the length of control.pulse_dt has changed, re-run optimcon().');
end
[catalog_now,ens_sizes_now]=ens_catalog(spin_system.control);
state_mode=~isfield(spin_system.control,'gate_targets');
if (state_mode&&(numel(spin_system.control.rho_targ)~=...
                 numel(spin_system.control.rho_init)))||...
   (~isequal(ens_sizes_now,spin_system.control.ens_sizes))||...
   (~isequal(catalog_now,spin_system.control.catalog))
    error('ensemble composition changed after optimcon(), re-run optimcon().');
end
end

% "After unsuccessful attempts to trap redtail monkeys
% at the Zika Forest with the intention of live-bleeding
% and release, monkeys had to be sampled by means of
% 12-bore shotguns."
%
% https://doi.org/10.1016/0035-9203(82)90161-4

