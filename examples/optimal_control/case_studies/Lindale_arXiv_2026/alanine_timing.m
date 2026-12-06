% Per-call timing of the 120 us L-alanine transfer benchmark of
% Lindale, Sarkar, and Reif, arXiv:2612.01801v1, Fig. 3 and Table 1.
% With 64 process workers, measure one actual HADES batch, the
% fixed monitor, and the full objective at the common starting
% pulse of each tier. Measure full GRAPE gradients on resonance
% when time permits and an exact gradient on a balanced case subset.
% This does not run either optimiser.
%
%                         data=alanine_timing()
%
% data is a three-row struct array: 8-point, 64-point, and 64-point
% with a 3-by-3 shift grid. Per-call structs contain seconds, signed
% transfer, and active case counts by worker. The batch is timed cold
% and then warm on the same cases. Setup seconds are separate.
% The shift-grid full gradient is extrapolated. No timing includes
% optimisation bookkeeping or line search. On Windows the memory
% fields are before/after MATLAB client counters in bytes, not peak
% or worker-pool memory. Elsewhere they are NaN.
%
% One job, 64 workers; seconds per call for each physical tier:
%
%   tier           batch cold/warm   monitor   full value   full gradient
%   8-point           1.02/0.42        0.52       1.38         58.8
%   64-point          3.57/0.60        1.66       9.14        447
%   64-point + CS     3.77/0.64        1.65      59.2        4270 (estimate)
%
% The shift-grid full gradient was not measured.
%
% Calculation time: about 11 min on 64 workers, including setup.
%
% Powder and RF quadratures: see data/README.md.
%
% talos@spindynamics.org

function data=alanine_timing()

% The three Fig. 3 physical ensembles
workers=64;
coils={'0p7u_8p','0p7a_64p','0p7a_64p'};
offsets={{0,0},{0,0},{[-1 0 1],[-7.5 0 7.5]}};
tiers=cell(numel(coils),1);
probe_clock=tic();

% Compile and time each physical tier independently
for n=1:numel(coils)

    % Set up the model and pool outside the evaluation timers
    setup=tic;
    [spin_system,control,guess_hz]=alanine_mas(coils{n},offsets{n},workers);
    tier.pool_workers=poolsize();
    spin_system=optimcon(spin_system,control);
    tier.setup_s=toc(setup);
    tier.coil=coils{n};
    tier.offsets_ppm=offsets{n};

    % Original physical weights and compiled batch/monitor labels
    weights=spin_system.control.ens_weights;
    groups=spin_system.control.hades_groups;
    catalog=spin_system.control.catalog;
    check=spin_system.control.hades_check;
    batch_id=min(groups((groups>0)&(weights>0)));
    tier.batch_id=batch_id;

    % Snapshot client memory after setup
    tier.client_before=NaN;
    if ispc

        % This does not include the process workers
        mem=memory();
        tier.client_before=mem.MemUsedMATLAB;

    end

    % Timed calls use unchanged weights on the corresponding support
    batch_weights=weights.*(groups==batch_id);
    tier.batch_cold=timed_eval(spin_system,guess_hz,batch_weights,false);
    tier.batch_warm=timed_eval(spin_system,guess_hz,batch_weights,false);
    tier.monitor=timed_eval(spin_system,guess_hz,weights.*check,false);
    tier.full=timed_eval(spin_system,guess_hz,weights,false);

    % Time one gradient wave and its matched value-only call
    [sample,counts]=grad_sample(spin_system,catalog,weights,groups);
    tier.sample_counts=counts;
    tier.sample_value=timed_eval(spin_system,guess_hz,weights.*sample,false);
    tier.sample_grad=timed_eval(spin_system,guess_hz,weights.*sample,true);

    % Add estimated derivative work to one measured full forward call
    extra=tier.sample_grad.seconds-tier.sample_value.seconds;
    tier.full_grad_est_s=NaN;
    if extra>0

        % Scale by the maximum load of a worker, not the total case count
        tier.full_grad_est_s=tier.full.seconds+...
                             extra*tier.full.max_worker_cases/...
                             tier.sample_grad.max_worker_cases;

    end

    % Measure the on-resonance full gradient while reserving 30 min for the last tier
    tier.full_grad=[];
    if (n==1)||((n==2)&&(toc(probe_clock)+tier.full_grad_est_s<30*60))

        % Measure the full production gradient when the budget permits
        tier.full_grad=timed_eval(spin_system,guess_hz,weights,true);
        fprintf('Full gradient MEASURED: %.3f s (%d cases).\n',...
                tier.full_grad.seconds,tier.full_grad.cases);

    else

        % Report the extrapolation instead of running the full gradient
        fprintf('Full gradient ESTIMATE: %.3f s (%d cases).\n',...
                tier.full_grad_est_s,tier.full.cases);

    end

    % Snapshot client memory before releasing this tier
    tier.client_after=NaN;
    if ispc

        % This is an endpoint snapshot and not a memory peak
        mem=memory();
        tier.client_after=mem.MemUsedMATLAB;

    end

    % Release the worker-resident problem before setting up the next tier
    fprintf(['%s, %d shift pairs: batch cold/warm %.3f/%.3f s, ' ...
             'monitor/full/gradient sample %.3f/%.3f/%.3f s\n'],...
            coils{n},prod(cellfun(@numel,offsets{n})),tier.batch_cold.seconds,...
            tier.batch_warm.seconds,tier.monitor.seconds,tier.full.seconds,tier.sample_grad.seconds);
    tiers{n}=tier;
    clear spin_system

end

% Assemble the measured and estimated results
data=vertcat(tiers{:});

end

% Select a phase/offset-balanced sample without changing worker assignments
function [sample,counts]=grad_sample(spin_system,catalog,weights,groups)

% At one shift, positive training labels uniquely identify the rotor phases
tagged=(weights>0)&(groups>0)&(catalog(:,4)==1);
[~,~,phase_ids]=unique(groups(tagged));
drift_phase=zeros(spin_system.control.ndrifts,1);
drift_phase(catalog(tagged,2))=phase_ids;
case_phase=drift_phase(catalog(:,2));
case_offset=catalog(:,4);
counts=zeros(max(phase_ids),max(case_offset));

% Allocate at most one exact gradient case to each occupied worker
sample=false(size(weights));
workers=spin_system.control.worker_cases;
for w=1:numel(workers)

    % Only use positive-weight cases whose drift is resident on this worker
    rows=workers{w};
    rows=rows(weights(rows)>0);
    if isempty(rows)

        % Idle workers have no physical case to sample
        continue

    end

    % Prefer the least-sampled phase, then its least-sampled shift
    phase_load=sum(counts,2);
    phases=case_phase(rows);
    rows=rows(phase_load(phases)==min(phase_load(phases)));
    strata=sub2ind(size(counts),case_phase(rows),case_offset(rows));
    rows=rows(counts(strata)==min(counts(strata)));

    % Sample across the available drift/coil order rather than always starting at one end
    row=rows(ceil((w-0.5)*numel(rows)/numel(workers)));
    sample(row)=true;
    counts(case_phase(row),case_offset(row))=counts(case_phase(row),case_offset(row))+1;

end

end

% Measure one production call and record its active load on the compiled workers
function stats=timed_eval(spin_system,guess_hz,weights,with_grad)

% Keep the active-mask preparation outside the evaluation timer
spin_system.control.ens_weights=weights;
loads=cellfun(@(rows)nnz(weights(rows)),spin_system.control.worker_cases);
stats.cases=sum(loads);
stats.active_workers=nnz(loads);
stats.max_worker_cases=max(loads);
stats.cases_per_worker=loads;
timer=tic;
if with_grad

    % Request the production exact gradient including the waveform-map pullback
    [~,fidelity,gradient]=grape_xy(guess_hz,spin_system);
    stats.seconds=toc(timer);
    stats.grad_norm=norm(gradient(:,:,1),'fro');

else

    % Request only the objective value
    [~,fidelity]=grape_xy(guess_hz,spin_system);
    stats.seconds=toc(timer);

end
stats.fidelity=fidelity(1);

end


