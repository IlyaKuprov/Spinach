% Compares two optimisers on methyl-proton to carbon polarisation transfer.
% Figure 3 of Lindale, Sarkar, and Reif, arXiv:2612.01801v1, uses SIMPSON
% CG-GRAPE; here the comparator is Spinach LBFGS-GRAPE. Both curves use
% accepted pulses and the same fixed monitor: central offsets, all three
% paired phases, all crystallites, and half the outer coil layer. HADES
% evaluates this set during optimisation; LBFGS is rescored afterwards.
% Each clock starts before opening its progress log and stops on optimiser
% return. Both show the starting pulse at zero and the final pulse at return.
% Intermediate points are timed at the end of their objective evaluation.
% HADES includes its baseline, scheduled checks, and terminal full score.
% Off-clock rescoring (LBFGS and any unscheduled final HADES monitor), model
% setup, and plotting are excluded. Interrupted runs retain their printed log.
%
%           result=alanine_compare(coil,offsets,iterations,workers)
%
% Parameters:
%   coil       - '0p7u_8p' or '0p7a_64p', see data/README.md
%   offsets    - {proton,carbon} transmitter offsets in ppm
%   iterations - [HADES LBFGS] positive iteration limits
%   workers    - process pool size, e.g. 64 for the full benchmark
%
% Outputs:
%   result     - input waveforms (Hz, before bounding), accepted-pulse
%                traces [seconds,raw transfer], full-ensemble final
%                scores in HADES/LBFGS order, and optimiser reports
%
% See data/README.md for the original powder and RF tables, and
% alanine_mas.m for differences from the deposited model.
%
% talos@spindynamics.org

function result=alanine_compare(coil,offsets,iterations,workers)

% Check consistency
grumble(iterations);

% Compile the physical quadrature, training groups, and monitor
[spin_system,control,guess_hz]=alanine_mas(coil,offsets,workers);
control.max_iter=iterations(1);
hades=optimcon(spin_system,control);
weights=hades.control.ens_weights;
check_weights=weights.*hades.control.hades_check;
batch=(weights>0)&(hades.control.hades_groups==1);

% Report physical members, not unused combinations in the Cartesian catalogue
fprintf('Full ensemble: %d; one HADES batch: %d; reporting set: %d cases.\n',...
        nnz(weights),nnz(batch),nnz(check_weights));
nshifts=prod(cellfun(@numel,offsets));
fprintf('Table 1 with 3x3 shifts: %d GRAPE cases, %d HADES cases per evaluation.\n',...
        9*nnz(weights)/nshifts,nnz(batch));
fprintf('Training uses Table 1 (8/32 coil elements), not the deposited 16-core rule (16/32).\n');

% Time the optimiser and its in-run monitor evaluations on one clock
check_times=[];
fit_start=tic();
[result.hades_input_hz,hdata,h_time,result.hades_log]=...
    timed_fit(hades,@record_check,guess_hz,fit_start);

% Require the baseline and every completed batch check in the reported order
expected=(0:hades.control.hades_length:hdata.count.iter).';
tokens=regexp(result.hades_log,...
              'HADES check: iter=(\d+) current=(\S+) best=\S+ elapsed=\S+ s','tokens');
if (numel(tokens)~=numel(expected))||(numel(check_times)~=numel(expected))

    % A missing or extra check would misalign scores and measurement times
    error('HADES report, monitor evaluations, and expected check count do not agree.');

end
checks=str2double(vertcat(tokens{:}));
if (~isequal(checks(:,1),expected))||any(~isfinite(checks(:,2)))

    % Reject a misidentified check or an invalid transfer
    error('HADES report has unexpected check indices or nonfinite scores.');

end

% The starting pulse exists at time zero even though its score is measured later
check_times(1)=0;
result.hades_trace=[check_times checks(:,2)];

% Use the same starting RF in well-scaled LBFGS coordinates
control=rmfield(control,{'hades_groups','hades_check','hades_sigma','hades_step','hades_length'});
scale_hz=1e5;
control.pwr_levels=2*pi*scale_hz;
control.method='lbfgs';
control.max_iter=iterations(2);
lbfgs=optimcon(spin_system,control);

% Record elapsed trial times and the associated physical pulses
pulses={};
seconds=[];
fit_start=tic();
[optimum,ldata,l_time,result.lbfgs_log]=timed_fit(lbfgs,@record_trial,guess_hz/scale_hz,fit_start);
result.lbfgs_input_hz=scale_hz*optimum;

% The ordinary iteration report identifies the accepted trial by function count
tokens=regexp(result.lbfgs_log,...
              '\]\s+\d+\s+(\d+)\s+\d+\s+\d+\s+\d+\s+[+-][\d.]+','tokens');
accepted=str2double([tokens{:}]);
if (numel(accepted)~=ldata.count.iter)||any(accepted<1)||any(accepted>numel(pulses))

    % A report entry must refer to a recorded evaluation
    error('LBFGS report and accepted iteration count do not agree.');

end

% On a collapsed line search the returned point, not the last trial, is authoritative
pulses{accepted(end)}=result.lbfgs_input_hz;
seconds(accepted(end))=l_time;

% Score LBFGS iterates on the identical HADES monitor after stopping the fit clock
monitor=hades;
monitor.control.ens_weights=check_weights;
result.lbfgs_trace=zeros(numel(accepted)+1,2);
result.lbfgs_trace(1,:)=[0 checks(1,2)];
for n=1:numel(accepted)

    % Pair an accepted pulse score with its original fit-clock time
    [~,value]=grape_xy(pulses{accepted(n)},monitor);
    result.lbfgs_trace(n+1,:)=[seconds(accepted(n)) value(1)];

end

% Stamp the returned HADES pulse at termination, after its in-run final evaluation
if expected(end)==hdata.count.iter

    % The final monitor score is already known
    result.hades_trace(end,1)=h_time;

else

    % Only an unscheduled endpoint needs an offline monitor evaluation
    [~,value]=grape_xy(result.hades_input_hz,monitor);
    result.hades_trace(end+1,:)=[h_time value(1)];

end

% Report final signed scores on the complete physical ensemble
[~,value]=grape_xy(optimum,lbfgs);
result.full_scores=[hdata.fx_sep_pen(1) value(1)];
result.guess_hz=guess_hz;
fprintf('Final full-ensemble transfer: HADES %.6f%%, LBFGS %.6f%%.\n',100*result.full_scores);

% Show signed monitor transfer against actual wall time for each optimiser
kfigure();
plot(result.hades_trace(:,1)/3600,100*result.hades_trace(:,2),'.-');
hold on;
plot(result.lbfgs_trace(:,1)/3600,100*result.lbfgs_trace(:,2),'.-');
kxlabel('Optimisation wall time, hours');
kylabel('Monitor transfer efficiency (percent)');
klegend({'HADES','LBFGS-GRAPE'},'Location','best');
kgrid();

    % Time actual check-set evaluations without adding an objective call
    function [traj,fid]=record_check(w,system)

        % Use the same transfer evaluator for probes, trials, and checks
        [traj,fid]=grape_xy(w,system);
        if isequal(system.control.ens_weights,check_weights)

            % Only the three-phase monitor contributes a trace time
            check_times(end+1,1)=toc(fit_start);

        end

    end

    % Retain actual LBFGS evaluation times and waveforms
    function [traj,fid,grad]=record_trial(w,system)

        % Preserve the derivative order requested by the optimiser
        if nargout>2

            % Score and differentiate the trial
            [traj,fid,grad]=grape_xy(w,system);

        else

            % Score the trial without derivatives
            [traj,fid]=grape_xy(w,system);

        end

        % Keep the evaluation time and physical input for offline scoring
        seconds(end+1)=toc(fit_start);
        pulses{end+1}=scale_hz*w;

    end

end

% Run the unmodified optimiser with a live, readable progress log
function [wave,data,elapsed,output]=timed_fit(spin_system,objective,guess,fit_start)

% Announce the temporary report's location before the fit
log_file=[tempname() '.log'];
file_id=fopen(log_file,'w');
if file_id<0

    % Reject a missing report before tracing an expensive fit
    error('could not open the optimisation progress log.');

end

% An interrupted fit closes but retains its log at the printed path
closer=onCleanup(@()fclose(file_id));
spin_system.sys.output=file_id;
fprintf('Live %s progress (retained if interrupted): %s\n',spin_system.control.method,log_file);

% Take the terminal time from the same origin as the intermediate points
[wave,data]=fmaxnewton(spin_system,objective,guess);
elapsed=toc(fit_start);
clear closer;

% Successful fits return the report text instead of leaving a temporary file
output=fileread(log_file);
delete(log_file);

end

% Consistency enforcement
function grumble(iterations)
if (~isnumeric(iterations))||(~isreal(iterations))||...
   (~isequal(size(iterations),[1 2]))||any(~isfinite(iterations))||...
   any(iterations<1)||any(mod(iterations,1)~=0)
    error('iterations must contain positive integer HADES and LBFGS limits.');
end
end


