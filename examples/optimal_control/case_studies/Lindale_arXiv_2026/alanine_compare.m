% Compares two optimisers on methyl-proton to carbon polarisation transfer.
% Figure 3 of Lindale, Sarkar, and Reif, arXiv:2612.01801v1, uses SIMPSON
% CG-GRAPE; here the comparator is Spinach LBFGS-GRAPE. Both curves use
% accepted pulses and the same fixed monitor: central offsets, all three
% paired phases, all crystallites, and half the outer coil layer. HADES
% evaluates this set during optimisation; LBFGS points are rescored after
% timing. Model construction and plotting are excluded from both clocks.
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
% Powder and RF tables: https://github.com/jacoblindale-dotcom/SPIN_FORGE
% at a119534; data/README.md lists the original filenames.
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
fprintf('Full ensemble: %d; one HADES batch: %d; reporting set: %d cases.\n',...
        nnz(weights),nnz(batch),nnz(check_weights));
nshifts=prod(cellfun(@numel,offsets));
fprintf('Table 1 with 3x3 shifts: %d GRAPE cases, %d HADES cases per evaluation.\n',...
        9*nnz(weights)/nshifts,nnz(batch));
fprintf('Training uses Table 1 (8/32 coil elements), not the deposited 16-core rule (16/32).\n');

% Optimise in Hz with a 250 Hz central displacement and collect fixed-set checks
[result.hades_input_hz,hdata,h_time,result.hades_log]=...
    timed_fit(hades,@grape_xy,guess_hz);
tokens=regexp(result.hades_log,...
              'HADES check: iter=\d+ current=(\S+) best=\S+ elapsed=(\S+) s','tokens');
checks=str2double(vertcat(tokens{:}));
result.hades_trace=checks(:,[2 1]);

% Use the same starting RF in well-scaled LBFGS coordinates
control=rmfield(control,{'hades_groups','hades_check','hades_sigma','hades_step','hades_length'});
scale_hz=1e5;
control.pwr_levels=2*pi*scale_hz;
control.method='lbfgs';
control.max_iter=iterations(2);
lbfgs=optimcon(spin_system,control);
pulses={};
seconds=[];
clock=tic();
[optimum,ldata,l_time,result.lbfgs_log]=timed_fit(lbfgs,@record_trial,guess_hz/scale_hz);
result.lbfgs_input_hz=scale_hz*optimum;

% The ordinary iteration report identifies the accepted trial by function count
tokens=regexp(result.lbfgs_log,...
              '\]\s+\d+\s+(\d+)\s+\d+\s+\d+\s+\d+\s+[+-][\d.]+','tokens');
accepted=str2double([tokens{:}]);
if numel(accepted)~=ldata.count.iter
    error('LBFGS report and accepted iteration count do not agree.');
end

% On a collapsed line search the returned point, not the last trial, is authoritative
pulses{accepted(end)}=result.lbfgs_input_hz;
seconds(accepted(end))=l_time;

% Score LBFGS iterates on the identical HADES monitor after stopping the fit clock
monitor=hades;
monitor.control.ens_weights=check_weights;
result.lbfgs_trace=zeros(numel(accepted)+1,2);
result.lbfgs_trace(1,:)=[0 checks(1,1)];
for n=1:numel(accepted)
    [~,value]=grape_xy(pulses{accepted(n)},monitor);
    result.lbfgs_trace(n+1,:)=[seconds(accepted(n)) value(1)];
end

% Include an unscheduled final HADES point and both full-ensemble endpoints
if mod(hdata.count.iter,hades.control.hades_length)~=0
    [~,value]=grape_xy(result.hades_input_hz,monitor);
    result.hades_trace(end+1,:)=[h_time value(1)];
end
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

    % Retain actual evaluation times and waveforms, not an inferred iteration duration
    function [traj,fid,grad]=record_trial(w,system)
        if nargout>2
            [traj,fid,grad]=grape_xy(w,system);
        else
            [traj,fid]=grape_xy(w,system);
        end
        seconds(end+1)=toc(clock);
        pulses{end+1}=scale_hz*w;
    end

end

% Run the unmodified optimiser with a live, readable progress log
function [wave,data,elapsed,output]=timed_fit(spin_system,objective,guess)
log_file=[tempname() '.log'];
file_id=fopen(log_file,'w');
if file_id<0
    error('could not open the optimisation progress log.');
end

% Close the log even when the optimisation is interrupted
closer=onCleanup(@()fclose(file_id));
spin_system.sys.output=file_id;
fprintf('Live %s progress: %s\n',spin_system.control.method,log_file);
start=tic();
[wave,data]=fmaxnewton(spin_system,objective,guess);
elapsed=toc(start);
clear closer;

% Keep the report with the returned benchmark data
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


