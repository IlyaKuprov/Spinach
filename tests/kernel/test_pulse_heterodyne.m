% Test: pulses/pulse_heterodyne | Scope pulse timing
% Check the measured pulse against the scope clock when the record
% ends between two decimation centres. Syntax:
%
%                 result=test_pulse_heterodyne()
%
% Outputs:
%
%    result - exact timing checks for the three antenna traces
%
% talos@spindynamics.org

function result=test_pulse_heterodyne()

% Register the comparison
result=new_test_result('pulses/pulse_heterodyne','Scope pulse timing',...
                       'Delay compensation keeps the first sample and every 20000th sample thereafter.');

% The example requires Signal Processing Toolbox
if isempty(which('resample'))||~license('test','Signal_Toolbox')
    result.messages={'SKIP: Signal Processing Toolbox unavailable.'};
    return;
end

% Run the example with a short recording in an isolated directory
root_dir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_path=path;
old_dir=pwd;
folder=tempname;
mkdir(folder);
guard=onCleanup(@()restore(old_dir,old_path,folder));
addpath(fullfile(root_dir,'examples','optimal_control','distortions','scope_readout'));
cd(folder);

% Stop halfway between the third and fourth output samples
time_grid=(0:50000)'*0.8e-9;
expt_data=cos(2*pi*500.1029395e6*time_grid);
pulse=[1 1;0 0];
save('scope_readout.mat','time_grid','expt_data');
save('ideal_pulse.mat','pulse');
pulse_heterodyne();

% Compare all three measured traces with the original sampling instants
traces=findall(gcf,'Type','stair','DisplayName','antenna');
result=test_true(result,'trace count',numel(traces)==3,'Amplitude and both quadratures are required.');
for n=1:numel(traces)
    result=test_close(result,sprintf('trace %d',n),traces(n).XData(:),...
                      time_grid([1 20001 40001]),0,0,'The final sample is at 32 microseconds, not 40.');
end

end

% Restore the caller environment and remove the temporary recording
function restore(old_dir,old_path,folder)

% Leave the temporary directory before deleting it
cd(old_dir);
path(old_path);
rmdir(folder,'s');

end

