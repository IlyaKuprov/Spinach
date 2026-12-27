% Test: optimcon/hades_restart | Checkpoint restart and size validation
% Restart from an accepted waveform and reject a mismatched checkpoint. Syntax:
%
%       result=test_hades_restart()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_restart()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_restart','Checkpoint restart and size validation',...
                       'Restart from an accepted waveform and reject a mismatched checkpoint.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Reserve a unique scratch directory and clean it up even after a failure
folder=tempname;
mkdir(folder);
remove_folder=onCleanup(@()rmdir(folder,'s'));
spin_system.sys.scratch=folder;

% Reject checkpoint files and folders subject to cache cleanup
for name={'spinach_pulse.mat','spinach_run/pulse.mat','./spinach_run/pulse.mat','run/../spinach_pulse.mat'}

    % Require the cache-specific diagnostic
    control.checkpoint=name{1};
    failed=false;
    try
        optimcon(spin_system,control);
    catch exception
        failed=strcmp(exception.identifier,'Spinach:optimcon:cache_checkpoint');
    end
    assert(failed);

end

% A nested prefix is outside the cache namespace
control.checkpoint='run/spinach_pulse.mat';
optimcon(spin_system,control);

% Optimise with a persistent checkpoint
control.checkpoint='waveform.mat';
control.pulse_dt=[1 1];
control.max_iter=1;
control.freeze=[false true];
problem=optimcon(spin_system,control);
rng(71,'twister');

% Check that the saved vector is the accepted waveform
[x,~]=fmaxnewton(problem,@objective,[0 7]);
file=fullfile(folder,control.checkpoint);
saved=load(file,'x');
assert(x(1)>0&&x(2)==7&&isequal(saved.x(:),x(:)));

% Clear the private scratch cache before restarting
wipe_cache(spin_system);

% Restart with a different guess and fresh counters
control.max_iter=0;
problem=optimcon(spin_system,control);
rng(71,'twister');
[restarted,data]=fmaxnewton(problem,@objective,[12 23]);
assert(isequal(restarted,x)&&isequal(data.traj_data,x));
assert(data.count.iter==0&&data.count.fx==1&&data.count.gfx==0);
assert(data.count.hfx==0&&data.count.rfo==0);

% Start a fresh search at the saved waveform and retain its frozen coordinate
control.max_iter=1;
problem=optimcon(spin_system,control);
centres={};
[advanced,data]=fmaxnewton(problem,@record,[12 23]);
assert(isequal(centres{1},x)&&advanced(1)>x(1)&&advanced(2)==x(2));
assert(all(cellfun(@(v)v(2)==x(2),centres)));
assert(data.count.iter==1&&data.count.fx==numel(centres));
assert(data.count.gfx==0&&data.count.hfx==0&&data.count.rfo==0);

% Replace only this private checkpoint with a wrong-size vector
x=0;
save(file,'x');
failed=false;
try
    fmaxnewton(problem,@objective,[12 23]);
catch exception
    failed=contains(lower(exception.message),'checkpoint')&&contains(lower(exception.message),'size');
end
assert(failed);

    % Record every objective call in the resumed search
    function [traj,fid]=record(point,sys)

        % Retain the evaluated coordinates and use the original objective
        centres{end+1}=point;
        [traj,fid]=objective(point,sys);

    end

end

% A linear objective improves strictly along its only free coordinate
function [traj,fid]=objective(point,~)

% Return the point and its free coordinate
traj=point;
fid=point(1);

end

