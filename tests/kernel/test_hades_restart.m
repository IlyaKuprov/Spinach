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
result=new_test_result('optimcon/hades_restart','Checkpoint restart and size validation',...
                       'Restart from an accepted waveform and reject a mismatched checkpoint.');
[spin_system,control]=hades_fixture();

% Reserve a unique scratch directory and clean it up even after a failure
folder=tempname;
mkdir(folder);
remove_folder=onCleanup(@()rmdir(folder,'s'));
spin_system.sys.scratch=folder;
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

% Restart with a different guess and fresh counters
control.max_iter=0;
problem=optimcon(spin_system,control);
rng(71,'twister');
[restarted,data]=fmaxnewton(problem,@objective,[12 23]);
assert(isequal(restarted,x)&&isequal(data.traj_data,x));
assert(data.count.iter==0&&data.count.fx==1&&data.count.gfx==0);
assert(data.count.hfx==0&&data.count.rfo==0);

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

end

% A linear objective improves strictly along its only free coordinate
function [traj,fid]=objective(point,~)
traj=point;
fid=point(1);

end


