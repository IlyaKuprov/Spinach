% Test: optimcon/hades_counts | Batch lifetime and evaluation counts
% Count the calls on distinct training, check, and full ensembles. Syntax:
%
%       result=test_hades_counts()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_counts()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_counts','Batch lifetime and evaluation counts',...
                       'Count the calls on distinct training, check, and full ensembles.');

% Prepare the one-spin control fixture
[spin_system,control]=hades_fixture();

% Separate the physical supports in catalogue coordinates
control.pwr_levels=[1 2 3 4];
control.hades_groups=@(c)min(c(:,3),2).*(c(:,3)<4);
control.hades_check=@(c)c(:,3)==4;
control.ens_weights=@(c)c(:,3);
control.max_iter=5;
control.hades_length=2;
spin_system=optimcon(spin_system,control);
rng(71,'twister');

% Record the five flat-objective iterations
points=zeros(1,22);
weights=zeros(4,22);
calls=0;
[x,data]=fmaxnewton(spin_system,@objective,0);
assert(x==0&&data.count.iter==5&&data.count.fx==22&&calls==22);
assert(data.count.gfx==0&&data.count.hfx==0&&data.count.rfo==0);

% Check each centre, symmetric probe pair, and rejected first trial
power=spin_system.control.catalog(:,3);
for indices={[1 3:8],10:16,18:21}

    % All calls within a block retain the weights of exactly one training group
    block=indices{1};
    w=weights(:,block(1));
    assert(isequal(w,power.*(power==1))||isequal(w,power.*ismember(power,[2 3])));
    assert(all(weights(:,block)==w,'all'));
    assert(points(block(1))==0);
    probes=reshape(points(block(2:end)),3,[]);
    assert(all(abs(probes(1,:))==control.hades_sigma));
    assert(all(probes(1,:)==-probes(2,:))&&all(probes(3,:)==0));

end

% The seeded draws must visit both unequally populated training groups
assert(any(weights(power==1,[1 10 18])>0)&&any(weights(power==2,[1 10 18])>0),...
       'seeded blocks did not visit both training groups.');

% Distinguish fixed-set checks from the original terminal evaluation
assert(all(weights(:,[2 9 17])==power.*(power==4),'all'));
assert(isequal(weights(:,22),power)&&all(points([2 9 17 22])==0));

    % Log live physical weights and the requested output count
    function [traj,fid]=objective(point,system)

        % Check the output count and record the active training group
        assert(nargout==2);
        calls=calls+1;
        points(calls)=point;
        weights(:,calls)=system.control.ens_weights;
        traj=point;
        fid=0;

    end

end

