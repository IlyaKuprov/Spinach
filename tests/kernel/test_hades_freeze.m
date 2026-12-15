% Test: optimcon/hades_freeze | Sparse probes on free coordinates
% Verify nonzero pins and the sparsity and norm of both probes. Syntax:
%
%       result=test_hades_freeze()
%
% Outputs:
%
%    result - registered test result
%
% talos@spindynamics.org

function result=test_hades_freeze()

% Preserve the caller's random stream across setup and sampling
state=rng;
restore_rng=onCleanup(@()rng(state));

% Register the regression
result=new_test_result('optimcon/hades_freeze','Sparse probes on free coordinates',...
                       'Verify nonzero pins and the sparsity and norm of both probes.');

% Prepare the one-spin control fixture
[spin_system,control]=hades_fixture();

% Pin seven of fifteen nonzero waveform coordinates
guess=(1:15)/15;
control.pulse_dt=ones(size(guess));
control.freeze=mod(1:15,2)==0;
control.max_iter=1;
spin_system=optimcon(spin_system,control);

% Compare two seeded supports and their Gaussian component magnitudes
supports=false(2,numel(guess));
for k=1:2

    % Record all evaluations for this direction
    rng(k,'twister');
    points=zeros(9,numel(guess));
    calls=0;

    % Compare the recorded probes to the accepted centre
    [x,~]=fmaxnewton(spin_system,@objective,guess);
    assert(all(points(1:calls,control.freeze)==guess(control.freeze),'all'));
    assert(all(x(control.freeze)==guess(control.freeze)));
    plus=points(2,:)-guess;
    minus=points(3,:)-guess;
    assert(nnz(plus)==max(1,round(0.2*nnz(~control.freeze))));
    assert(norm(plus+minus,inf)<2*eps);
    assert(abs(norm(plus,2)-control.hades_sigma)<20*eps);
    supports(k,:)=(plus~=0);
    assert(diff(sort(abs(plus(plus~=0))))>2*eps,'probe components have equal magnitudes.');

end
assert(~isequal(supports(1,:),supports(2,:)),'seeded probes used identical supports.');

    % Count calls and retain every coordinate including the nonzero pins
    function [traj,fid]=objective(point,~)

        % Retain the complete waveform for each evaluation
        calls=calls+1;
        points(calls,:)=point;
        traj=point;
        fid=sum(point);

    end

end

