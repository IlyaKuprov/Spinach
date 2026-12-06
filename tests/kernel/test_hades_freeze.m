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
result=new_test_result('optimcon/hades_freeze','Sparse probes on free coordinates',...
                       'Verify nonzero pins and the sparsity and norm of both probes.');
[spin_system,control]=hades_fixture();

% Pin seven of fifteen nonzero waveform coordinates
guess=(1:15)/15;
control.pulse_dt=ones(size(guess));
control.freeze=mod(1:15,2)==0;
control.max_iter=1;
spin_system=optimcon(spin_system,control);
rng(71,'twister');
points=zeros(9,numel(guess));
calls=0;

% Compare the recorded probes to the accepted centre
[x,~]=fmaxnewton(spin_system,@objective,guess);
assert(all(points(1:calls,control.freeze)==guess(control.freeze),'all'));
assert(all(x(control.freeze)==guess(control.freeze)));
plus=points(2,:)-guess;
minus=points(3,:)-guess;
assert(nnz(plus)==max(1,round(0.2*nnz(~control.freeze))));
assert(norm(plus+minus,Inf)<2*eps);
assert(abs(norm(plus)-control.hades_sigma)<20*eps);

    % Count calls and retain every coordinate including the nonzero pins
    function [traj,fid]=objective(point,~)
        calls=calls+1;
        points(calls,:)=point;
        traj=point;
        fid=sum(point);
    end

end


