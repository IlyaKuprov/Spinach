% Test: kernel/grape_repeat | Tied GRAPE repetition
% Tests tied Cartesian repetition through the full GRAPE objective. Syntax:
%
%                  result=test_grape_repeat()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_grape_repeat()

% Initialise the regression result
result=new_test_result('kernel/grape_repeat','Tied GRAPE repetition',...
                       'tied controls must preserve the full drift sequence and pull derivatives back.');

% One-spin system at zero field
sys.isotopes={'1H'};
sys.magnet=0;
sys.output='hush';
sys.parallel={'processes',1};
inter.zeeman.scalar={0};

% Hilbert-space basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=basis(create(sys,inter),bas);

% Transfer from Sx to Sz under y control
S=pauli(2);
control.isotopes={'1H'};
control.channels=1;
control.operators={S.y};
control.rho_init={S.x};
control.rho_targ={S.z};

% Full-time pulse with unequal, noncommuting drift slices
control.pwr_levels=1;
control.pulse_dt=[0.02 0.03 0.04 0.01];
control.drifts={{S.z,-2*S.z,S.x,0.4*S.z}};

% Newton iterations
control.method='newton';
control.max_iter=4;

% Norm-square penalty and control bounds
control.penalties={'NS'};
control.p_weights=0.2;
control.l_bound=-100;
control.u_bound=100;

% Set up the control problem without plotting
control.plotting={};
spin_system=optimcon(spin_system,control);

% Compare the tied objective to evaluation on the complete waveform
waveform=[2 4];
[~,fid,grad,hess]=grape_repeat(waveform,spin_system);
[~,expected]=grape_xy([waveform waveform],spin_system);
result=test_close(result,'expanded fidelity and penalty',fid,expected,0,0,...
                  'physical fidelity and penalties are both evaluated over all repeats');

% Perturb the short waveform along the test direction
direction=[-0.7 0.5];
delta=eps^(1/3);
wf_plus=waveform+delta*direction;
wf_minus=waveform-delta*direction;

% Move both copies together on the complete waveform
[~,fid_plus,grad_plus]=grape_xy([wf_plus wf_plus],spin_system);
[~,fid_minus,grad_minus]=grape_xy([wf_minus wf_minus],spin_system);

% Spin-half rotation bounds the cubic Taylor term; the penalty is quadratic
block_dt=sum(reshape(control.pulse_dt,numel(direction),[]),2);
trunc_tol=(delta^2/6)*(abs(direction)*block_dt)^3;

% Round-off from two matrix products per dwell divided by the 2*delta span
roundoff=size(S.y,1)*numel(control.pulse_dt)*eps/delta;
fid_tol=trunc_tol+roundoff*(norm(fid_plus)+norm(fid_minus));

% Check the physical and penalty derivatives along the test direction
deriv=reshape(sum(grad.*direction,2),1,[]);
result=test_close(result,'tied directional derivative',deriv,...
                  (fid_plus-fid_minus)/(2*delta),fid_tol,0,...
                  'a tied perturbation changes the controls at every repeated time');

% Estimate the tied Hessian action by central differences of the full gradient
grad_diff=(grad_plus-grad_minus)/(2*delta);
expected=reshape(grad_diff(:,1:2,:)+grad_diff(:,3:4,:),2,[]);

% Apply each tied Hessian to the perturbation direction
observed=zeros(size(expected));
for n=1:size(hess,3)
    observed(:,n)=hess(:,:,n)*direction.';
end

% The block gradient adds a dwell factor; summing two copies has norm sqrt(2)
hess_tol=norm(block_dt)*trunc_tol+sqrt(2)*roundoff*...
         (norm(grad_plus(:))+norm(grad_minus(:)));

% Check both Hessian axes against an expanded, tied perturbation
result=test_close(result,'tied Hessian action',observed,expected,hess_tol,0,...
                  'both input and output derivative axes are tied across the full time grid.');

% Optimise the actual short guess through the public optimiser
optimised=fmaxnewton(spin_system,@grape_repeat,waveform);
[~,improved]=grape_repeat(optimised,spin_system);

% Check the short waveform shape and the gain in physical fidelity
result=test_true(result,'short guess optimisation',...
                 isequal(size(optimised),size(waveform))&&improved(1)>fid(1),...
                 'the public optimiser improves fidelity without untying the repeats.');

% Capture the wrapper's reason for refusal through the optimiser
try
    fmaxnewton(spin_system,@grape_repeat,[2 4 3]);
    bad_guess='';
catch err
    bad_guess=err.message;
end

% Check that refusal is due to a block that does not tile the full timing grid
result=test_true(result,'incomplete tiling',...
                 contains(bad_guess,'block length must divide'),...
                 'the objective must reject a guess that cannot tile the full timing grid.');

end


