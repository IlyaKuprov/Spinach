% Test: kernel/rlx_validity | Anisotropic relaxation validity
% Checks the rotational diffusion validity screen. Syntax:
%
%                  result=test_rlx_validity()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% At zero shift the on-shell kernel is quadratic in the shielding
% anisotropy. Tripling it reduces the estimated relaxation time
% from about 39 to 4.3 microseconds, between the principal times.

function result=test_rlx_validity()

% State the validity condition
result=new_test_result('kernel/rlx_validity','Anisotropic relaxation validity',...
                       'one slow axis must suffice to reject the approximation.');

% Proton with axially symmetric rotational diffusion
sys.magnet=14.1;
sys.isotopes={'1H'};
sys.disable={'asyredf'};
inter.tau_c={[1 10]*1e-6};
inter.equilibrium='zero';
inter.rlx_keep='labframe';
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Check both evaluations of the same kernel
theories={'redfield','naka-zwan'};
names={'Redfield','Nakajima-Zwanzig'};
for n=1:numel(theories)

    % Select the zero-shift on-shell kernel
    inter.relaxation=theories(n);
    if strcmp(theories{n},'naka-zwan')
        inter.nz_shift=0;
        inter.nz_onshell=true;
    end

    % Locate the weak and strong shielding regimes
    inter.zeeman.matrix={diag([10 20 -30])};
    R=relaxation(test_spin_system(sys,inter,bas));
    t_relax=1/max(abs(diag(R)));
    result=test_true(result,[names{n} ' time scales'],...
                     (t_relax>10e-6)&&(t_relax/9>1e-6)&&(t_relax/9<10e-6),...
                     'only the longer correlation time should exceed the stronger shielding estimate');

    % Require the theory-specific diagnostic
    inter.zeeman.matrix={3*inter.zeeman.matrix{1}};
    spin_system=test_spin_system(sys,inter,bas);
    rejected=false;
    try
        relaxation(spin_system);
    catch err
        rejected=strcmp(err.message,['T1,2>>tau_c validity condition violation in ' names{n} ' theory']);
    end
    result=test_true(result,[names{n} ' slow axis'],rejected,...
                     'the longer correlation time alone must trigger the validity error');

end

end

