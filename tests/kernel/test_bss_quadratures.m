% Test: optimcon/bss_quadratures | Bloch-Siegert control quadratures
% Checks transverse control axes on shared and distinct carriers. Syntax:
%
%                    result=test_bss_quadratures()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% Talos <talos@spindynamics.org>

function result=test_bss_quadratures()

% Register the test
result=new_test_result('optimcon/bss_quadratures',...
                       'Bloch-Siegert control quadratures',...
                       'Only orthogonal controls can share a carrier with the correction enabled.');

% Two distinct carriers
sys.isotopes={'1H','13C'};
sys.magnet=1;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,struct(),bas);

% Interleave a carbon control with two rotated proton quadratures
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
Cx=operator(spin_system,'Lx','13C');
control.isotopes=sys.isotopes;
control.channels=[1;2;1];
control.operators={(Lx+Ly)/sqrt(2),Cx,(Ly-Lx)/sqrt(2)};

% One-slice state transfer
control.drifts={{0*Lx}};
control.rho_init={state(spin_system,'Lx','1H')};
control.rho_targ={state(spin_system,'Ly','1H')};
control.pwr_levels=2*pi*1e3;
control.pulse_dt=1e-5;
control.method='rbfgs';
control.bsiegert=true();

% The rotated pair and the independent carbon axis must be accepted
compiled=optimcon(spin_system,control);
result=test_true(result,'independent axes',compiled.control.bsiegert,...
                 'An orthogonal pair and a separate carrier must allow the correction.');

% Reject duplicate and oblique axes even when separated by another carrier
control.operators{1}=Lx;
bad_axes={Lx,(Ly-Lx)/sqrt(2)};
for n=1:numel(bad_axes)

    % Check the specific reason for rejection
    control.operators{3}=bad_axes{n};
    refused=false();
    try
        optimcon(spin_system,control);
    catch err
        if ~strcmp(err.identifier,'Spinach:optimcon:bss_quadratures'), rethrow(err); end
        refused=true();
    end

    % The correction lacks the cross term between these controls
    result=test_true(result,sprintf('non-orthogonal pair %d',n),refused,...
                     'Non-orthogonal axes on one carrier must be rejected.');

end

end

