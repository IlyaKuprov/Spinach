% Test: kernel/dipolar_sodd | Anisotropic electron dipolar coupling
% Checks both ordered couplings for two electrons on the Z axis. Syntax:
%
%                   result=test_dipolar_sodd()
%
% Outputs:
%
%    result  - regression result structure for bare and scaled tensors
%
% talos@spindynamics.org

function result=test_dipolar_sodd()

% Register the analytic two-electron comparison
result=new_test_result('kernel/dipolar_sodd','Anisotropic electron dipolar coupling',...
                       'Spin-orbit scaling can generate a scalar coupling.');

% Double the longitudinal magnetic moment of the first electron
constants=spin_constants();
sys.magnet=1;
sys.isotopes={'E','E'};
sys.tols.prox_cutoff=3;
sys.output='hush';
sys.disable={'hygiene'};
sys.parallel={'local',1};
inter.coordinates={[0 0 0];[0 0 2]};
inter.zeeman.matrix={constants.freeg*diag([1 1 2]),constants.freeg*eye(3)};

% Get both ordered tensors without and with spin-orbit corrections
bare=create(sys,inter);
sys.enable={'sodd'};
scaled=create(sys,inter);

% Each directed pair carries half of the dipolar interaction
A=bare.inter.gammas(1)^2*constants.hbar*constants.mu0/(8*pi*(2e-10)^3);
for n=1:2

    % Only the longitudinal entry should change
    result=test_close(result,'bare dipole',bare.inter.coupling.matrix{n,3}/A,...
                      diag([1 1 -2]),0,10*eps,'the spatial kernel is traceless');
    result=test_close(result,'scaled dipole',scaled.inter.coupling.matrix{n,3}/A,...
                      diag([1 1 -4]),0,10*eps,'the scaled spin tensor retains its trace');

end

end

