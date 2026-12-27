% Test: optimcon/bs_quadratures | Bloch-Siegert control axes
% Check the quadrature restrictions for a shared carrier. Syntax:
%
%                  result=test_bs_quadratures()
%
% Outputs:
%
%    result - registered test result
%
% Talos <talos@spindynamics.org>

function result=test_bs_quadratures()

% Register the regression
result=new_test_result('optimcon/bs_quadratures','Bloch-Siegert control axes',...
                       'Check quadratures sharing a carrier.');

% One proton in a static field
sys.isotopes={'1H'};
sys.magnet=10.2;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=test_spin_system(sys,struct(),bas);

% Resonant excitation
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
control.isotopes={'1H'};
control.channels=[1 1];
control.drifts={{zeros(2)}};
control.rho_init={operator(spin_system,'Lz','1H')};
control.rho_targ={Ly};
control.pulse_dt=[1e-4 1e-4];
control.pwr_levels=2*pi*500;

% Cartesian and jointly rotated axes preserve the squared field
control.bsiegert=true();
control.operators={Lx,Ly};
optimcon(spin_system,control);
control.operators={(Lx+sqrt(3)*Ly)/2,(Ly-sqrt(3)*Lx)/2};
optimcon(spin_system,control);

% Oblique axes are valid without the quadratic shift
control.operators={Lx,(Lx+sqrt(3)*Ly)/2};
control.bsiegert=false();
optimcon(spin_system,control);

% Equal amplitudes on these axes give three squares rather than two
control.bsiegert=true();
refused=false();
try
    optimcon(spin_system,control);
catch err
    refused=contains(err.message,'orthogonal');
end
result=test_true(result,'oblique axes',refused,...
                 'A sum of squares omits the shared-carrier cross term.');

end

