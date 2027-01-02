% Test: kernel/fieldscan_magn | Magnetic field calibration
% Checks a longitudinal sweep for an isotropic electron. Syntax:
%
%                    result=test_fieldscan_magn()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% For g=2 the two moments are +/-1 Bohr magneton. Their thermal
% average is tanh(muB*B/(k*T)) and is conserved during the sweep
% because all Hamiltonians commute with the moment operator.

function result=test_fieldscan_magn()

% State the field calibration requirement
result=new_test_result('kernel/fieldscan_magn','Magnetic field calibration',...
                       'the sweep must use the requested fields in tesla.');

% Specify an isotropic electron at one kelvin
sys.magnet=1;
sys.isotopes={'E'};
inter.zeeman.matrix={2*eye(3)};
inter.temperature=1;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Sweep a longitudinal field in one nanosecond
parameters.fields=[0.5 1];
parameters.npoints=2;
parameters.sweep_time=1e-9;
parameters.orientation=[0 0 0];

% Check the grid and the conserved thermal moment
spin_system=test_spin_system(sys,inter,bas);
[fields,z_magn]=fieldscan_magn(spin_system,parameters);
moment=tanh(spin_system.tols.muB*parameters.fields(1)/...
            (spin_system.tols.kbol*inter.temperature));
result=test_close(result,'field grid',fields,parameters.fields,0,0,...
                  'both endpoints must be returned in tesla.');
result=test_close(result,'thermal moment',z_magn,[moment moment],1e-9,0,...
                  'the initial populations must be conserved to numerical precision.');

% Reject a Zeeman Hamiltonian already scaled by two tesla
sys.magnet=2;
spin_system=test_spin_system(sys,inter,bas);
rejected=false;
try
    fieldscan_magn(spin_system,parameters);
catch exception
    rejected=contains(exception.message,'sys.magnet');
end
result=test_true(result,'construction field',rejected,...
                 'the Zeeman Hamiltonian must be built at one tesla.');

end

