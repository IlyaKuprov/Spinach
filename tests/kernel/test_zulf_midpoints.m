% Test: kernel/zulf_midpoints | Midpoint field holds in zero-field NMR
% Compares the first quadrature sample after a field drop with direct
% matrix exponentials at the analytic midpoints of an exponential ramp.
% Syntax:
%
%                   result=test_zulf_midpoints()
%
% Outputs:
%
%    result - test record with relative signal comparisons
%
% A coupled pair makes the thermal state sensitive to field changes.
% The relative tolerance allows for numerical propagation error.

function result=test_zulf_midpoints()

% Describe the expected propagation
result=new_test_result('kernel/zulf_midpoints','Midpoint field holds in zero-field NMR',...
                       'Each equal dwell uses the field at its midpoint.');

% Couple two nuclei with different magnetogyric ratios
sys.magnet=1e-5;
sys.isotopes={'1H','13C'};
inter.coupling.scalar={0,140;140,0};
inter.temperature=298;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Choose a pure exponential over two decay times
parameters.drop_time=0.002;
parameters.drop_rate=1000;
parameters.drop_field=sys.magnet*exp(-2);
parameters.sweep=1000;
parameters.npoints=2;
parameters.detection='quadrature';
parameters.flip_angle=pi/2;

% Build the initial Zeeman and constant coupling generators
H=hamiltonian(assume(spin_system,'labframe','zeeman'));
J=hamiltonian(assume(spin_system,'labframe','couplings'));
Z=sparse(size(H,1),size(H,2));

% Weight the pulse and receiver by the carbon to proton gamma ratio
ratio=spin('13C')/spin('1H');
Sy=operator(spin_system,'Ly','1H')+ratio*operator(spin_system,'Ly','13C');
coil=coil_state(spin_system,'L+','1H')+ratio*coil_state(spin_system,'L+','13C');

% Check both a single hold and a sequence of unequal fields
for n=[1 4]

    % Propagate the thermal state using the analytic midpoint fields
    rho=equilibrium(spin_system);
    dt=parameters.drop_time/n;
    for k=1:n
        rho=expm(-1i*dt*full(J+exp(-parameters.drop_rate*(k-0.5)*dt)*H))*rho;
    end

    % Detect immediately after the pulse
    ref=coil'*step(spin_system,Sy,rho,parameters.flip_angle);

    % Compare with the first acquired point relative to the reference
    parameters.drop_npoints=n;
    fid=zulf_abrupt(spin_system,parameters,H,Z,Z);
    result=test_close(result,['Dwell count ' num2str(n)],fid(1)/ref,1,1e-8,0,...
                      'The first sample must reproduce the direct midpoint propagation.');

end

end

