% Test: kernel/solid_harmonics | Solid-effect Fourier harmonics
% Checks longitudinal steady states for a tilted electron-proton coupling.
% The independent reference uses the Cartesian tensor to separate the two
% rotating harmonics before constructing the leading KB commutator.
%
% talos@spindynamics.org

function result=test_solid_harmonics()

% Describe the two frames under test
result=new_test_result('kernel/solid_harmonics','Solid-effect Fourier harmonics',...
                       'Keep the two pseudosecular Fourier components distinct.');

% Give the hyperfine field non-zero transverse components with different phases
sys.magnet=3.4;
sys.isotopes={'E','1H'};
A=1e5*[0 0 3; 0 0 4; 3 4 0];
inter.coupling.matrix=cell(2);
inter.coupling.matrix{1,2}=A;
inter.relaxation={'t1_t2'};
inter.r1_rates={100,0.1};
inter.r2_rates={1e5,1e3};
inter.rlx_keep='secular';
inter.equilibrium='zero';
inter.temperature=4.2;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Specify the irradiation and detection
parameters.mw_pwr=2*pi*250e3;
parameters.nuclear_frq=2*pi*144.76e6;
parameters.calc_type='steady_state';
coils=[coil_state(spin_system,'Lz',1) coil_state(spin_system,'Lz',2)];

% Construct the coefficient of exp(+i*omega*t) directly from the Cartesian tensor in Hz
Hp=pi*(A(3,1)-1i*A(3,2))*operator(spin_system,{'Lz','L+'},{1,2})+...
   (parameters.mw_pwr/4)*operator(spin_system,'L-',1);
F=operator(spin_system,'Lz',2)-operator(spin_system,'Lz',1);

% Use the same thermal source in both steady-state calculations
[H,Q]=hamiltonian(assume(spin_system,'labframe'),'left');
rho=equilibrium(spin_system,H,Q,[0 0 0]);
unit=unit_state(spin_system);
R=relaxation(spin_system,[0 0 0])-unit*unit';

% Check both the static sum and the sign-sensitive first KB commutator
theories={'exact','kb_first_order'};
generators={parameters.nuclear_frq*F+Hp+Hp',(Hp*Hp'-Hp'*Hp)/parameters.nuclear_frq};
for k=1:numel(theories)

    % Compare the observable, not just the norm or Hermiticity of the harmonics
    parameters.theory=theories{k};
    actual=solid_effect(spin_system,parameters);
    expected=real(coils'*((R-1i*generators{k})\(R*rho)));
    result=test_close(result,theories{k},actual,expected,1e-9,0,...
                      'Electron and proton polarisations must match the Cartesian model.');

end

end


