% Test: kernel/thermal_scales | Thermal density and molar moment scales
% Tests Gibbs populations, energy shifts, and a field-swept resonance
% against the spin-half partition function. Syntax:
%
%                     result=test_thermal_scales()
%
% Outputs:
%
%      result - thermal density and magnetic moment checks

function result=test_thermal_scales()

% A non-unit concentration separates the density from molar observables
result=new_test_result('kernel/thermal_scales','Thermal density and molar moment scales',...
                       'Energy origins and concentration units must not affect Gibbs ratios.');
sys.magnet=1;
sys.isotopes={'E'};
inter.temperature=1;
inter.zeeman.scalar={2};
inter.chem.parts={1};
inter.chem.concs=0.37;
bas.approximation={'none'};
for f={'sphten-liouv','zeeman-liouv','zeeman-hilb'}

    % A gap of one thermal energy fixes the spin-half polarisation
    bas.formalism=f{1};
    s=test_spin_system(sys,inter,bas);
    Z=operator(s,'Lz',1,'left');
    coil=coil_state(s,'Lz',1);
    scale=s.tols.kbol/s.tols.hbar;
    expected=-inter.chem.concs*tanh(0.5)/2;

    % The common Boltzmann factor is smaller than machine epsilon
    rho=equilibrium(s,scale*(Z+80*speye(size(Z,1))));
    result=test_close(result,[f{1} ' energy origin'],trace(coil'*rho),expected,1e-8,0,...
                      'a common energy shift must cancel from the partition ratio');

    % Preserve the same dimensionless gap at a very small frequency
    s.rlx.temperature=1e-12/scale;
    rho=equilibrium(s,1e-12*Z);
    result=test_close(result,[f{1} ' weak field'],trace(coil'*rho),expected,1e-12,0,...
                      'a weak left product is not a commutator');

    % A large gap gives the ground state at finite temperature
    s.rlx.temperature=1;
    rho=equilibrium(s,3e4*scale*Z);
    result=test_close(result,[f{1} ' low temperature'],trace(coil'*rho),-inter.chem.concs/2,1e-12,0,...
                      'the absolute size of the partition function must not cause overflow');

end

% The thermal difference depends on the resonant frequency, not the field window
s.rlx.temperature=0.15;
par.window=[0.01 4.5];
par.mw_freq=9.5e9;
par.fwhm=0.01;
par.pp_tol=1e-7;
par.tm_tol=1e-10;
par.rspt_order=Inf;
Hz=hamiltonian(assume(s,'labframe','zeeman'));
Hc=hamiltonian(assume(s,'labframe','couplings'));
line=eigenfields(s,par,Hz,Hc,coil_state(s,'Lx',1));
expected=inter.chem.concs*tanh(pi*par.mw_freq/(scale*s.rlx.temperature));
result=test_close(result,'resonant population',line.pd,expected,1e-8,0,...
                  'thermal populations must be evaluated at the resonant field');

% A single molecule has a well-defined moment even at infinite dilution
s.rlx.temperature=1;
s.chem.concs=0;
par.grid='single_crystal';
par.orientation=[0 0 0];
par.fields=[1 1.1];
par.sweep_time=1e-11;
par.npoints=2;
mag=eqmag(s,par);
[~,scan]=fieldscan_magn(s,par);
expected=tanh(s.tols.muB/s.tols.kbol);
result=test_close(result,'molar moment',mag(3),expected,1e-9,0,...
                  'a molar equilibrium moment does not carry concentration');
result=test_close(result,'swept moment',scan,[expected expected],1e-9,0,...
                  'a longitudinal sweep preserves the moment per molecule');

% An unoccupied remote level must not erase a gap of one thermal energy
sys.isotopes={'E3'};
inter.chem.concs=1;
s=test_spin_system(sys,inter,bas);
rho=equilibrium(s,scale*diag([0 1 1e7]));
result=test_close(result,'remote level',rho(1,1),1/(1+exp(-1)),1e-8,0,...
                  'rounding errors must not grow unchecked during thermal squaring');

% Liouville space must refuse an energy range that it cannot resolve
bas.formalism='zeeman-liouv';
s=test_spin_system(sys,inter,bas);
for remote=[1e10 1e17]

    % A silent wrong population is worse than an error
    rejected=false;
    try
        equilibrium(s,scale*kron(speye(3),diag([0 1 remote])));
    catch err
        rejected=contains(err.message,'switch to Hilbert space');
    end
    result=test_true(result,'unresolved energy range',rejected,...
                     'imaginary-time propagation must refuse levels lost to round-off');

end

end

