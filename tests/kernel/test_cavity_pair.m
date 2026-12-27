% Test: kernel/cavity_pair | Cavity spin exchange
% Checks static spin exchange at fixed photon number. Syntax:
%
%                 result=test_cavity_pair()
%
% Outputs:
%
%    result - checks for unequal and matching spin carriers
%
% talos@spindynamics.org

function result=test_cavity_pair()

% Specify a proton-resonant mode coupled to the first spin only
result=new_test_result('kernel/cavity_pair','Cavity spin exchange',...
                       'Static flip-flops require matching signed carriers.');
sys.magnet=1;
sys.isotopes={'1H','13C','C5'};
sys.parallel={'processes',1};
sys.output='hush';
sys.disable={'hygiene'};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
inter.modes.frqs={[],[],spin('1H')/(2*pi)};
inter.modes.exchange=cell(3);
inter.modes.exchange{1,3}=1e4;
inter.coupling.scalar=cell(3);
inter.coupling.scalar{1,2}=100;

% Reject exchange between spins rotating at different frequencies
spin_system=basis(create(sys,inter),bas);
rejected=false;
try
    hamiltonian(assume(spin_system,'cavity'));
catch failure
    rejected=contains(failure.message,'matching signed carriers');
end
result=test_true(result,'unequal carriers',rejected,...
                 'carbon cannot exchange resonantly with the proton');

% Check the J/2 matrix element between opposite spin states in vacuum
sys.isotopes{2}='1H';
spin_system=basis(create(sys,inter),bas);
H=hamiltonian(assume(spin_system,'cavity'));
result=test_close(result,'matching carriers',H(6,11),2*pi*50,0,1e-12,...
                  'proton exchange must survive in the common frame');

% A traceless coupling enters the anisotropic output only
sys.isotopes{2}='13C';
inter.coupling=struct();
inter.coupling.matrix=cell(3);
inter.coupling.matrix{1,2}=diag([100 100 -200]);
spin_system=assume(basis(create(sys,inter),bas),'cavity');
H=hamiltonian(spin_system);
result=test_close(result,'invariant part',H(6,11),0,0,0,...
                  'traceless coupling must not affect the invariant part');

% Requesting the anisotropic part restores the carrier constraint
rejected=false;
try
    [~,~]=hamiltonian(spin_system);
catch failure
    rejected=contains(failure.message,'matching signed carriers');
end
result=test_true(result,'anisotropic exchange',rejected,...
                 'secular anisotropic exchange also needs a common carrier');

end

