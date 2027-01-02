% Test: kernel/qnmr_pairs | Spin-half pairs in quadrupolar NMR
% Checks scalar couplings in shared and distinct rotating frames. Syntax:
%
%                    result=test_qnmr_pairs()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_qnmr_pairs()

% Describe the regression target
result=new_test_result('kernel/qnmr_pairs','Spin-half pairs in quadrupolar NMR',...
                       'Only like isotopes retain static flip-flop terms.');

% Specify a 100 Hz scalar coupling at zero chemical shift
sys.magnet=9.4;
sys.output='hush';
sys.disable={'hygiene'};
sys.parallel={'processes',1};
inter.zeeman.scalar={0,0};
inter.coupling.scalar=cell(2);
inter.coupling.scalar{1,2}=100;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Separate rotating frames retain only the longitudinal product
sys.isotopes={'1H','13C'};
spin_system=basis(create(sys,inter),bas);
H=hamiltonian(assume(spin_system,'qnmr'));
reference=50*pi*diag([1 -1 -1 1]);
reference=clean_up(spin_system,reference,spin_system.tols.liouv_zero);
result=test_close(result,'unlike nuclei',H,reference,eps(100*pi),0,...
                  'Different carriers must suppress exchange.');

% A common rotating frame also retains the two flip-flop terms
sys.isotopes={'1H','1H'};
spin_system=basis(create(sys,inter),bas);
H=hamiltonian(assume(spin_system,'qnmr'));
reference(2,3)=100*pi;
reference(3,2)=100*pi;
reference=clean_up(spin_system,reference,spin_system.tols.liouv_zero);
result=test_close(result,'like nuclei',H,reference,eps(100*pi),0,...
                  'A shared carrier must preserve exchange.');

end

