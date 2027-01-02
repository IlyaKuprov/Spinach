% Test: kernel/crystal_components | Solid-effect components in a static crystal
% Checks the nuclear raising and lowering terms of a tilted hyperfine
% coupling against their direct rotational expansions. Syntax:
%
%                    result=test_crystal_components()
%
% Outputs:
%
%    result   - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_crystal_components()

% Declare the test
result=new_test_result('kernel/crystal_components','Static solid-effect components',...
                       'The sequence must receive only the requested transition.');

% Electron and proton with a tilted hyperfine tensor
sys.magnet=14.1;
sys.isotopes={'E','1H'};
inter.coupling.eigs=cell(2,2);
inter.coupling.euler=cell(2,2);
inter.coupling.eigs{1,2}=[-1e6 -2e6 3e6];
inter.coupling.euler{1,2}=[0.1 0.2 0.3];
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Observe each component at the same crystal orientation
parameters.spins={'1H'};
parameters.offset=0;
parameters.orientation=[0.4 1.2 2.5];
observe=@(~,~,H,~,~)H;
H_plus=crystal(spin_system,observe,parameters,'se_dnp_h+');
H_minus=crystal(spin_system,observe,parameters,'se_dnp_h-');

% Check the transition direction and amplitude against the direct expansion
[I,Q]=hamiltonian(assume(spin_system,'se_dnp_h+'));
result=test_close(result,'raising',H_plus,I+orientation(Q,parameters.orientation),0,1e-12,...
                  'The raising component must not be averaged with its adjoint.');
result=test_close(result,'lowering',H_minus,H_plus',0,1e-12,...
                  'The lowering component is the adjoint of the raising component.');

% A single powder orientation must give the same raising component
parameters.grid=struct('alphas',0.4,'betas',1.2,'gammas',2.5,'weights',1);
result=test_close(result,'powder',powder(spin_system,observe,parameters,'se_dnp_h+'),H_plus,0,1e-12,...
                  'Powder and crystal must preserve the same transition.');

end

