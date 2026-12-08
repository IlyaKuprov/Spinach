% Test: kernel/mas_drift_frames | MAS drift frames
% Tests numerical frame ordering and phase indexing of MAS drift stacks,
% their weights, and the legacy single-frame call. Syntax:
%
%                    result=test_mas_frames()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% Talos <talos@spindynamics.org>

function result=test_mas_frames()

% Field and isotopes of the coupled heteronuclear system
sys.isotopes={'15N','13C'};
sys.magnet=9.4;

% Non-zero isotropic shifts and an axial coupling tensor
inter.zeeman.scalar={12,35};
inter.coupling.matrix={[],[100   0    0;...
                             0 100    0;...
                             0   0 -200];[],[]};

% Hilbert space basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Build the spin system in the laboratory frame
spin_system=assume(test_spin_system(sys,inter,bas),'labframe');

% Rotor axis, phase sampling, and pulse length in ticks
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.n_ticks=4;
parameters.n_phases=2;
parameters.n_slices=5;

% Two crystallite orientations with unequal weights
parameters.grid=struct('alphas',[0 0.2],'betas',[0.1 0.8],...
                       'gammas',[0.2 0.3],'weights',[1 3]/4);

% Specify the nitrogen frame followed by the carbon frame
parameters.rframes={{'15N',2},{'13C',1}};

% Calculate the MAS drift stacks and weights
[drifts,weights]=mas_drifts(spin_system,parameters);

% Initialise the test result
result=new_test_result('kernel/mas_drift_frames','MAS drift frames',...
                       'Checks ordered numerical frames.');

% Check the weight of each orientation and phase pair
result=test_close(result,'case weights',weights,[1;1;3;3]/8,0,0,...
                  'Weights follow orientation, then phase.');

% Get the laboratory frame Hamiltonian components
[H,Q]=hamiltonian(spin_system);

% Independently sample orientation two, phase two, at its first midpoint
D=euler2dcm(0,acos(parameters.axis(3)),0)*...
  euler2dcm(0,0,5*pi/4)*euler2dcm(0.2,0.8,0.3);
[alpha,beta,gamma]=dcm2euler(D);

% Add the anisotropic part at this orientation
H=H+orientation(Q,[alpha beta gamma]);

% Get the nitrogen and carbon carrier Hamiltonians
Cn=carrier(spin_system,'15N');
Cc=carrier(spin_system,'13C');

% Transform about nitrogen at second order, then carbon at first order
H=rotframe(spin_system,Cn,(H+H')/2-Cc,'15N',2);
H=rotframe(spin_system,Cc,(H+H')/2+Cc,'13C',1);

% Each carrier subtraction and restoration rounds at the carrier scale
abs_tol=2*eps*(norm(Cn,'fro')+norm(Cc,'fro'));

% Compare the first tick with the independent midpoint calculation
result=test_close(result,'ordered frames',drifts{4}{1},H,abs_tol,0,...
                  'Sample the nonzero phase at the first tick midpoint.');

% Check that the drift repeats after one rotor period
result=test_close(result,'cycle wrap',drifts{4}{5},drifts{4}{1},0,0,...
                  'A full revolution repeats the tick.');

% Compare legacy and explicit single-frame calls with uniform grid weights
parameters.grid.weights=[0.5 0.5];

% Select the legacy nitrogen frame
parameters=rmfield(parameters,'rframes');
parameters.spins={'15N'};

% Build a single nitrogen spin in the laboratory frame
sys.isotopes={'15N'};
shielding.zeeman.matrix={diag([-15 -15 30])};
spin_system=assume(test_spin_system(sys,shielding,bas),'labframe');

% Calculate the drifts with the legacy frame specification
legacy=mas_drifts(spin_system,parameters);

% Calculate the drifts with second order specified explicitly
parameters.rframes={{'15N',2}};
explicit=mas_drifts(spin_system,parameters);

% Compare the second tick of the first ensemble member
result=test_close(result,'legacy frame',legacy{1}{2},explicit{1}{2},0,0,...
                  'Legacy and second-order drifts agree at this tick.');

% Check that first order gives a distinct drift at the sampled tick
parameters.rframes={{'15N',1}};
first_order=mas_drifts(spin_system,parameters);
order_gap=norm(first_order{1}{2}-explicit{1}{2},'fro');

% Allow one carrier-scale rounding error on each drift
abs_tol=2*eps*norm(carrier(spin_system,'15N'),'fro');

% Require the order gap to exceed the roundoff of the comparison
result=test_true(result,'order sensitivity',order_gap>abs_tol,...
                 'First and second orders differ at the sampled tick.');

end


