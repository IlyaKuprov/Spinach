% Test: kernel/phonon_split | Transverse damping over complete turns
% Checks pulsed_field against the simultaneous coherent and phonon
% generator for a spin half precessing once per field stair. Syntax:
%
%                     result=test_phonon_split()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% At a dissipative increment of 0.01 per turn, allow one part in
% 10^5 of the unit magnetisation for second-order splitting error.

function result=test_phonon_split()

% Test a non-commuting dissipator at a stroboscopic sampling interval
result=new_test_result('kernel/phonon_split','Transverse damping',...
                       'Full turns must not remove transverse damping.');

% Set up a spin half in the laboratory frame
sys.magnet=1;
sys.isotopes={'1H'};
inter.temperature=1;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
spin_system=assume(spin_system,'labframe');

% Switch the Hamiltonian from X at zero field to Z at one Tesla
X=[0 1; 1 0];
Z=diag([1 -1]);
omega=1e11;
H=omega*Z/2;
parameters.hzeeman=omega*(Z-X)/2;
parameters.field_prof=@(t)1;
parameters.timestep=2*pi/omega;
parameters.nsteps=100;
parameters.nout=1;
parameters.coil=X;
parameters.phonon_x=X;
parameters.phonon_alpha=1;
parameters.phonon_i0=0.01/(8*pi^2);
spin_system.rlx.temperature=spin_system.tols.hbar*omega/(spin_system.tols.kbol*log(3));

% Propagate the zero-field Gibbs state with the combined generator
rho=(eye(2)-X/2)/2;
R=rlx_phonon(spin_system,H,X,parameters.phonon_i0,1,spin_system.rlx.temperature,'liouv');
L=kron(eye(2),H)-kron(H.',eye(2))+1i*R;
duration=parameters.nsteps*parameters.timestep;
reference=X(:)'*expm(full(-1i*L*duration))*rho(:);

% Compare the final transverse magnetisation after one hundred turns
answer=pulsed_field(spin_system,parameters,H,[],[]);
result=test_close(result,'transverse relaxation',answer.obs(end),reference,1e-5,0,...
                  'The split evolution must reproduce the combined exponential.');

% Remove the bath and check that the initial magnetisation returns
parameters.phonon_i0=0;
answer=pulsed_field(spin_system,parameters,H,[],[]);
result=test_true(result,'coherent turns',all(abs(answer.obs+0.5)<1e-12),...
                 'Without the bath every full turn restores the initial state.');

end

