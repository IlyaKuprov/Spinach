% Test: kernel/rotor_orient | Hamiltonian of a crystallite on a spinning rotor
% Checks the rotor composition against orientation.m, the vanishing rotor
% average of a secular rank two interaction at the magic angle, the output
% shape, and input rejection. Syntax:
%
%                    result=test_rotor_orient()
%
% Outputs:
%
%    result   - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_rotor_orient()

% Declare the test
result=new_test_result('kernel/rotor_orient','Crystallite on a spinning rotor',...
                       'Anisotropic Hamiltonian at specified rotor phases.');

% A carbon with a rhombic shielding tensor in the high-field frame
sys.magnet=14.1;
sys.isotopes={'13C'};
sys.output='hush';
sys.parallel={'processes',1};
inter.zeeman.eigs={[-30 10 20]};
inter.zeeman.euler={[0.3 0.7 1.1]};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);
spin_system=assume(spin_system,'nmr');
[~,Q]=hamiltonian(spin_system);
angles=[0.4 1.2 2.5];

% A rotor along the magnet at phase zero leaves the crystallite where it was
H=rotor_orient(Q,[0 0 1],angles,0);
result=test_close(result,'static limit',full(H{1}),full(orientation(Q,angles)),0,1e-12,...
                  'No tilt and no rotor phase reproduce orientation().');

% The rotor phase is a rotation around the rotor axis after the crystallite rotation
phase=0.9;
H=rotor_orient(Q,[0 0 1],angles,phase);
reference=orientation(Q,euler_sup(angles,[0 0 phase]));
result=test_close(result,'rotor phase',full(H{1}),full(reference),0,1e-12,...
                  'The rotor phase composes with the crystallite orientation.');

% Magic angle spinning averages a secular rank two interaction to zero
phases=2*pi*(0:6)/7;
H=rotor_orient(Q,[sqrt(2/3) 0 sqrt(1/3)],angles,phases);
average=zeros(size(H{1}));
scale=0;
for n=1:numel(H)
    average=average+full(H{n})/numel(H);
    scale=max(scale,norm(full(H{n}),'fro'));
end
result=test_close(result,'magic angle average',average/scale,zeros(size(average)),1e-12,0,...
                  'The rotor period average vanishes at the magic angle.');
result=test_true(result,'spinning modulation',scale>0,...
                 'The individual rotor phases carry a non-zero anisotropic Hamiltonian.');

% The output follows the shape of the phase array
H=rotor_orient(Q,[sqrt(2/3) 0 sqrt(1/3)],angles,zeros(2,3));
result=test_true(result,'output shape',iscell(H)&&isequal(size(H),[2 3]),...
                 'One Hamiltonian per element of the rotor phase array.');

% Reject a spinning axis that is not normalised
rejected=false;
try
    rotor_orient(Q,[1 0 1],angles,0);
catch err
    rejected=contains(err.message,'normalised');
end
result=test_true(result,'malformed axis',rejected,...
                 'The spinning axis must be a unit vector.');

end

