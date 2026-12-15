% Test: kernel/multiprop_adaptive | Adaptive repeated propagator application
% Tests adaptive repeated propagator application. Syntax:
%
%                    result=test_multiprop_adaptive()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test checks binary adaptive squaring in multiprop() against explicit
% matrix-power references for state vectors and density matrices, and
% verifies clean-up after propagator squaring.
%
% ilya.kuprov@weizmann.ac.il

function result=test_multiprop_adaptive()

% Announce the test target
fprintf('TESTING: Adaptive repeated propagator application\n');

% State the propagation target of the test
result=new_test_result('kernel/multiprop_adaptive',...
                       'Adaptive repeated propagator application',...
                       'multiprop() must apply propagators repeatedly by binary adaptive squaring.');

% Build the minimum Spinach system fields required by clean_up()
spin_system.sys.enable={};
spin_system.sys.disable={};
spin_system.bas.formalism='zeeman-liouv';
spin_system.tols.prop_chop=0;
spin_system.tols.dense_matrix=0.15;
spin_system.tols.small_matrix=200;

% Define a non-normal sparse propagator and a state vector
P=sparse([0.90 0.10 0.00;0.00 0.80 0.20;0.05 0.00 0.70]);
rho=[1.0;2.0;3.0];
N=uint64(13);

% Compare state-vector propagation with an explicit matrix power
rho_obs=multiprop(spin_system,P,rho,N);
rho_ref=(P^double(N))*rho;
result=test_close(result,'state vector propagation',rho_obs,rho_ref,1e-14,1e-14,...
                  'Liouville-space and wavefunction states are propagated by left multiplication');

% Define a diagonal sparse propagator and a state vector
P=spdiags([0.95;0.80;0.65],0,3,3);
rho=[1.0;2.0;3.0];
N=uint64(11);

% Compare sparse diagonal state-vector propagation with a matrix-power reference
rho_obs=multiprop(spin_system,P,rho,N);
rho_ref=(P^double(N))*rho;
result=test_close(result,'sparse diagonal vector propagation',rho_obs,rho_ref,1e-14,1e-14,...
                  'sparse diagonal propagators follow the generic squaring path');

% Define a square Liouville-space vector stack
P=sparse([0.90 0.10 0.00;0.00 0.80 0.20;0.05 0.00 0.70]);
rho=eye(3);
N=uint64(5);

% Compare vector-stack propagation with an explicit matrix-power reference
rho_obs=multiprop(spin_system,P,rho,N);
rho_ref=(P^double(N))*rho;
result=test_close(result,'square Liouville vector-stack propagation',rho_obs,rho_ref,1e-14,1e-14,...
                  'Liouville-space vector stacks are propagated by left multiplication');

% Check the zero-step shortcut
rho_obs=multiprop(spin_system,P,rho,0);
result=test_close(result,'zero-step propagation',rho_obs,rho,1e-15,1e-15,...
                  'zero applications of a propagator leave the state unchanged');

% Check scalar vector branch consistency
spin_system.bas.formalism='zeeman-wavef';
rho_obs=multiprop(spin_system,0.5,2.0,3);
result=test_close(result,'scalar vector propagation',rho_obs,0.25,1e-15,1e-15,...
                  'one-dimensional state vectors follow the vector propagation branch');

% Define a Hilbert-space unitary propagator and a density matrix
spin_system.bas.formalism='zeeman-hilb';
S=pauli(2);
H=2*pi*(0.30*S.x+0.70*S.z);
P=expm(-1i*H*0.125);
rho=S.x+0.25*S.y+0.10*S.z;
N=15;

% Compare density-matrix propagation with an explicit matrix power
P_ref=P^N;
rho_obs=multiprop(spin_system,P,rho,N);
rho_ref=P_ref*rho*P_ref';
result=test_close(result,'density matrix propagation',rho_obs,rho_ref,1e-13,1e-13,...
                  'Hilbert-space density matrices are propagated by left and right multiplication');

% Define a sparse non-unitary propagator and a sparse density matrix
P=sparse([0.90 0.10 0.00;0.00 0.80 0.20;0.05 0.00 0.70]);
rho=sparse([1.0 0.2 0.0;0.2 0.6 0.1;0.0 0.1 0.4]);
N=uint64(6);

% Compare sparse density-matrix propagation with an explicit matrix power
P_ref=P^double(N);
rho_obs=multiprop(spin_system,P,rho,N);
rho_ref=P_ref*rho*P_ref';
result=test_close(result,'sparse density propagation',rho_obs,rho_ref,1e-14,1e-14,...
                  'sparse Hilbert-space density matrices follow direct binary-power action');

% Define a diagonal sparse propagator and a density matrix
P=spdiags(exp(1i*[0.10;0.20;0.30]),0,3,3);
rho=[1.0 0.2+0.1i 0.0;0.2-0.1i 0.6 0.1;0.0 0.1 0.4];
N=uint64(7);

% Compare sparse diagonal density-matrix propagation with an explicit matrix power
P_ref=P^double(N);
rho_obs=multiprop(spin_system,P,rho,N);
rho_ref=P_ref*rho*P_ref';
result=test_close(result,'sparse diagonal density propagation',rho_obs,rho_ref,1e-13,1e-13,...
                  'sparse diagonal propagators follow the generic density-matrix path');

% Enable clean-up after propagator squaring
spin_system.bas.formalism='zeeman-liouv';
spin_system.tols.prop_chop=1e-6;

% Check cleanup after state-vector branch squaring
P=speye(2)+sparse([0 1e-8;0 0]);
rho=[0;1];
rho_obs=multiprop(spin_system,P,rho,4);
rho_ref=[0;1];
result=test_close(result,'squaring cleanup',rho_obs,rho_ref,1e-15,1e-15,...
                  'small elements generated by propagator squaring are removed');

% Check row-vector rejection
caught=false;
try
    multiprop(spin_system,P,[1 0],3);
catch
    caught=true;
end

% Record whether the invalid shape was rejected
result=test_true(result,'row vector rejection',caught,...
                 'row vectors are not valid Spinach state vectors');

end

