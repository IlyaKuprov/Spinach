% Test: kernel/dnp_train | Repeated DNP train
% Checks repeated DNP transfer against chronological propagation of a
% detuned electron-proton density matrix. Syntax:
%
%                      result=test_dnp_train()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% Talos <talos@spindynamics.org>

function result=test_dnp_train()

% Electron-proton test system
sys.magnet=2*pi*14.8e6/spin('1H');
sys.isotopes={'E','1H'};

% Set up a small complete Liouville basis
bas.formalism='zeeman-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,struct(),bas);

% Single-spin Cartesian operators
sx=[0 1; 1 0]/2;
sy=[0 -1i; 1i 0]/2;
sz=diag([1 -1])/2;

% Electron controls and proton longitudinal operator
Ex=kron(sx,eye(2));
Ey=kron(sy,eye(2));
Iz=kron(eye(2),sz);

% Define a detuned drift with a pseudosecular hyperfine term
H0=2*pi*(8e6*kron(sz,eye(2))-14.8e6*Iz+...
         1.5e6*kron(sz,sx)+0.5e6*kron(sz,sz));

% Hamiltonian commutator in Liouville space
H=kron(eye(4),H0)-kron(transpose(H0),eye(4));

% Scalar relaxation and kinetics generators
R=-2e4*speye(16);
K=-3e4*speye(16);

% Initial electron state and complex receiver
receiver=-Iz+1i*Ey;
parameters.rho0=state(spin_system,'Lx','E');
parameters.coil=receiver(:);

% Noncommuting electron controls
parameters.pulse_ops={operator(spin_system,'Lx','E'),...
                      operator(spin_system,'Ly','E')};

% Pulse amplitudes on unequal time slices
parameters.slice_durs=[5 9 7]*1e-9;
parameters.amplitudes={2*pi*[12 0 -16]*1e6,2*pi*[0 20 8]*1e6};

% Initialise the independent reference signal before irradiation
reference=zeros(8,1);
rho=Ex/size(Ex,1);
reference(1)=trace(receiver'*rho);

% Build the reference signals by reapplying each physical slice
for n=1:7

    % Evolve in Hilbert space, including the scalar Liouville loss
    for k=1:numel(parameters.slice_durs)

        % Duration and Hamiltonian of the current segment
        dt=parameters.slice_durs(k);
        slice_ham=H0+parameters.amplitudes{1}(k)*Ex+...
                     parameters.amplitudes{2}(k)*Ey;

        % Apply the segment on both sides of the density matrix
        U=expm(-1i*dt*slice_ham);
        rho=exp(-5e4*dt)*(U*rho*U');

    end

    % Read the signed complex transfer without normalising
    reference(n+1)=trace(receiver'*rho);

end

% Initialise the regression result
result=new_test_result('kernel/dnp_train','Repeated DNP train',...
                       'Checks chronological slice order and complex detection across repeats.');

% Count one Liouville and two Hilbert contractions per slice, then apply P
block_ops=numel(parameters.slice_durs)*(size(H,1)+2*size(H0,1))+size(H,1);

% Compare one period before checking two and seven periods
for n=[1 2 7]

    % Run the train for the selected number of periods
    parameters.nloops=n;
    signal=dnp_train(spin_system,parameters,H,R,K);

    % Accumulate block round-off and both receiver overlaps in the signal 2-norm
    abs_tol=eps*norm((0:n)*block_ops+2*size(H,1))*...
            norm(parameters.coil)*norm(parameters.rho0);

    % Compare all period boundaries, including the unirradiated point
    result=test_close(result,sprintf('%d period(s)',n),signal,...
                      reference(1:n+1),abs_tol,0,...
                      'The train must match direct complex detection of the propagated density matrix.');

end

% Remove one Cartesian amplitude from the waveform
parameters.amplitudes{2}(end)=[];

% Check that the production entry point rejects the inconsistent input
try
    dnp_train(spin_system,parameters,H,R,K);
    refused=false;
catch err
    refused=strcmp(err.message,['parameters.amplitudes must contain two '...
                                'finite real rows matching parameters.slice_durs.']);
end

% Check the input-specific rejection
result=test_true(result,'inconsistent slice counts',refused,...
                 'Each Cartesian channel needs exactly one amplitude per slice.');

end

