% Test: kernel/period_lines | Complex periodic spectral lines
% Checks signed Floquet lines against native complex time acquisition. Syntax:
%
%                      result=test_period_lines()
%
% Outputs:
%
%   result - line reconstruction, coincident lines, and finite-window checks
%
% talos@spindynamics.org

function result=test_period_lines()

% Initialise the regression result
result=new_test_result('kernel/period_lines',...
                       'Complex periodic spectral lines',...
                       'Summed lines must reconstruct directly sampled complex FIDs.');

% Hilbert-space formalism and Hamiltonian tolerance
spin_system.bas.formalism='zeeman-hilb';
spin_system.tols.liouv_zero=1e-10;

% Set the acquisition grid and the first rotor tick
parameters.rate=2500;
parameters.npoints=45;
parameters.start_tick=2;
parameters.tick_rf={};
parameters.dwell=1/(3*parameters.rate);

% Specify the initial state, receiver, and per-crystal output
parameters.rho0=[0.2 0.3i;-0.3i 0.8];
parameters.coil=[0 1;0 0];
parameters.sum_up=false;

% Cartesian spin-half operators
X=[0 1;1 0]/2;
Y=[0 -1i;1i 0]/2;
Z=diag([1 -1])/2;

% Build one driven period with distinct, noncommuting Hamiltonians
H={2*pi*720*Z,2*pi*1030*X,2*pi*330*Y};

% Zero relaxation and kinetics generators
zero=zeros(2);

% Acquisition times at successive rotor ticks
time=(0:parameters.npoints-1)*parameters.dwell;

% Acquire the complex FID and resolve the spectral lines of the same period
fid=periodic_acquire(spin_system,parameters,H,zero,zero);
lines=periodic_lines(spin_system,parameters,H,zero,zero);

% Reconstruct the FID at every dwell from the unthresholded complex amplitudes
signal=lines(:,2).'*exp(-2i*pi*real(lines(:,1))*time);

% Compare the reconstructed signal with the acquired FID
result=test_close(result,'noncommuting complex reconstruction',...
                  signal,fid,1e-11,0,...
                  'Folded lines retain the phase and amplitude of the complex FID.');

% Reverse the rotor order and specify the RF at each tick
parameters.rate=-parameters.rate;
parameters.tick_rf={2*pi*120*Y,2*pi*90*Z,2*pi*70*X};

% Build the prefixes without using a receiver or initial state
prefix=period_propagators(spin_system,rmfield(parameters,{'rho0','coil'}),...
                          H,zero,zero,0:numel(H));

% Accumulate reference propagators in the order of ticks 2, 3, and 1
tick_time=1/(3*abs(parameters.rate));
P=expm(-1i*(H{2}+parameters.tick_rf{2})*tick_time);
Q=expm(-1i*(H{3}+parameters.tick_rf{3})*tick_time)*P;
U=expm(-1i*(H{1}+parameters.tick_rf{1})*tick_time)*Q;

% Check the common shift of the drift and RF against the reference products
result=test_close(result,'signed shifted prefixes',...
                  [prefix{2:end}],[P Q U],1e-12,0,...
                  'Reverse the rotor direction and shift drift and RF together.');

% Select the period boundaries without storing any intermediate prefixes
edge_prefix=period_propagators(spin_system,parameters,H,zero,zero,[0 numel(H)]);
result=test_true(result,'period boundaries only',...
                 isequal(edge_prefix,prefix([1 end])),...
                 'Unrequested intermediate products need not be retained.');

% Restore the positive rotor rate and remove the RF
parameters.rate=-parameters.rate;
parameters.tick_rf={};

% Check both a bin-centred tone and an off-bin tone in the same finite window
for freq=[500 537]

    % Use a signed one-spin frequency with a complex receiver
    H={2*pi*freq*Z};

    % Sample once per period over the finite observation window
    parameters.start_tick=1;
    parameters.dwell=1/parameters.rate;
    parameters.npoints=25;

    % Acquire the tone and resolve its spectral lines
    fid=periodic_acquire(spin_system,parameters,H,zero,zero);
    lines=periodic_lines(spin_system,parameters,H,zero,zero);

    % Exponential weighting on the acquisition grid
    time=(0:parameters.npoints-1)*parameters.dwell;
    bell=exp(-time/time(end));

    % Reconstruct the signed tone at the sampling times
    signal=lines(:,2).'*exp(-2i*pi*real(lines(:,1))*time);

    % Compare the two finite-window Fourier spectra
    result=test_close(result,sprintf('finite spectrum at %g Hz',freq),...
                      fft(signal.*bell),fft(fid.*bell),1e-11,0,...
                      'Line synthesis and sampling use the same finite observation window.');

end

% Unitary basis change for the degenerate subspace
basis_rot=[1 1i;1i 1]/sqrt(2);

% State and receiver for the identity period
rho=parameters.rho0;
coil=parameters.coil;

% Resolve the lines of the identity period
[freq,amp,band]=period_lines({eye(2),eye(2)},parameters.rate,rho,coil);

% Degenerate identity periods must sum all coincident amplitudes before output
result=test_close(result,'degenerate line',[freq amp band],...
                  [0 trace(coil'*rho) 0],1e-13,0,...
                  'All zero-frequency transitions contribute to the one physical line.');

% Resolve the amplitudes in the rotated basis
[~,rotated]=period_lines({eye(2),eye(2)},parameters.rate,...
                         basis_rot'*rho*basis_rot,basis_rot'*coil*basis_rot);

% Check basis invariance of the coincident amplitude
result=test_close(result,'degenerate basis invariance',rotated,amp,1e-13,0,...
                  'A unitary change of basis in the degenerate subspace changes no amplitude.');

end


