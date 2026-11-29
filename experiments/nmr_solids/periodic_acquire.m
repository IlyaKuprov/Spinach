% Samples coherent periodic MAS evolution at integer rotor ticks.
% Use as a zeeman-hilb singlerot callback. Hamiltonians and optional
% RF contributions are piecewise constant, in chronological order
% starting at the supplied rotor phase. A start tick rotates both
% lists together; it does not rotate the state or the receiver.
%
% Syntax:
%
%           fid=periodic_acquire(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.rate       - non-zero signed rotor rate in Hz
%    parameters.tick_rf    - empty cell or one square RF matrix per
%                            chronological tick, in rad/s
%    parameters.start_tick - one-based index of the first tick
%    parameters.dwell      - acquisition dwell in seconds, an
%                            integer multiple of the rotor tick
%                            within six unit roundoffs (five operations
%                            to form and recover a synchronous dwell)
%    parameters.npoints    - positive number of acquired samples
%    parameters.rho0       - initial Hilbert-space density matrix
%    parameters.coil       - Hilbert-space detection matrix
%    H                     - cell vector of Hamiltonians in rad/s
%                            in Fourier grid order from singlerot
%    R,K                   - zero relaxation and kinetics matrices
%
% Outputs:
%
%    fid                   - complex row, starting at time zero
%
% The generator at each Fourier node is held for one tick, starting
% at that node, with decreasing phase for positive rates. This is
% a left-endpoint rule; refine the rotor grid for continuous MAS.
% The tick exponential uses the Hermitian part of each generator
% after checking the drift against the Liouvillian tolerance.
%
% talos@spindynamics.org

function fid=periodic_acquire(spin_system,parameters,H,R,K)

% Check consistency
grumble(parameters,H);

% Recover a synchronous dwell before building the period
count=numel(H);
ticks=parameters.dwell*abs(parameters.rate)*count;
dwell_ticks=round(ticks);
if ~isfinite(ticks)||dwell_ticks<1||abs(ticks-dwell_ticks)>(3*eps)*dwell_ticks

    % Reject an asynchronous sampling grid
    error('Acquisition dwell must be a positive integer number of rotor ticks.');

end

% Build the shared chronological prefixes
[prefix,~]=period_propagators(spin_system,parameters,H,R,K);

% Decompose the unitary period in an orthonormal basis
[V,T]=schur(prefix{end},'complex');
phase=angle(diag(T));
rho=V'*parameters.rho0*V;
fid=complex(zeros(1,parameters.npoints));

% Sample the complex FID
for n=1:numel(fid)

    % Combine the integer period power with the residual prefix
    ticks=(n-1)*dwell_ticks;
    periods=floor(ticks/count);
    U=prefix{mod(ticks,count)+1}*V;
    phase_factor=exp(1i*periods*phase);
    evolved=U*(rho.*(phase_factor*phase_factor'))*U';

    % Hilbert-Schmidt receiver projection
    fid(n)=dot(parameters.coil(:),evolved(:));

end

end

% Consistency enforcement
function grumble(parameters,H)
if iscell(H)&&~isempty(H)&&...
   ~isequal(size(parameters.rho0),size(parameters.coil),size(H{1}))
    error('Initial state and receiver must match the Hamiltonian dimensions.');
end
validateattributes(parameters.dwell,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(parameters.npoints,{'numeric'},{'scalar','integer','positive'});
end


