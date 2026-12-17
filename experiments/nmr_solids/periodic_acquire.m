% Samples coherent periodic MAS evolution at integer rotor ticks.
% Use as a zeeman-hilb singlerot callback. Hamiltonians and optional
% RF contributions are piecewise constant and are applied in
% chronological order starting at the supplied rotor phase. A start
% tick rotates both lists together; it does not rotate the state or
% the receiver. Syntax:
%
%           fid=periodic_acquire(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system           - Spinach data structure in zeeman-hilb formalism
%
%    parameters.rate       - non-zero signed rotor rate in Hz
%
%    parameters.tick_rf    - empty cell array or cell vector with one
%                            square Hermitian RF matrix per chronological
%                            tick, in rad/s
%
%    parameters.start_tick - one-based index of the first tick
%
%    parameters.dwell      - acquisition dwell in seconds, an integer
%                            multiple of the rotor tick within six unit
%                            roundoffs (five operations to form and
%                            recover a synchronous dwell)
%
%    parameters.npoints    - number of acquired samples, a positive integer
%
%    parameters.rho0       - numeric initial Hilbert-space density matrix,
%                            the same size as each Hamiltonian in H
%
%    parameters.coil       - numeric Hilbert-space detection matrix,
%                            the same size as parameters.rho0
%
%    H                     - cell vector of equally sized square
%                            Hamiltonians in rad/s, in Fourier grid
%                            order from singlerot
%
%    R,K                   - zero relaxation and kinetics matrices
%
% Outputs:
%
%    fid                   - complex row of parameters.npoints samples,
%                            starting at time zero
%
% Note: the generator at each Fourier node is held for one tick,
%       starting at that node, with decreasing phase for positive
%       rates. This is a left-endpoint rule; refine the rotor grid
%       for continuous MAS.
%
% Note: the tick exponential uses the Hermitian part of each generator
%       after checking the drift against the Liouvillian tolerance.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=periodic_acquire.m>

function fid=periodic_acquire(spin_system,parameters,H,R,K)

% Check consistency
grumble(parameters,H);

% Recover a synchronous dwell before building the period
count=numel(H);
dwell_ratio=parameters.dwell*abs(parameters.rate)*count;
dwell_ticks=round(dwell_ratio);

% Reject an asynchronous sampling grid
if (~isfinite(dwell_ratio))||(dwell_ticks<1)||...
   (abs(dwell_ratio-dwell_ticks)>(3*eps)*dwell_ticks)
    error('parameters.dwell must be a positive integer number of rotor ticks.');
end

% Locate the within-period prefixes on the acquisition grid
sample_ticks=(0:parameters.npoints-1)*dwell_ticks;
[residuals,~,prefix_idx]=unique(mod(sample_ticks,count));

% Build the shared chronological prefixes
prefix=period_propagators(spin_system,parameters,H,R,K,[residuals count]);

% Decompose the unitary period in an orthonormal basis
[V,T]=schur(prefix{end},'complex');
phase=angle(diag(T));

% Initial state in the Schur basis
rho=V'*parameters.rho0*V;

% Preallocate the complex FID
fid=complex(zeros(1,parameters.npoints));

% Sample the complex FID
for n=1:numel(fid)

    % Count the complete rotor periods before this sample
    periods=floor(sample_ticks(n)/count);

    % Combine the integer period power with the residual prefix
    U=prefix{prefix_idx(n)}*V;
    phase_factor=exp(1i*periods*phase);
    evolved=U*(rho.*(phase_factor*phase_factor'))*U';

    % Hilbert-Schmidt receiver projection
    fid(n)=dot(parameters.coil(:),evolved(:));

end

end

% Consistency enforcement
function grumble(parameters,H)
if (~iscell(H))||(~isvector(H))||isempty(H)
    error(['H must be a non-empty cell vector of Hamiltonians '...
           'spanning one rotor period.']);
end
if (~isnumeric(parameters.rho0))||(~ismatrix(parameters.rho0))||...
   (~isnumeric(parameters.coil))||(~ismatrix(parameters.coil))||...
   (~isequal(size(parameters.rho0),size(parameters.coil),size(H{1})))
    error(['parameters.rho0 and parameters.coil must be numeric matrices '...
           'the same size as the Hamiltonians.']);
end
if (~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
   (~isscalar(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate==0)
    error('parameters.rate must be a real, finite, non-zero scalar.');
end
if (~isnumeric(parameters.dwell))||(~isreal(parameters.dwell))||...
   (~isscalar(parameters.dwell))||(~isfinite(parameters.dwell))||...
   (parameters.dwell<=0)
    error('parameters.dwell must be a real, finite, positive scalar.');
end
if (~isnumeric(parameters.npoints))||(~isreal(parameters.npoints))||...
   (~isscalar(parameters.npoints))||(~isfinite(parameters.npoints))||...
   (parameters.npoints<1)||(parameters.npoints~=fix(parameters.npoints))
    error('parameters.npoints must be a positive integer.');
end
end

