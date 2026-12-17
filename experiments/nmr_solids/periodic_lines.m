% Resolves the per-crystal line spectrum of a coherent MAS period.
% Set sum_up=false in singlerot: line lists do not share a frequency
% axis. Inputs are as in periodic_acquire, without dwell or npoints.
% Syntax:
%
%        lines=periodic_lines(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system           - Spinach data structure in zeeman-hilb formalism
%
%    parameters.sum_up     - false, keeping the crystal outputs separate
%
%    parameters.rho0       - non-empty square initial density matrix
%
%    parameters.coil       - detection matrix the same size as rho0
%
%    parameters.rate       - non-zero signed rotor rate in Hz
%
%    parameters.tick_rf    - empty cell or one Hermitian RF matrix per
%                            chronological tick, in rad/s
%
%    parameters.start_tick - one-based index of the first chronological tick
%
%    H                     - cell vector of Hamiltonians in rad/s, in
%                            Fourier grid order from singlerot
%
%    R,K                   - zero relaxation and kinetics matrices
%
% Outputs:
%
%    lines                 - three columns: folded frequency (Hz), complex
%                            amplitude, and rotor-sideband index
%
% Note: the rate, RF, start tick, and generators follow the convention of
%       period_propagators.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=periodic_lines.m>

function lines=periodic_lines(spin_system,parameters,H,R,K)

% Check that orientations will remain separate
grumble(parameters);

% Build the period propagators without constructing a finite FID
prefix=period_propagators(spin_system,parameters,H,R,K,0:numel(H));

% Resolve the frequencies, amplitudes, and sideband indices of the spectrum
[freq,amp,band]=period_lines(prefix,abs(parameters.rate),...
                             parameters.rho0,parameters.coil);

% Assemble the line list for this crystal
lines=[freq amp band];

end

% Consistency enforcement
function grumble(parameters)
if (~isfield(parameters,'sum_up'))||(~isequal(parameters.sum_up,false))
    error('parameters.sum_up must be false for separate crystal line lists.');
end
end

