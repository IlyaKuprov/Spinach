% Longitudinal readout after continuous-wave saturation. Call from
% liquid() with high-field NMR assumptions. The offset sweep is in
% the rotating frame of the irradiated channel; the drift must be
% invariant under rotations about its z axis. Syntax:
%
%           signal=sat_transfer(spin_system,parameters,H,R,K)
%
% Parameters:
%
%   parameters.spins       - one irradiation channel, e.g. {'15N'}
%
%   parameters.sat_frq     - vector of additional transmitter offsets,
%                            Hz, with the sign convention of frqoffset()
%
%   parameters.irr_powers  - vector of RF nutation frequencies, Hz
%
%   parameters.pulse_dur   - saturation time, seconds
%
%   parameters.rho0        - initial Liouville-space column vector
%
%   parameters.coil        - longitudinal detection column vector
%
%   H, R, K                - Hamiltonian, relaxation, and chemical
%                            kinetics superoperators from liquid()
%
% Outputs:
%
%   signal - unnormalised detection overlap after irradiation, one row
%            per offset and one column per RF amplitude. Zero RF gives
%            a duration-matched control; zero duration gives the initial
%            signal. The experimental reference determines which to use.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=sat_transfer.m>

function signal=sat_transfer(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Rotating-frame drift and irradiation operators
L=H+1i*R+1i*K;
Lx=operator(spin_system,'Lx',parameters.spins{1});
Lz=operator(spin_system,'Lz',parameters.spins{1});

% Use direct exponentiation only at the kernel's small-matrix scale
small=size(L,1)<min(spin_system.tols.small_matrix,spin_system.tols.krylov_tol);

% Independent irradiations start from the same preparation
signal=zeros(numel(parameters.sat_frq),numel(parameters.irr_powers));
for k=1:numel(parameters.sat_frq)

    % Move the transmitter to the selected offset
    drift=L+2*pi*parameters.sat_frq(k)*Lz;
    for n=1:numel(parameters.irr_powers)

        % Apply the rectangular pulse and read the longitudinal order
        pulse=drift+2*pi*parameters.irr_powers(n)*Lx;
        if small
            rho=propagator(spin_system,pulse,parameters.pulse_dur)*parameters.rho0;
        else
            rho=evolution(spin_system,pulse,[],parameters.rho0,...
                          parameters.pulse_dur,1,'final',parameters.coil);
        end
        signal(k,n)=parameters.coil'*rho;

    end

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('sat_transfer requires a Liouville-space basis.');
end
dim=spin_system.bas.offsets(end);
if ~isnumeric(H)||~isnumeric(R)||~isnumeric(K)||...
   ~isequal(size(H),size(R),size(K),[dim dim])
    error('H, R, and K must be matrices in the spin basis.');
end
if ~iscell(parameters.spins)||~isscalar(parameters.spins)||...
   ~ischar(parameters.spins{1})||~ismember(parameters.spins{1},spin_system.comp.isotopes)
    error('parameters.spins must specify one irradiation channel.');
end
if ~isnumeric(parameters.sat_frq)||~isvector(parameters.sat_frq)||...
   isempty(parameters.sat_frq)||~isreal(parameters.sat_frq)||any(~isfinite(parameters.sat_frq))
    error('parameters.sat_frq must be a non-empty vector of finite offsets in Hz.');
end
if ~isnumeric(parameters.irr_powers)||~isvector(parameters.irr_powers)||...
   isempty(parameters.irr_powers)||~isreal(parameters.irr_powers)||...
   any(~isfinite(parameters.irr_powers))||any(parameters.irr_powers<0)
    error('parameters.irr_powers must be a non-empty vector of finite non-negative RF amplitudes in Hz.');
end
if ~isnumeric(parameters.pulse_dur)||~isscalar(parameters.pulse_dur)||...
   ~isreal(parameters.pulse_dur)||~isfinite(parameters.pulse_dur)||parameters.pulse_dur<0
    error('parameters.pulse_dur must be a finite non-negative duration in seconds.');
end
if ~isnumeric(parameters.rho0)||~isnumeric(parameters.coil)||...
   ~isequal(size(parameters.rho0),size(parameters.coil),[dim 1])
    error('parameters.rho0 and parameters.coil must be column vectors in the spin basis.');
end
end

