% Stimulated-echo ESEEM with hard or rectangular electron pulses.
% The initial state is already transverse: the sequence is an outer
% delay, a 90-degree pulse, coherence selection, a variable storage
% delay, a second 90-degree pulse, and the same outer delay. Syntax:
%
%            fid=eseem_3p(spin_system,parameters,H,R,K)
%
% Parameters:
%
%     spin_system               - Spinach structure returned by basis()
%
%     parameters.rho0           - prepared transverse state, column vector
%
%     parameters.coil           - detection state, column vector
%
%     parameters.pulse_op       - unit-amplitude electron RF commutator
%
%     parameters.pulse_duration - rectangular pulse duration, seconds;
%                                 zero selects instantaneous pulses
%
%     parameters.tau            - fixed outer delay, seconds
%
%     parameters.timestep       - storage delay increment, seconds
%
%     parameters.npoints        - number of storage delays, including zero
%
%     H, R, K                   - Hamiltonian, relaxation, and kinetics
%                                 matrices from a static context (powder
%                                 or crystal), in a complete
%                                 single-substance Liouville basis
%                                 (sphten-liouv or zeeman-liouv)
%
% Outputs:
%
%     fid - raw complex echo amplitudes as a column vector, using
%           the receiver phase supplied in parameters.coil
%
% Note: selection retains total electron order zero with total nuclear
%       orders -1, 0, or +1. H, R, and K act during the free delays and
%       during finite pulses, but not during instantaneous pulses.
%       Supply the electron offset in Hz through the context.
%
% Talos <talos@spindynamics.org>
%
% <https://spindynamics.org/wiki/index.php?title=eseem_3p.m>

function fid=eseem_3p(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters);

% Build the free evolution generator
L=H+1i*R+1i*K;

% Build the integrated pulse generator
P=parameters.pulse_duration*L+(pi/2)*parameters.pulse_op;

% Evolve through the first outer delay
rho=step(spin_system,L,parameters.rho0,parameters.tau);

% Apply the pulse preceding the storage interval
rho=step(spin_system,P,rho,1);

% Select the stored coherence pathway
rho=coherence(spin_system,rho,{{'electrons',0},{'nuclei',[-1 0 1]}});

% Pull the detector back through the last delay
coil=step(spin_system,-L',parameters.coil,parameters.tau);

% Pull the detector back through the second pulse
coil=step(spin_system,-P',coil,1);

% Detect the echo as a function of storage delay
fid=evolution(spin_system,L,coil,rho,parameters.timestep,...
              parameters.npoints-1,'observable');

end

% Consistency enforcement
function grumble(spin_system,parameters)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})||...
   (spin_system.bas.nsubst~=1)||...
   (spin_system.bas.offsets(end)~=prod(spin_system.comp.mults)^2)
    error('a complete single-substance Liouville basis is required.');
end
dim=spin_system.bas.offsets(end);
if (~isnumeric(parameters.rho0))||...
   (~isequal(size(parameters.rho0),[dim 1]))||...
   (~allfinite(parameters.rho0))
    error('parameters.rho0 must be a finite basis-sized column vector.');
end
if (~isnumeric(parameters.coil))||...
   (~isequal(size(parameters.coil),[dim 1]))||...
   (~allfinite(parameters.coil))
    error('parameters.coil must be a finite basis-sized column vector.');
end
if (~isnumeric(parameters.pulse_op))||...
   (~isequal(size(parameters.pulse_op),[dim dim]))||...
   (~allfinite(parameters.pulse_op))
    error('parameters.pulse_op must be a finite basis-sized square matrix.');
end
if (~isnumeric(parameters.pulse_duration))||...
   (~isreal(parameters.pulse_duration))||...
   (~isscalar(parameters.pulse_duration))||...
   (~isfinite(parameters.pulse_duration))||(parameters.pulse_duration<0)
    error('parameters.pulse_duration must be a finite non-negative scalar.');
end
if (~isnumeric(parameters.tau))||(~isreal(parameters.tau))||...
   (~isscalar(parameters.tau))||(~isfinite(parameters.tau))||...
   (parameters.tau<0)
    error('parameters.tau must be a finite non-negative real scalar.');
end
if (~isnumeric(parameters.timestep))||(~isreal(parameters.timestep))||...
   (~isscalar(parameters.timestep))||(~isfinite(parameters.timestep))||...
   (parameters.timestep<=0)
    error('parameters.timestep must be a finite positive real scalar.');
end
if (~isnumeric(parameters.npoints))||(~isreal(parameters.npoints))||...
   (~isscalar(parameters.npoints))||(~isfinite(parameters.npoints))||...
   (parameters.npoints~=round(parameters.npoints))||(parameters.npoints<=0)
    error('parameters.npoints must be a positive integer.');
end
end

