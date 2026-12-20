% Amplitude-mode homonuclear TOCSY pulse sequence from:
%
%          https://doi.org/10.1016/0022-2364(83)90226-3
%          https://doi.org/10.1021/ja00295a052
%          https://doi.org/10.1016/0022-2364(85)90018-6
%
% Syntax:
%
%             fid=tocsy(spin_system,parameters,H,R,K)
%
% Parameters:
%
%      parameters.sweep   -  sweep widths, Hz
%
%      parameters.npoints -  number of points for both 
%                            dimensions
%
%      parameters.spins   -  nuclei on which the sequence runs,
%                            specified as {'1H'}, {'13C'}, etc.
%
%      parameters.tmix    -  mixing time, seconds
%
%      parameters.lamp    -  spin-lock power, Hz
%
%      parameters.rho0    -  initial state
%
%      H - Hamiltonian matrix, received from context function
%
%      R - relaxation superoperator, received from context function
%
%      K - kinetics superoperator, received from context function
%
% Outputs:
%
%      fid.cos, fid.sin   -  raw FIDs after x and y spin locks,
%                            respectively (F2 rows, F1 columns)
%
% Note: choose receiver quadratures for the lock angle
%       theta=2*pi*parameters.lamp*parameters.tmix. For an
%       isolated resonant spin starting from Lz without decay
%       or exchange, L+ signals are proportional to 1i*cos(theta)
%       and 1i, not a fixed pair of States quadratures.
%
% Note: this is an ideal continuous-spin-lock TOCSY, not an
%       explicit MLEV, DIPSI, WALTZ, or clean-TOCSY composite
%       pulse-train simulation.
%
% Note: the mixing time evolution runs under the full Liouvillian
%       L=H+1i*R+1i*K, meaning that relaxation and kinetics are
%       active during the spin lock.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=tocsy.m>

function fid=tocsy(spin_system,parameters,H,R,K)

% Consistency check
grumble(spin_system,parameters,H,R,K);

% Compose Liouvillian
L=H+1i*R+1i*K;

% Coherent evolution timestep
timestep=1./parameters.sweep;

% Detection state
coil=coil_state(spin_system,'L+',parameters.spins{1});

% Pulse operators
Lx=operator(spin_system,'Lx',parameters.spins{1});
Ly=operator(spin_system,'Ly',parameters.spins{1});

% First pulse
rho=step(spin_system,Lx,parameters.rho0,pi/2);

% F1 evolution
rho_stack=evolution(spin_system,L,[],rho,timestep(1),parameters.npoints(1)-1,'trajectory');

% Mixing time under spin-lock and the full Liouvillian
rho_stack_cos=evolution(spin_system,L+2*pi*parameters.lamp*Lx,[],rho_stack,parameters.tmix,1,'final');
rho_stack_sin=evolution(spin_system,L+2*pi*parameters.lamp*Ly,[],rho_stack,parameters.tmix,1,'final');

% F2 evolution
fid.cos=evolution(spin_system,L,coil,rho_stack_cos,timestep(2),parameters.npoints(2)-1,'observable');
fid.sin=evolution(spin_system,L,coil,rho_stack_sin,timestep(2),parameters.npoints(2)-1,'observable');

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('this function is only available for sphten-liouv and zeeman-liouv formalisms.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||(~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if ~isfield(parameters,'sweep')
    error('sweep width should be specified in parameters.sweep variable.');
elseif numel(parameters.sweep)~=2
    error('parameters.sweep array should have exactly two elements.');
elseif (~isnumeric(parameters.sweep))||(~isreal(parameters.sweep))||...
       any(~isfinite(parameters.sweep))||any(parameters.sweep<=0)
    error('parameters.sweep must contain two positive real numbers.');
end
if ~isfield(parameters,'spins')
    error('working spins should be specified in parameters.spins variable.');
elseif numel(parameters.spins)~=1
    error('parameters.spins cell array should have exactly one element.');
elseif (~iscell(parameters.spins))||(~ischar(parameters.spins{1}))
    error('parameters.spins must be a single-element cell array of character strings.');
elseif ~ismember(parameters.spins{1},spin_system.comp.isotopes)
    error('parameters.spins refers to an isotope that is not present in the system.');
end
if ~isfield(parameters,'npoints')
    error('number of points should be specified in parameters.npoints variable.');
elseif numel(parameters.npoints)~=2
    error('parameters.npoints array should have exactly two elements.');
elseif (~isnumeric(parameters.npoints))||(~isreal(parameters.npoints))||...
       any(parameters.npoints<1)||any(mod(parameters.npoints,1)~=0)
    error('parameters.npoints must contain two positive integers.');
end
if ~isfield(parameters,'tmix')
    error('mixing time should be specified in parameters.tmix variable.');
elseif numel(parameters.tmix)~=1
    error('parameters.tmix array should have exactly one element.');
elseif (~isnumeric(parameters.tmix))||(~isreal(parameters.tmix))||...
       (~isfinite(parameters.tmix))||(parameters.tmix<0)
    error('parameters.tmix must be a non-negative real scalar.');
end
if ~isfield(parameters,'lamp')
    error('spin-lock power should be specified in parameters.lamp variable.');
elseif numel(parameters.lamp)~=1
    error('parameters.lamp array should have exactly one element.');
elseif (~isnumeric(parameters.lamp))||(~isreal(parameters.lamp))||...
       (~isfinite(parameters.lamp))||(parameters.lamp<=0)
    error('parameters.lamp must be a positive real scalar.');
end
if ~isfield(parameters,'rho0')
    error('initial state should be specified in parameters.rho0 variable.');
elseif ~isnumeric(parameters.rho0)
    error('parameters.rho0 must be a numeric array.');
elseif size(parameters.rho0,1)~=size(H,1)
    error('parameters.rho0 dimension must match the Liouville space dimension.');
end
end

% There is a theory which states that if ever anyone discovers exactly what
% the Universe is for and why it is here, it will instantly disappear and
% be replaced by something even more bizarre and inexplicable. There is
% another theory mentioned, which states that this has already happened.
%
% Douglas Adams, "Hitchhiker's Guide to the Galaxy"

