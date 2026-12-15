% Non-refocused INEPT pulse sequence. This returns the directly
% acquired coupled antiphase spectrum rather than a refocused,
% broadband-decoupled INEPT variant. Implemented as here:
%
%           https://doi.org/10.1021/ja00497a058
%
% Syntax:
% 
%           fid=inept(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.sweep           [F1] Sweep width in Hz
%
%    parameters.npoints         [F1] number of points
%
%    parameters.spins           {F1 F2} working nuclei,
%                               e.g. {'15N','1H'}
%
%    parameters.J               working scalar coupling 
%                               in Hz
%
%    H - Hamiltonian matrix, received from context function
%
%    R - relaxation superoperator, received from context function
%
%    K - kinetics superoperator, received from context function
%
% Outputs:
%
%    fid   - free induction decay
%
% Note: use dilute() to generate carbon isotopomers.
%
% Andrew Porter, Ilya Kuprov
%
% <https://spindynamics.org/wiki/index.php?title=inept.m>

function fid=inept(spin_system,parameters,H,R,K)

% Consistency check
grumble(spin_system,parameters,H,R,K);

% Compose Liouvillian
L=H+1i*R+1i*K;

% Get timing parameters
tau=abs(1/(4*parameters.J));
timestep=1/parameters.sweep;

% Isotropic thermal equilibrium
rho=equilibrium(spin_system);

% Detection state
coil=coil_state(spin_system,'L+',parameters.spins{1});

% Pulse operators
Cx=operator(spin_system,'Lx',parameters.spins{1});  
Cy=operator(spin_system,'Ly',parameters.spins{1}); 
Hx=operator(spin_system,'Lx',parameters.spins{2});
Hy=operator(spin_system,'Ly',parameters.spins{2});

% 90x pulse on the second isotope
rho=step(spin_system,Hx,rho,pi/2);

% tau evolution
rho=evolution(spin_system,L,[],rho,tau,1,'final');

% Two inversion pulses
rho=step(spin_system,Cy+Hy,rho,pi);

% Second tau evolution
rho=evolution(spin_system,L,[],rho,tau,1,'final');

% 90x pulse on the first isotope
rho=step(spin_system,Cx,rho,pi/2);

% Split phase 90y pulses on the second isotope
rho_pos=step(spin_system,Hy,rho,+pi/2);
rho_neg=step(spin_system,Hy,rho,-pi/2);

% Phase cycle
rho=(rho_pos-rho_neg)/2;

% Detection
fid=evolution(spin_system,L,coil,rho,timestep,...
              parameters.npoints-1,'observable');

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv'})
    error('this function is only available for sphten-liouv formalisms.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if ~isfield(parameters,'sweep')
    error('inept: sweep width should be specified in parameters.sweep variable.');
elseif numel(parameters.sweep)~=1
    error('inept: parameters.sweep array should have exactly one element.');
elseif (~isnumeric(parameters.sweep))||(~isreal(parameters.sweep))||...
       (~isfinite(parameters.sweep))||(parameters.sweep<=0)
    error('inept: parameters.sweep must be a positive real scalar.');
end
if ~isfield(parameters,'spins')
    error('inept: working spins should be specified in parameters.spins variable.');
elseif numel(parameters.spins)~=2
    error('inept: parameters.spins cell array should have exactly two elements.');
elseif (~iscell(parameters.spins))||(~ischar(parameters.spins{1}))||...
       (~ischar(parameters.spins{2}))
    error('inept: parameters.spins must be a two-element cell array of character strings.');
elseif strcmp(parameters.spins{1},parameters.spins{2})
    error('inept: parameters.spins must specify two different isotopes.');
elseif any(~ismember(parameters.spins,spin_system.comp.isotopes))
    error('inept: parameters.spins contains isotopes that are not present in the system.');
end
if ~isfield(parameters,'npoints')
    error('inept: number of points should be specified in parameters.npoints variable.');
elseif numel(parameters.npoints)~=1
    error('inept: parameters.npoints array should have exactly one element.');
elseif (~isnumeric(parameters.npoints))||(~isreal(parameters.npoints))||...
       (parameters.npoints<1)||(mod(parameters.npoints,1)~=0)
    error('inept: parameters.npoints must be a positive integer.');
end
if ~isfield(parameters,'J')
    error('inept: scalar coupling should be specified in parameters.J variable.');
elseif numel(parameters.J)~=1
    error('inept: parameters.J array should have exactly one element.');
elseif (~isnumeric(parameters.J))||(~isreal(parameters.J))||...
       (~isfinite(parameters.J))||(parameters.J==0)
    error('inept: parameters.J must be a non-zero real scalar.');
end
end

% Two dogs are walking along a street. They are passed by a third dog
% driving a lorry load of logs. One turns to the other and says "This
% guy started fetching a stick and built up the business from there."
%
% An American joke

