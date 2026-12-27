% Saturation-recovery pulse sequence with analytical saturation
% (equal populations within each substance). Syntax:
%
%             fids=sat_rec(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.sweep              spectrum sweep width, Hz
%
%    parameters.npoints            number of points in the FID
%
%    parameters.spins              nuclei on which the sequence runs,
%                                  specified as {'1H'}, {'13C'}, etc.
%
%    parameters.max_delay          longest relaxation delay
%
%    parameters.n_delays           number of relaxation delays to run
%
%    H     - Hamiltonian matrix, received from context function
%
%    R     - relaxation superoperator, received from context function
%
%    K     - kinetics superoperator, received from context function
%
% Outputs:
%
%    fids  - free induction decays for each delay starting from zero,
%            a matrix with individual FIDs in columns
%
% Note: the relaxation superoperator must be thermalised.
%
% Zak El-Machachi
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=sat_rec.m>

function fids=sat_rec(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose Liouvillian
L=H+1i*R+1i*K;

% Get the initial condition
rho0=unit_state(spin_system);

% Convert geometric Zeeman identities to concentration-weighted densities
if strcmp(spin_system.bas.formalism,'zeeman-liouv')
    for n=1:spin_system.bas.nsubst
        idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
        d=prod(spin_system.comp.mults(spin_system.chem.parts{n}));
        rho0(idx)=rho0(idx)/sqrt(d);
    end
end

% Get the detection state
coil=coil_state(spin_system,'L+',parameters.spins{1});

% Get the pulse operator
Lp=operator(spin_system,'L+',parameters.spins{1}); Ly=(Lp-Lp')/2i;

% Run relaxation periods
rho_stack=evolution(spin_system,L,[],rho0,...
                    parameters.max_delay/parameters.n_delays,...
                    parameters.n_delays,'trajectory');

% Run a 90-degree pulse
rho_stack=step(spin_system,Ly,rho_stack,pi/2);

% Run the detection period 
fids=evolution(spin_system,L,coil,rho_stack,1/parameters.sweep,...
               parameters.npoints-1,'observable');
           
end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if ~isfield(parameters,'sweep')
    error('sweep width should be specified in parameters.sweep variable.');
end
if (~isnumeric(parameters.sweep))||(numel(parameters.sweep)~=1)||...
   (~isreal(parameters.sweep))||(parameters.sweep<=0)
    error('parameters.sweep should be a positive real number.');
end
if ~isfield(parameters,'npoints')
    error('number of points should be specified in parameters.npoints variable.');
end
if (~isnumeric(parameters.npoints))||(numel(parameters.npoints)~=1)||...
   (~isreal(parameters.npoints))||(parameters.npoints<1)||...
   (mod(parameters.npoints,1)~=0)
    error('parameters.npoints should be a positive integer.');
end
if ~isfield(parameters,'spins')
    error('working spins must be specified in parameters.spins variable.');
end
if (~iscell(parameters.spins))||(numel(parameters.spins)~=1)||...
   (~ischar(parameters.spins{1}))
    error('parameters.spins must be a one-element cell array of character strings.');
end
if ~ismember(parameters.spins{1},spin_system.comp.isotopes)
    error('parameters.spins contains an isotope that is not present in the system.');
end
if ~isfield(parameters,'max_delay')
    error('longest relaxation delay must be specified in parameters.max_delay variable.');
end
if (~isnumeric(parameters.max_delay))||(~isreal(parameters.max_delay))||...
   (~isscalar(parameters.max_delay))||(parameters.max_delay<=0)
    error('parameters.max_delay should be a positive real number.');
end
if ~isfield(parameters,'n_delays')
    error('number of relaxation delays must be specified in parameters.n_delays variable.');
end
if (~isnumeric(parameters.n_delays))||(~isreal(parameters.n_delays))||...
   (~isscalar(parameters.n_delays))||(mod(parameters.n_delays,1)~=0)||...
   (parameters.n_delays<1)
    error('parameters.n_delays should be a positive integer.');
end
if strcmp(spin_system.rlx.equilibrium,'zero')
    error('inter.equilibrium cannot be ''zero'' in this experiment.');
end
end

% We are all capable of believing things which we know to be untrue,
% and then, when we are finally proved wrong, impudently twisting the
% facts so as to show that we were right. Intellectually, it is possi-
% ble to carry on this process for an indefinite time: the only check
% on it is that sooner or later a false belief bumps up against solid
% reality, usually on a battlefield.
%
% George Orwell

