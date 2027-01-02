% Phase-sensitive homonuclear NOESY pulse sequence from:
%
%           https://doi.org/10.1063/1.438208
%           https://doi.org/10.1016/0006-291X(80)90695-6
%           https://doi.org/10.1016/0022-2364(82)90279-7
%
% Syntax:
%
%             fid=noesy(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.sweep     - sweep widths, Hz
%
%    parameters.npoints   - number of points for both dimensions
%
%    parameters.spins     - nuclei on which the sequence runs,
%                           specified as {'1H'}, {'13C'}, etc.
%
%    parameters.tmix      - mixing time, seconds
%
%    parameters.decouple  - spins to be decoupled, specified either
%                           by name, e.g. {'13C','1H'}, or by a list
%                           of numbers, e.g. [1 2]
%
%    parameters.rho0      - numeric initial state with as many rows
%                           as H, required on direct calls
%
%    parameters.needs     - set to {'rho_eq'} when calling liquid()
%                           to have it supply the equilibrium state
%
%    parameters.oldschool - logical scalar, default false: retain
%                           only longitudinal states, including
%                           multispin order, then mix under iR+iK;
%                           true skips the filter and mixes under
%                           H+iR+iK
%
%    H - Hamiltonian matrix, received from context function
%
%    R - relaxation superoperator, received from context function
%
%    K - kinetics superoperator, received from context function
%
% Outputs:
%
%    fid.cos,fid.sin - two components of the FID for F1 hyper-
%                      complex processing
%
% Note: this function is used for extreme simulations (proteins
%       and nucleic acids) - its layout is optimised for minimum
%       memory footprint rather than CPU time.
%
% Note: both sphten-liouv and zeeman-liouv are supported, but
%       non-empty analytical decoupling requires sphten-liouv.
%
% ilya.kuprov@weizmann.ac.il
% ledwards@cbs.mpg.de
% hannah.hogben@chem.ox.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=noesy.m>

function fid=noesy(spin_system,parameters,H,R,K)

% Consistency check
grumble(spin_system,parameters,H,R,K);

% Default version includes homospoil
if ~isfield(parameters,'oldschool')
    parameters.oldschool=false();
end

% Coherent evolution timestep
timestep=1./parameters.sweep;

% Detection state
coil=coil_state(spin_system,'L+',parameters.spins{1});

% Pulse operators
Lx=operator(spin_system,'Lx',parameters.spins{1});
Ly=operator(spin_system,'Ly',parameters.spins{1});

% Decoupling
if isfield(parameters,'decouple')
    [H,parameters.rho0]=decouple(spin_system,H,parameters.rho0,...
                                               parameters.decouple);
    R=decouple(spin_system,R,[],parameters.decouple);
    K=decouple(spin_system,K,[],parameters.decouple);
end

% First pulse
rho=step(spin_system,Lx,parameters.rho0,pi/2);

% Phase cycle specification
Op2={Lx,Ly,Lx,Ly}; An2={+pi/2,+pi/2,-pi/2,-pi/2};
Op3={Ly,Ly,Ly,Ly}; An3={+pi/2,+pi/2,+pi/2,+pi/2};

% FID phase cycle
fids=cell(1,4);

% Phase cycle loop
for n=1:4

    % F1 evolution
    rho_stack=evolution(spin_system,H+1i*R+1i*K,[],rho,timestep(1),...
                        parameters.npoints(1)-1,'trajectory');

    % Second pulse
    rho_stack=step(spin_system,Op2{n},rho_stack,An2{n});

    % Gradient purification
    if parameters.oldschool

        % Mix under the full generator, retaining ZQ and other artefacts
        rho_stack=evolution(spin_system,H+1i*R+1i*K,[],...
                            rho_stack,parameters.tmix,1,'final');

    else

        % Retain longitudinal states, including multispin order
        rho_stack=homospoil(spin_system,rho_stack,'destroy');

        % Mixing time under relaxation and kinetics
        rho_stack=evolution(spin_system,1i*R+1i*K,[],...
                            rho_stack,parameters.tmix,1,'final');

    end

    % Third pulse
    rho_stack=step(spin_system,Op3{n},rho_stack,An3{n});
    
    % F2 evolution and detection
    fids{n}=evolution(spin_system,H+1i*R+1i*K,coil,rho_stack,...
                      timestep(2),parameters.npoints(2)-1,'observable');
                  
end

% Axial peak elimination
fid.cos=fids{1}-fids{3}; fid.sin=fids{2}-fids{4};

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('this function is only available for sphten-liouv and zeeman-liouv formalisms.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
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
if isfield(parameters,'decouple')&&(~iscell(parameters.decouple))&&...
   (~isnumeric(parameters.decouple))
    error('parameters.decouple must be a cell array or a numeric array.');
elseif isfield(parameters,'decouple')&&iscell(parameters.decouple)&&...
       any(~ismember(parameters.decouple,spin_system.comp.isotopes))
    error('parameters.decouple contains isotopes that are not present in the system.');
elseif isfield(parameters,'decouple')&&(~isempty(parameters.decouple))&&...
       ~ismember(spin_system.bas.formalism,{'sphten-liouv'})
    error('analytical decoupling is only available for sphten-liouv formalism.');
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
if ~isfield(parameters,'rho0')
    error('initial state should be specified in parameters.rho0 variable.');
elseif ~isnumeric(parameters.rho0)
    error('parameters.rho0 must be a numeric array.');
elseif size(parameters.rho0,1)~=size(H,1)
    error('parameters.rho0 dimension must match the Liouville space dimension.');
end
if isfield(parameters,'oldschool')&&((~islogical(parameters.oldschool))||...
   (~isscalar(parameters.oldschool)))
    error('parameters.oldschool must be a logical scalar.');
end
end

% According to a trade legend, Anil Kumar had to run the very first
% NOESY experiment on a Saturday -- his supervisors viewed it as a
% waste of valuable spectrometer time.

