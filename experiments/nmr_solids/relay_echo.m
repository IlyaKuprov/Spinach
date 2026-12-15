% Repeated double-quantum-selected recoupling in the singlerot context.
% Compiles one rotor-synchronised block, applies the requested number
% of blocks on both sides of a total order +/-2 filter, and detects
% the resulting state. Zero blocks return the initial receiver overlap. Syntax:
%
%          signal=relay_echo(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system        - Spinach spin system structure
%
%    parameters.spins   - single RF channel, a one-element cell
%                         array containing an isotope label
%
%    parameters.phases  - column of chronological pulse phases (rad)
%
%    parameters.widths  - row of two alternating widths when sr26 is
%                         true, or one width per phase otherwise (s)
%
%    parameters.rf      - positive RF amplitude (rad/s)
%
%    parameters.sr26    - logical selecting the SR26 two-width compiler
%
%    parameters.counts  - row of successive counts starting at zero
%
%    parameters.rate    - finite non-zero rotor frequency (Hz), from singlerot
%
%    parameters.spc_dim - rotor-space dimension from singlerot
%
%    parameters.rho0    - preparation column, lifted by singlerot
%
%    parameters.coil    - receiver column, lifted by singlerot
%
%    H,R,K              - Hamiltonian, relaxation, and kinetics matrix
%                         generators from singlerot
%
% Outputs:
%
%    signal             - complex row of echoes in count order
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=relay_echo.m>

function signal=relay_echo(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H);

% Initialise the preparation and receiver
rho=parameters.rho0;
coil=parameters.coil;

% Set the unfiltered zero-count sample and skip unused propagation
signal=zeros(size(parameters.counts));
signal(1)=coil'*rho;
if isscalar(signal), return; end

% Form the MAS drift
L=H+1i*R+1i*K;

% Spatially replicated RF controls
space_id=speye(parameters.spc_dim);
Sx=kron(space_id,operator(spin_system,'Lx',parameters.spins{1}));
Sy=kron(space_id,operator(spin_system,'Ly',parameters.spins{1}));

% Start the block propagator at the identity
P=speye(size(L));

% Compile the rotor-synchronised pulse block in chronological order
if parameters.sr26

    % Reuse the distinct phase-duration segments of SR26
    [blocks,order]=rseq_compiler(spin_system,L,Sx,Sy,parameters.phases,...
                                 parameters.rf,parameters.widths,'90270_pulse');

    % Each new segment acts last
    for n=1:numel(order)
        P=blocks{order(n)}*P;
    end

else

    % Fold each finite pulse directly into the product
    for n=1:numel(parameters.phases)
        phase=parameters.phases(n);
        drive=parameters.rf*(cos(phase)*Sx+sin(phase)*Sy);
        P=propagator(spin_system,L+drive,parameters.widths(n))*P;
    end

end

% Advance the two arms and retain only total double-quantum coherence
for n=2:numel(signal)

    % Propagate the preparation forward and the receiver by the adjoint
    rho=P*rho;
    coil=P'*coil;

    % Detect the echo with double-quantum selection between the two arms
    signal(n)=coil'*coherence(spin_system,rho,{{'all',[-2 2]}});

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('spin_system.bas.formalism must be sphten-liouv or zeeman-liouv.');
end
if ~isnumeric(H)
    error('the generator H must be numeric, not a polyadic.');
end
if numel(parameters.spins)~=1
    error('parameters.spins must specify exactly one RF channel.');
end
if (~isfield(parameters,'rho0'))||(~isfield(parameters,'coil'))
    error('parameters.rho0 and parameters.coil are both required.');
end
if (~iscolumn(parameters.rho0))||...
   (~isequal(size(parameters.coil),size(parameters.rho0)))||...
   (numel(parameters.rho0)~=size(H,1))
    error('parameters.rho0 and parameters.coil must be columns matching H.');
end
if (~isnumeric(parameters.phases))||(~iscolumn(parameters.phases))||...
   isempty(parameters.phases)||(~isreal(parameters.phases))||...
   any(~isfinite(parameters.phases))
    error('parameters.phases must be a non-empty, real, finite column.');
end
if (~isnumeric(parameters.widths))||(~isrow(parameters.widths))||...
   (~isreal(parameters.widths))||...
   any(~isfinite(parameters.widths)|parameters.widths<=0)
    error('parameters.widths must be a row of finite positive real numbers.');
end
if (~isnumeric(parameters.rf))||(~isscalar(parameters.rf))||...
   (~isreal(parameters.rf))||(~isfinite(parameters.rf))||(parameters.rf<=0)
    error('parameters.rf must be a finite positive real scalar.');
end
if (~islogical(parameters.sr26))||(~isscalar(parameters.sr26))
    error('parameters.sr26 must be a logical scalar.');
end
if isempty(parameters.counts)||...
   (~isequal(parameters.counts,0:numel(parameters.counts)-1))
    error('parameters.counts must be a row of successive integers from zero.');
end
if (~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
   (~isscalar(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate==0)
    error('parameters.rate must be a finite non-zero real scalar.');
end
if parameters.sr26
    if (numel(parameters.widths)~=2)||(mod(numel(parameters.phases),2)~=0)
        error(['parameters.sr26 needs paired parameters.phases and '...
               'two alternating parameters.widths.']);
    end
    duration=sum(parameters.widths)*numel(parameters.phases)/2;
else
    if numel(parameters.widths)~=numel(parameters.phases)
        error('parameters.widths must match parameters.phases in length.');
    end
    duration=sum(parameters.widths);
end
rotations=duration*abs(parameters.rate);
if ~isfinite(rotations)||...
   abs(rotations-round(rotations))>eps(rotations)*numel(parameters.phases)
    error('The repeated block duration must be an integer number of rotor periods.');
end
end

