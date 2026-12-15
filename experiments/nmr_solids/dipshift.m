% Dipolar-shift (DIPSHIFT) echo for a heteronuclear pair under MAS,
% with one recoupling block in each arm. Use with the singlerot
% context in Liouville space. Syntax:
%
%             signal=dipshift(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system            - Spinach data structure in Liouville space
%
%    parameters.spc_dim     - rotor dimension supplied by singlerot
%
%    parameters.spins       - {recoupled, observed} isotope labels
%
%    parameters.rate        - signed rotor rate, Hz
%
%    parameters.time_shift  - non-empty row of pulse displacements,
%                             in seconds, in [0,half a rotor period]
%
%    parameters.xy_block    - logical scalar; true for X,Y blocks
%                             in both arms, false for a single X
%                             pulse in each arm
%
%    parameters.pulse_width - pi pulse width in seconds, in
%                             [0,half a rotor period] for X,Y
%                             blocks; must be zero for X-only
%
%    parameters.rho0        - initial state column, usually observed Lx
%                             before singlerot lifts it to rotor space
%
%    parameters.coil        - detection state column, usually observed L+
%                             before singlerot lifts it to rotor space
%
%    H,R,K                  - numeric Hamiltonian, relaxation, and
%                             kinetics matrices in rotor space,
%                             supplied by singlerot
%
% Outputs:
%
%    signal                 - complex echo row, one entry per
%                             time_shift value
%
% Note: the echo drives X on the recoupled channel and Y on the
%       observed channel simultaneously. A zero-width pulse retains
%       its pi flip angle and acts at the same centre as the
%       corresponding finite pulse. X-only and X,Y schedules have
%       different pulse centres.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=dipshift.m>

function signal=dipshift(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose the drift Liouvillian
L=H+1i*R+1i*K;

% Scale the drift for a pi step; ideal pulses need no drift matrix
width=parameters.pulse_width;
rf_drift=0;
if width>0, rf_drift=(width/pi)*L; end

% Lift the X and echo pulses into rotor space, including the drift once
rotor_id=speye(parameters.spc_dim);
rf_x=kron(rotor_id,operator(spin_system,'Lx',parameters.spins{1}))+rf_drift;
rf_echo=rf_x+kron(rotor_id,operator(spin_system,'Ly',parameters.spins{2}));

% Set the recoupling train: X then Y in both arms, or one X pulse in each arm
if parameters.xy_block
    rf_y=kron(rotor_id,operator(spin_system,'Ly',parameters.spins{1}))+rf_drift;
    rf={rf_x,rf_y,rf_echo,rf_x,rf_y};
else
    rf={rf_x,rf_echo,rf_x};
end

% Set the rotor clock
half_period=0.5/abs(parameters.rate);
period=2*half_period;

% Pulse-edge separation for X,Y centres half a rotor period apart
pair_gap=half_period-width;

% Preallocate the complex echo row
signal=complex(zeros(size(parameters.time_shift)));

% Restart each shift from the same prepared state and rotor phase distribution
for n=1:numel(signal)

    % Compute the symmetric free intervals directly from pulse edges
    shift=parameters.time_shift(n);
    edge_gap=(period-width)/2+shift;
    echo_gap=period+(half_period-shift);

    % Add the X,Y pair gap to the echo gap; X-only arms have no inter-pulse gap
    if parameters.xy_block
        echo_gap=echo_gap+pair_gap;
        delays=[edge_gap pair_gap echo_gap echo_gap pair_gap edge_gap];
    else
        delays=[edge_gap echo_gap echo_gap edge_gap];
    end

    % Start from the prepared state
    rho=parameters.rho0;

    % Alternate drift to each pulse edge with propagation through the pulse
    for k=1:numel(rf)
        rho=step(spin_system,L,rho,delays(k));
        rho=step(spin_system,rf{k},rho,pi);
    end

    % Finish the last rotor interval
    rho=step(spin_system,L,rho,delays(end));

    % Detect the complex echo
    signal(n)=parameters.coil'*rho;

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('dipshift requires a Liouville-space formalism.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~isequal(size(H),size(R),size(K),[size(H,1) size(H,1)]))
    error('H, R, and K must be square operators of the same size.');
end
if ~iscell(parameters.spins)||~isequal(size(parameters.spins),[1 2])||...
   ~all(cellfun(@ischar,parameters.spins))||...
   ~all(ismember(parameters.spins,spin_system.comp.isotopes))||...
   strcmp(parameters.spins{1},parameters.spins{2})
    error('parameters.spins must contain two distinct isotope labels present in the system.');
end
if (~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
   (~isscalar(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate==0)
    error('parameters.rate must be a real, finite, non-zero scalar.');
end
half_period=0.5/abs(parameters.rate);
if (~isnumeric(parameters.time_shift))||(~isreal(parameters.time_shift))||...
   (~isrow(parameters.time_shift))||(isempty(parameters.time_shift))||...
   (~all(isfinite(parameters.time_shift)))||(any(parameters.time_shift<0))||...
   (any(parameters.time_shift>half_period))
    error(['parameters.time_shift must be a non-empty row of finite real '...
           'times in [0,half a rotor period].']);
end
if (~islogical(parameters.xy_block))||(~isscalar(parameters.xy_block))
    error('parameters.xy_block must be a logical scalar.');
end
if (~isnumeric(parameters.pulse_width))||(~isreal(parameters.pulse_width))||...
   (~isscalar(parameters.pulse_width))||(~isfinite(parameters.pulse_width))||...
   (parameters.pulse_width<0)||(parameters.pulse_width>half_period)
    error(['parameters.pulse_width must be a finite real scalar in '...
           '[0,half a rotor period].']);
end
if ~parameters.xy_block&&(parameters.pulse_width~=0)
    error('the X-only schedule requires zero pulse width.');
end
if (~isnumeric(parameters.rho0))||(~iscolumn(parameters.rho0))||...
   (numel(parameters.rho0)~=size(H,1))
    error('parameters.rho0 must be a numeric column with size(H,1) elements.');
end
if (~isnumeric(parameters.coil))||(~iscolumn(parameters.coil))||...
   (numel(parameters.coil)~=size(H,1))
    error('parameters.coil must be a numeric column with size(H,1) elements.');
end
end

