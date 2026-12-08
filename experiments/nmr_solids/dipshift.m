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

function signal=dipshift(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose the drift Liouvillian
L=H+1i*R+1i*K;

% Lift the X and echo pulses into rotor space
rotor_id=speye(parameters.spc_dim);
rf_x=kron(rotor_id,operator(spin_system,'Lx',parameters.spins{1}));
rf_echo=rf_x+kron(rotor_id,operator(spin_system,'Ly',parameters.spins{2}));

% Set the recoupling train: X then Y in both arms, or one X pulse in each arm
if parameters.xy_block
    rf_y=kron(rotor_id,operator(spin_system,'Ly',parameters.spins{1}));
    rf={rf_x,rf_y,rf_echo,rf_x,rf_y};
else
    rf={rf_x,rf_echo,rf_x};
end

% Set the rotor clock
half_period=0.5/abs(parameters.rate);
period=2*half_period;

% Pulse-edge separation for X,Y centres half a rotor period apart
width=parameters.pulse_width;
pair_gap=half_period-width;

% Scale drift for a pi step; zero width gives an instantaneous pi rotation
if width>0
    for n=1:numel(rf)
        rf{n}=rf{n}+(width/pi)*L;
    end
end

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
if ~isnumeric(H)||~isnumeric(R)||~isnumeric(K)||...
   ~ismatrix(H)||~ismatrix(R)||~ismatrix(K)||...
   ~isequal(size(H),size(R),size(K),[size(H,1) size(H,1)])
    error('H, R, and K must be square operators of the same size.');
end
if ~iscell(parameters.spins)||~isequal(size(parameters.spins),[1 2])||...
   ~all(cellfun(@ischar,parameters.spins))||...
   ~all(ismember(parameters.spins,spin_system.comp.isotopes))||...
   strcmp(parameters.spins{1},parameters.spins{2})
    error('parameters.spins must contain two distinct isotope labels present in the system.');
end
validateattributes(parameters.rate,{'numeric'},...
                   {'real','finite','scalar','nonzero'});
half_period=0.5/abs(parameters.rate);
validateattributes(parameters.time_shift,{'numeric'},...
                   {'real','finite','row','nonempty','>=',0,'<=',half_period});
validateattributes(parameters.xy_block,{'logical'},{'scalar'});
validateattributes(parameters.pulse_width,{'numeric'},...
                   {'real','finite','scalar','>=',0,'<=',half_period});
if ~parameters.xy_block&&(parameters.pulse_width~=0)
    error('the X-only schedule requires zero pulse width.');
end
validateattributes(parameters.rho0,{'numeric'},{'column','numel',size(H,1)});
validateattributes(parameters.coil,{'numeric'},{'column','numel',size(H,1)});
end


