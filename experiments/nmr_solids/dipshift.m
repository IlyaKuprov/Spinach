% Dipolar-shift (DIPSHIFT) echo for a heteronuclear pair under MAS,
% with one recoupling block in each arm. Use with the singlerot
% context in Liouville space. Syntax:
%
%             signal=dipshift(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.spc_dim     - rotor dimension supplied by singlerot
%
%    parameters.spins       - {recoupled, observed} isotope labels
%
%    parameters.rate        - signed rotor rate, Hz
%
%    parameters.time_shift  - nonempty row of pulse displacements,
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
%    parameters.rho0        - initial state column, usually observed
%                             Lx before singlerot lifts it to rotor space
%
%    parameters.coil        - detection state column, usually observed
%                             L+ before singlerot lifts it to rotor space
%
%    H,R,K                  - numeric Hamiltonian, relaxation, and kinetics
%                             matrices in rotor space, supplied by singlerot
%
% Outputs:
%
%    signal - complex echo row, one entry per time_shift value
%
% The echo drives X on the recoupled channel and Y on the observed
% channel simultaneously. A zero-width pulse retains its pi flip
% angle and acts at the same centre as the corresponding finite
% pulse. X-only and X,Y schedules have different pulse centres.
%
% talos@spindynamics.org

function signal=dipshift(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose the drift and lift the X and echo pulses into rotor space
L=H+1i*R+1i*K;
rotor_id=speye(parameters.spc_dim);
rf_x=kron(rotor_id,operator(spin_system,'Lx',parameters.spins{1}));
rf_echo=rf_x+kron(rotor_id,operator(spin_system,'Ly',parameters.spins{2}));

% Set the recoupling train for each arm
if parameters.xy_block

    % Apply X then Y in both arms
    rf_y=kron(rotor_id,operator(spin_system,'Ly',parameters.spins{1}));
    rf={rf_x,rf_y,rf_echo,rf_x,rf_y};

else

    % Apply one X pulse in each arm
    rf={rf_x,rf_echo,rf_x};

end

% Set the rotor clock and pulse-edge separation within an X,Y pair
half_period=0.5/abs(parameters.rate);
period=2*half_period;
width=parameters.pulse_width;
pair_gap=half_period-width;

% Integrate pi rotations with drift, or use instantaneous rotations
if width>0

    % Incorporate drift into each finite pulse
    for n=1:numel(rf)

        % Use pi as the step length even for vanishing pulse widths
        rf{n}=rf{n}+(width/pi)*L;

    end

end

% Restart each increment at the same rotor phase and prepared state
signal=complex(zeros(size(parameters.time_shift)));
for n=1:numel(signal)

    % Compute the symmetric free intervals directly from pulse edges
    shift=parameters.time_shift(n);
    edge_gap=(period-width)/2+shift;
    echo_gap=period+(half_period-shift);
    if parameters.xy_block

        % Count the additional half rotor period occupied by each X,Y arm
        echo_gap=echo_gap+pair_gap;
        delays=[edge_gap pair_gap echo_gap echo_gap pair_gap edge_gap];

    else

        % The X-only arms contain no inter-pulse gap
        delays=[edge_gap echo_gap echo_gap edge_gap];

    end

    % Alternate drift and RF before detecting the echo
    rho=parameters.rho0;
    for k=1:numel(rf)

        % Evolve to the pulse edge and apply the pi rotation
        rho=step(spin_system,L,rho,delays(k));
        rho=step(spin_system,rf{k},rho,pi);

    end

    % Finish the last rotor interval and detect the complex echo
    rho=step(spin_system,L,rho,delays(end));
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
validateattributes(parameters.rate,{'numeric'},{'real','finite','scalar','nonzero'});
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


