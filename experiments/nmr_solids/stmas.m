% Shifted-echo satellite-transition MAS with three finite x pulses.
% Call with the singlerot context and a single 87Rb spin in a
% complete zeeman-liouv basis. Syntax:
%
%             fid=stmas(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system          - Spinach system with one 87Rb spin
%
%    parameters.rate      - MAS rate in Hz
%
%    parameters.spc_dim   - rotor-space dimension supplied by singlerot
%
%    parameters.rho0      - initial Lz state lifted into rotor space
%
%    parameters.coil      - CT- detection state lifted into rotor space
%
%    parameters.pulse_amp - 1-by-3 row vector of pulse amplitudes in rad/s
%
%    parameters.pulse_dur - 1-by-3 row vector of pulse durations in seconds
%
%    parameters.tau       - echo delay in seconds
%
%    parameters.npoints   - [ni np], indirect and direct sample counts
%
%    H                    - rotor-space Hamiltonian from singlerot
%
%    R                    - rotor-space relaxation superoperator
%
%    K                    - rotor-space kinetics superoperator
%
% Outputs:
%
%    fid                  - complex np-by-ni array, direct time in rows
%
% Note: the first satellite evolution interval is one rotor period
%       minus half of each of the first two pulse durations. The CT+
%       delay is tau plus 8/9 of that free interval. Direct acquisition
%       starts immediately after inversion and samples once per turn.
%       The indirect sampling interval is 17/9 of a rotor period.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=stmas.m>

function fid=stmas(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Centre-to-centre rotor clock and pulse durations
period=1/abs(parameters.rate);
duration=parameters.pulse_dur;

% Set the two free intervals for the first indirect increment
sat_delay=period-(duration(1)+duration(2))/2;
ct_delay=parameters.tau+(8/9)*sat_delay;

% Compose the drift Liouvillian
L=H+1i*R+1i*K;

% Lift the spin pulse operator into rotor space
space_unit=speye(parameters.spc_dim);
Lx=kron(space_unit,operator(spin_system,'Lx',1));

% Lift the satellite and central transition projectors
satellite=kron(space_unit,stmas_filter(spin_system,1,[1 2; 3 4]));
central=kron(space_unit,stmas_filter(spin_system,1,[2 3]));

% Apply excitation once
rho_sat=step(spin_system,L+parameters.pulse_amp(1)*Lx,...
             parameters.rho0,duration(1));

% Retain the positive-order satellites
rho_sat=satellite*rho_sat;

% Propagate the first satellite interval
rho_sat=step(spin_system,L,rho_sat,sat_delay);

% Reuse the one-turn evolution step for later satellite increments
sat_stack=evolution(spin_system,L,[],rho_sat,period,...
                    parameters.npoints(1)-1,'trajectory');

% Apply the conversion pulse and select CT+
ct_stack=central*step(spin_system,L+parameters.pulse_amp(2)*Lx,...
                      sat_stack,duration(2));

% Split the common CT delay: evolve full turns before the bounded remainder
turns=floor(ct_delay/period);
ct_stack=evolution(spin_system,L,[],ct_stack,period,turns,'final');

% Propagate the remaining fraction of a rotor period
ct_stack=step(spin_system,L,ct_stack,ct_delay-turns*period);

% Set up the incremental CT delay and its short propagator
increment=propagator(spin_system,L,(8/9)*period);
indices=0:parameters.npoints(1)-1;

% Apply the propagator powers selected by each delay index
while any(indices)

    % Apply the current binary power to the relevant increments
    selected=logical(mod(indices,2));
    ct_stack(:,selected)=increment*ct_stack(:,selected);

    % Advance to the next binary digit
    indices=floor(indices/2);

    % Square the propagator if a higher power is needed
    if any(indices)
        increment=increment*increment;
    end

end

% Invert at the actual rotor phases
rho=step(spin_system,L+parameters.pulse_amp(3)*Lx,ct_stack,duration(3));

% Acquire every increment at one sample per rotor turn
fid=evolution(spin_system,L,parameters.coil,rho,period,...
              parameters.npoints(2)-1,'observable');

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~strcmp(spin_system.bas.formalism,'zeeman-liouv')||...
   ~isequal(spin_system.comp.isotopes,{'87Rb'})
    error('STMAS requires a zeeman-liouv basis for one 87Rb spin.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))
    error('the H, R, and K generators must be numeric.');
end
if ~isequal(size(H),size(R),size(K),[16 16]*parameters.spc_dim)
    error('the H, R, and K dimensions must agree with the lifted spin basis.');
end
if (~isfield(parameters,'rho0'))||...
   (~isequal(size(parameters.rho0),[size(H,1) 1]))
    error('parameters.rho0 must be a column state in the lifted spin basis.');
end
if (~isfield(parameters,'coil'))||...
   (~isequal(size(parameters.coil),[size(H,1) 1]))
    error('parameters.coil must be a column state in the lifted spin basis.');
end
if (~isfield(parameters,'pulse_amp'))||(~isnumeric(parameters.pulse_amp))||...
   (~isreal(parameters.pulse_amp))||...
   (~isequal(size(parameters.pulse_amp),[1 3]))||...
   any(~isfinite(parameters.pulse_amp))
    error('pulse_amp must contain three finite real amplitudes.');
end
if (~isfield(parameters,'pulse_dur'))||(~isnumeric(parameters.pulse_dur))||...
   (~isreal(parameters.pulse_dur))||...
   (~isequal(size(parameters.pulse_dur),[1 3]))||...
   any(~isfinite(parameters.pulse_dur))||any(parameters.pulse_dur<=0)
    error('pulse_dur must contain three finite positive durations.');
end
if (~isfield(parameters,'npoints'))||(~isnumeric(parameters.npoints))||...
   (~isreal(parameters.npoints))||...
   (~isequal(size(parameters.npoints),[1 2]))||...
   any(mod(parameters.npoints,1)~=0)||any(parameters.npoints<1)
    error('npoints must contain positive indirect and direct point counts.');
end
if (~isfield(parameters,'rate'))||(~isnumeric(parameters.rate))||...
   (~isreal(parameters.rate))||(~isscalar(parameters.rate))||...
   (~isfinite(parameters.rate))||(parameters.rate==0)
    error('rate must be a finite nonzero spinning frequency.');
end
if (~isfield(parameters,'tau'))||(~isnumeric(parameters.tau))||...
   (~isreal(parameters.tau))||(~isscalar(parameters.tau))||...
   (~isfinite(parameters.tau))||(parameters.tau<0)
    error('tau must be a finite nonnegative delay.');
end
if sum(parameters.pulse_dur(1:2))/2>1/abs(parameters.rate)
    error('pulse centres imply a negative first satellite free delay.');
end
end

