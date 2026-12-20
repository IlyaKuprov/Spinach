% Finite-pulse TEDOR for the Liouville-space singlerot context.
% The direct variant prepares the first channel and acquires the
% second once per rotor period. The two ZF variants prepare and
% detect the first channel; they differ in selection. Syntax:
%
%                    signal=tedor(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system          - Spinach data structure
%
%    parameters.spins     - cell row of two character rows naming distinct
%                           spin-1/2 isotopes, prepared channel first
%
%    parameters.sequence  - character row: 'direct', 'zf-cycle', or 'zf-filter'
%
%    parameters.rate      - non-zero signed MAS rate in Hz
%
%    parameters.ncycles   - non-negative integer row of mixing counts
%
%    parameters.rf        - positive common pulse amplitude in Hz, at least
%                           abs(parameters.rate) to fit a pi pulse
%
%    parameters.npoints   - positive integer acquisition length
%                           (direct only)
%
%    parameters.rho0      - lifted starting column state, normally on the
%                           first isotope
%
%    parameters.coil      - lifted detection column state, normally on the
%                           second isotope for direct detection and on
%                           the first for either ZF sequence
%
%    parameters.spc_dim   - spatial dimension supplied by singlerot
%
%    H,R,K                - explicit matrices from singlerot: the
%                           Fokker-Planck generator, relaxation
%                           superoperator, and kinetics superoperator
%
% Outputs:
%
%    signal               - raw complex matrix; one column per count.
%                           Direct rows are rotor-period FID samples,
%                           starting immediately after conversion.
%                           ZF variants return one echo row.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=tedor.m>

function signal=tedor(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose the drift Liouvillian
L=H+1i*R+1i*K;

% Lift the two x-phase controls over the rotor grid
space_id=speye(parameters.spc_dim);
Ix=kron(space_id,operator(spin_system,'Lx',parameters.spins{1}));
Sx=kron(space_id,operator(spin_system,'Lx',parameters.spins{2}));

% RF strength in rad/s and nominal pi pulse width in seconds
rf=2*pi*parameters.rf;
width=0.5/parameters.rf;

% Free interval between pulses spaced half a rotor period apart
period=1/abs(parameters.rate);
half_gap=period/2-width;

% Direct transfer and rotor-synchronised acquisition
if strcmp(parameters.sequence,'direct')

    % Common timing for the mixing and readout trains
    times=[half_gap/2 width half_gap width half_gap/2];

    % Partner inversions for mixing; prepared-channel inversions for readout
    mix={L,L+rf*Sx,L,L+rf*Sx,L};
    detect={L,L+rf*Ix,L,L+rf*Ix,L};

    % Generator for simultaneous conversion on both channels
    L_conv=L+rf*(Ix+Sx);

    % Map sorted mixing counts to the requested column order
    [counts,columns]=sort(parameters.ncycles);

    % Allocate the rotor-period FID for each mixing count
    signal=complex(zeros(parameters.npoints,numel(counts)));

    % Initialise the mixing trajectory at zero rotor periods
    mixed=parameters.rho0;
    prev_count=0;

    % Follow one mixing trajectory through the sorted counts
    for n=1:numel(counts)

        % Extend the antiphase preparation only by the additional rotor periods
        mixed=prop_train(spin_system,mix,times,counts(n)-prev_count,mixed);
        prev_count=counts(n);

        % Convert on both channels without overwriting the mixing state
        rho=step(spin_system,L_conv,mixed,width/2);

        % Acquire the immediate point
        signal(1,columns(n))=parameters.coil'*rho;

        % Apply the acquisition train and detect after each rotor period
        for k=2:parameters.npoints
            rho=prop_train(spin_system,detect,times,1,rho);
            signal(k,columns(n))=parameters.coil'*rho;
        end

    end

    % Skip the ZF schedules after direct acquisition
    return;

end

% Lift the partner y-phase control over the rotor grid
Sy=kron(space_id,operator(spin_system,'Ly',parameters.spins{2}));

% Set up the two ZF recoupling arms
first_arm={L,L+rf*Sx,L,L+rf*Sy};
second_arm={L+rf*Sx,L,L+rf*Sy,L};
first_times=[half_gap width half_gap width];
second_times=[width half_gap width half_gap];

% Central echo between the two arms
echo={L,L+rf*Ix,L};
echo_times=[period-width/2 width period-width/2];

% Allocate the row of ZF echoes
signal=complex(zeros(1,numel(parameters.ncycles)));

% Echoes for the requested mixing counts
for n=1:numel(parameters.ncycles)

    % Prepare before conversion using the source order of both arms
    count=parameters.ncycles(n);
    rho=prop_train(spin_system,first_arm,first_times,count,parameters.rho0);
    rho=prop_train(spin_system,echo,echo_times,1,rho);
    rho=prop_train(spin_system,second_arm,second_times,count,rho);

    % The two ideal quarter turns commute and combine into pi rotations
    rho_minus=step(spin_system,Ix,rho,pi);

    % Select the element filter or the signed phase cycle
    if strcmp(parameters.sequence,'zf-filter')

        % Select observed single-quantum and zero partner coherence
        rho=coherence(spin_system,rho_minus,...
                      {{parameters.spins{1},[-1 1]},{parameters.spins{2},0}});

    else

        % Add the equal-phase branch (positive receiver) and subtract the other
        rho=step(spin_system,Ix+Sx,rho,pi)-rho_minus;

    end

    % Repeat the same recoupling sandwich
    rho=prop_train(spin_system,first_arm,first_times,count,rho);
    rho=prop_train(spin_system,echo,echo_times,1,rho);
    rho=prop_train(spin_system,second_arm,second_times,count,rho);

    % Detect the signed echo
    signal(n)=parameters.coil'*rho;

end

end

% Apply a repeated train of finite-duration generators
function rho=prop_train(spin_system,generators,times,count,rho)

% Repeat the train in chronological order, one pulse or free interval at a time
for k=1:count
    for n=1:numel(times)
        rho=step(spin_system,generators{n},rho,times(n));
    end
end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('TEDOR requires sphten-liouv or zeeman-liouv formalism.');
end
if ~isnumeric(parameters.rho0)||~iscolumn(parameters.rho0)||...
   ~isnumeric(parameters.coil)||...
   ~isequal(size(parameters.coil),size(parameters.rho0))
    error('parameters.rho0 and parameters.coil must be matching column vectors.');
end
if ~isnumeric(H)||~isnumeric(R)||~isnumeric(K)||...
   ~isequal(size(H),size(R),size(K),...
            [numel(parameters.rho0) numel(parameters.rho0)])
    error('H, R, and K must be explicit matrices matching the lifted state.');
end
if (~iscell(parameters.spins))||(~isequal(size(parameters.spins),[1 2]))||...
   (~all(cellfun(@(s)ischar(s)&&isrow(s),parameters.spins)))||...
   any(~ismember(parameters.spins,spin_system.comp.isotopes))||...
   strcmp(parameters.spins{1},parameters.spins{2})||...
   (spin_system.comp.nspins~=2)||any(spin_system.comp.mults~=2)
    error(['parameters.spins must be a cell row naming the two distinct '...
           'spin-1/2 isotopes of the system as character rows.']);
end
if (~ischar(parameters.sequence))||(~isrow(parameters.sequence))||...
   (~ismember(parameters.sequence,{'direct','zf-cycle','zf-filter'}))
    error(['parameters.sequence must be ''direct'', ''zf-cycle'', '...
           'or ''zf-filter''.']);
end
if (~isnumeric(parameters.rate))||(~isscalar(parameters.rate))||...
   (~isreal(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate==0)
    error('parameters.rate must be a real, finite, non-zero scalar.');
end
if (~isnumeric(parameters.rf))||(~isscalar(parameters.rf))||...
   (~isreal(parameters.rf))||(~isfinite(parameters.rf))||...
   (parameters.rf<=0)
    error('parameters.rf must be a real, finite, positive scalar.');
end
if (~isnumeric(parameters.ncycles))||(~isrow(parameters.ncycles))||...
   (isempty(parameters.ncycles))||(~isreal(parameters.ncycles))||...
   (any(~isfinite(parameters.ncycles)))||(any(parameters.ncycles<0))||...
   (any(parameters.ncycles~=fix(parameters.ncycles)))
    error('parameters.ncycles must be a non-empty row of non-negative integers.');
end
if strcmp(parameters.sequence,'direct')
    if (~isnumeric(parameters.npoints))||(~isscalar(parameters.npoints))||...
       (~isreal(parameters.npoints))||(~isfinite(parameters.npoints))||...
       (parameters.npoints<=0)||(parameters.npoints~=fix(parameters.npoints))
        error('parameters.npoints must be a finite, positive integer scalar.');
    end
end
if parameters.rf<abs(parameters.rate)
    error('parameters.rf must be at least abs(parameters.rate).');
end
end

