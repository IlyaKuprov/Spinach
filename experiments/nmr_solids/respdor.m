% R- and S-RESPDOR echoes for the Liouville-space singlerot context.
% The R variant uses a two-rotor-period rotary-resonance block;
% the S variant uses a six-period phase-supercycled R4 block.
% The two recoupling arms have the same pulse order. A requested
% zero count returns the prepared-state overlap without an echo. Syntax:
%
%             curve=respdor(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system          - Spinach data structure in sphten-liouv
%                           or zeeman-liouv formalism
%
%    parameters.spins     - two distinct isotope labels in a cell row,
%                           observed spin-1/2 channel first and
%                           quadrupolar channel second
%
%    parameters.sequence  - 'R' or 'S'
%
%    parameters.rate      - non-zero signed MAS rate in Hz
%
%    parameters.ncycles   - non-empty row of non-negative integer
%                           recoupling block counts, per arm
%
%    parameters.echo_rf   - positive observed-channel pi-pulse RF in Hz
%
%    parameters.sat_rf    - non-negative quadrupolar irradiation
%                           RF in Hz
%
%    parameters.sat_time  - irradiation window in seconds, at least
%                           the pi-pulse length and at most two periods
%
%    parameters.spc_dim   - spatial dimension supplied by singlerot
%
%    parameters.rho0      - initial column state, lifted by singlerot
%
%    parameters.coil      - detection column state, lifted by singlerot
%
%    H                    - explicit lifted drift matrix supplied
%                           by singlerot
%
%    R                    - explicit lifted relaxation matrix supplied
%                           by singlerot
%
%    K                    - explicit lifted kinetics matrix supplied
%                           by singlerot
%
% Outputs:
%
%    curve                - complex 3-by-numel(parameters.ncycles)
%                           matrix: reference, irradiated echo, and
%                           reference minus irradiated echo, in the
%                           requested count order
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=respdor.m>

function curve=respdor(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose the Liouvillian
L=H+1i*R+1i*K;

% Lift the RF generators into rotor space
space_id=speye(parameters.spc_dim);
Ix=kron(space_id,operator(spin_system,'Lx',parameters.spins{1}));
Iy=kron(space_id,operator(spin_system,'Ly',parameters.spins{1}));
Sx=kron(space_id,operator(spin_system,'Lx',parameters.spins{2}));

% Rotor period
period=1/abs(parameters.rate);

% Set the rotor-synchronised recoupling block
if strcmp(parameters.sequence,'R')

    % Two periods of rotary resonance along X
    phases=0;
    block_rf=1/period;
    dwell=2*period;

else

    % Three phase increments of the R4 block and its phase inversion
    phases=deg2rad([90 -90 90 -90 -90 90 -90 90].'+[0 120 240]);
    block_rf=2/period;
    dwell=period/4;

end

% Index the distinct RF phases to reuse their drift-inclusive generators
[phases,~,pulse_idx]=unique(phases);
block_gen=cell(1,numel(phases));

% Include the drift during each finite pulse
for n=1:numel(phases)
    block_gen{n}=L+2*pi*block_rf*(cos(phases(n))*Ix+sin(phases(n))*Iy);
end

% Centre the observed-channel pi pulse in the common irradiation window
echo_width=0.5/parameters.echo_rf;
outer_delay=period-parameters.sat_time/2;
sat_flank=(parameters.sat_time-echo_width)/2;

% Generators for saturation, the echo pulse, and both fields together
L_sat=L+2*pi*parameters.sat_rf*Sx;
L_echo=L+2*pi*parameters.echo_rf*Ix;
L_both=L_sat+2*pi*parameters.echo_rf*Ix;

% Sort the distinct requested counts and find the increments
[counts,~,count_idx]=unique(parameters.ncycles);
block_counts=diff([0 counts]);

% Initialise the propagated state and detection coil
rho=parameters.rho0;
coil=parameters.coil;

% Seed both echo rows with the prepared-state overlap
echoes=repmat(coil'*rho,2,numel(counts));

% Traverse positive counts in increasing order
for n=find(counts>0)

    % Extend both arms by the increment to the next requested count
    for c=1:block_counts(n)

        % Reversed adjoint action keeps the second arm in chronological order
        for k=1:numel(pulse_idx)
            rho=step(spin_system,block_gen{pulse_idx(k)},rho,dwell);
            coil=step(spin_system,block_gen{pulse_idx(end+1-k)}',coil,-dwell);
        end

    end

    % Common delay before refocusing both branches
    pre=step(spin_system,L,rho,outer_delay);

    % Refocus the reference without quadrupolar irradiation
    ref=step(spin_system,L,pre,sat_flank);
    ref=step(spin_system,L_echo,ref,echo_width);
    ref=step(spin_system,L,ref,sat_flank);

    % Refocus with quadrupolar irradiation for the same elapsed time
    deph=step(spin_system,L_sat,pre,sat_flank);
    deph=step(spin_system,L_both,deph,echo_width);
    deph=step(spin_system,L_sat,deph,sat_flank);

    % Complete both branches with the same final delay
    post=step(spin_system,L,[ref deph],outer_delay);

    % Detect both echoes with the propagated coil
    echoes(:,n)=(coil'*post).';

end

% Restore the requested count order
echoes=echoes(:,count_idx);

% Retain the signed complex difference in the third row
curve=[echoes; echoes(1,:)-echoes(2,:)];

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('RESPDOR requires sphten-liouv or zeeman-liouv formalism.');
end
if ~isnumeric(parameters.rho0)||~iscolumn(parameters.rho0)||...
   ~isnumeric(parameters.coil)||...
   ~isequal(size(parameters.coil),size(parameters.rho0))
    error('parameters.rho0 and parameters.coil must be matching column vectors.');
end
if ~isnumeric(H)||~ismatrix(H)||~isnumeric(R)||~isnumeric(K)||...
   ~isequal(size(H),size(R),size(K),...
            [numel(parameters.rho0) numel(parameters.rho0)])
    error('H, R, and K must be explicit matrices matching the lifted state.');
end
if ~iscell(parameters.spins)||~isequal(size(parameters.spins),[1 2])||...
   ~all(cellfun(@ischar,parameters.spins))||...
   any(~ismember(parameters.spins,spin_system.comp.isotopes))||...
   strcmp(parameters.spins{1},parameters.spins{2})
    error('parameters.spins must contain two distinct isotope labels present in the system.');
end
if any(spin_system.comp.mults(strcmp(spin_system.comp.isotopes,...
                                     parameters.spins{1}))~=2)||...
   any(spin_system.comp.mults(strcmp(spin_system.comp.isotopes,...
                                     parameters.spins{2}))<3)
    error('RESPDOR requires spin 1/2 on the first channel and a quadrupolar spin on the second.');
end
if ~ischar(parameters.sequence)||~ismember(parameters.sequence,{'R','S'})
    error('parameters.sequence must be ''R'' or ''S''.');
end
if (~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
   (~isscalar(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate==0)
    error('parameters.rate must be a finite, non-zero real scalar.');
end
if (~isnumeric(parameters.ncycles))||(~isreal(parameters.ncycles))||...
   (~isrow(parameters.ncycles))||(isempty(parameters.ncycles))||...
   (any(~isfinite(parameters.ncycles)))||(any(parameters.ncycles<0))||...
   (any(parameters.ncycles~=fix(parameters.ncycles)))
    error('parameters.ncycles must be a non-empty row of non-negative integers.');
end
if (~isnumeric(parameters.echo_rf))||(~isreal(parameters.echo_rf))||...
   (~isscalar(parameters.echo_rf))||(~isfinite(parameters.echo_rf))||...
   (parameters.echo_rf<=0)
    error('parameters.echo_rf must be a positive, finite real scalar.');
end
if (~isnumeric(parameters.sat_rf))||(~isreal(parameters.sat_rf))||...
   (~isscalar(parameters.sat_rf))||(~isfinite(parameters.sat_rf))||...
   (parameters.sat_rf<0)
    error('parameters.sat_rf must be a non-negative, finite real scalar.');
end
if (~isnumeric(parameters.sat_time))||(~isreal(parameters.sat_time))||...
   (~isscalar(parameters.sat_time))||(~isfinite(parameters.sat_time))
    error('parameters.sat_time must be a finite real scalar.');
end
if parameters.sat_time<0.5/parameters.echo_rf||...
   parameters.sat_time>2/abs(parameters.rate)
    error('parameters.sat_time must be between the pi-pulse length and two rotor periods.');
end
end

