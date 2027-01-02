% Validates optimal control options and updates the spin system
% object. Syntax:
%
%          spin_system=optimcon(spin_system,control)
%
% Parameters:
%
%     spin_system  - primary Spinach data structure,
%                    created by create.m and updated
%                    by basis.m functions
%
%     control      - control data structure described
%                    in detail in the online manual
%
%                    Optional control.drift_weights is a column with one
%                    finite non-negative real weight per drift. It requires
%                    a full ensemble with equal counts per drift.
%                    Do not combine it with control.ens_weights.
%
% Optional ensemble quadrature weights are supplied by control.ens_weights,
% a map from the post-budget six-column catalogue to a nonnegative column.
% For control.method='hades', positive iteration counts require the batch
% length hades_length, probe displacement hades_sigma, and initial scale
% hades_step (both in the input coordinates). Optional hades_groups and
% hades_check maps give an integer training label and a logical monitor
% selection per catalogue row, respectively; zero labels never train.
%
%                    Optional control.gamma_groups is a row with one positive
%                    integer label per drift. For otherwise identical cases,
%                    complex overlaps with the same label are averaged before
%                    squaring. Requires terminal square fidelity, LBFGS or
%                    RBFGS, and no trajectory penalty.
%
% Outputs:
%
%     spin_system  - updated Spinach data structure
%
% david.goodwin@inano.au.dk
% u.rasulov@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
% m.keitel@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=optimcon.m>

function spin_system=optimcon(spin_system,control)

% Consistency check
grumble(spin_system,control)

% Delete the previous control structure
if isfield(spin_system,'control')
    spin_system=rmfield(spin_system,'control');
    report(spin_system,'WARNING: pre-existing control structure deleted.');
end

% Show the banner 
banner(spin_system,'optimcon');

% Gate objectives use the squared normalised trace overlap
gate_mode=isfield(control,'gate_targets');

% Process fidelity type
if isfield(control,'fidelity')

    % Absorb the input
    spin_system.control.fidelity=control.fidelity;
    control=rmfield(control,'fidelity');

elseif gate_mode

    % Supply the fixed gate fidelity when no measure was specified
    spin_system.control.fidelity='square';

else

    % Default is Re(<targ|P|init>)
    spin_system.control.fidelity='real';

end

% Inform the user
switch spin_system.control.fidelity
    
    case 'real'
        
        % Real part of the overlap
        report(spin_system,[pad('Fidelity measure, range [-1,+1]',60)...
                            pad('Re(<target|rho(T)>)',20)]);
                          
    case 'imag'
        
        % Imaginary part of the overlap
        report(spin_system,[pad('Fidelity measure, range [-1,+1]',60)...
                            pad('Im(<target|rho(T)>)',20)]);
                          
    case 'square'
        
        % Absolute square of the overlap
        report(spin_system,[pad('Fidelity measure, range [0,+1]',60)...
                            pad('|<target|rho(T)>|^2',20)]);
                        
    otherwise
        
        % Complain and bomb out
        error('control.fidelity can be ''real'', ''imag'', or ''square''.');
                          
end

% Process integrator type
if isfield(control,'integrator')

    % Input validation
    if ~ischar(control.integrator)
        error('control.integrator must be a character string.');
    end
    if ~ismember(control.integrator,{'rectangle','trapezium'})
        error('control.integrator must be either ''rectangle'' or ''trapezium''.');
    end

    % Absorb integrator type
    spin_system.control.integrator=control.integrator;
    control=rmfield(control,'integrator');

else

    % Default is piecewise-constant
    spin_system.control.integrator='rectangle';

end

% Inform the user
report(spin_system,[pad('Equation of motion integrator',60) ...
                    spin_system.control.integrator]);

% Process optimisation method
if isfield(control,'method')

    % Input validation
    if (~ischar(control.method))||(~ismember(control.method,{'lbfgs','rbfgs',...
                                                             'newton','goodwin','hades'}))
        error('control.method must be ''lbfgs'', ''rbfgs'', ''newton'', ''goodwin'', or ''hades''.');
    end

    % Absorb the method
    spin_system.control.method=control.method;
    control=rmfield(control,'method');

    % Refuse to run Newton for trapezium integrator
    if strcmp(spin_system.control.method,'newton')&&...
       strcmp(spin_system.control.integrator,'trapezium')
        error('Newton optimiser is not available for trapezium integrator.');
    end

    % Refuse to run Goodwin for trapezium integrator
    if strcmp(spin_system.control.method,'goodwin')&&...
       strcmp(spin_system.control.integrator,'trapezium')
        error('Goodwin optimiser is not available for trapezium integrator.');
    end

else

    % Default is LBFGS
    spin_system.control.method='lbfgs';

end

% Inform the user
report(spin_system,[pad('Optimisation method',60) spin_system.control.method]);

% Hilbert space, wavefunctions, and Goodwin's Hessian need unitary propagation
need_herm_gens=ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-wavef'})||...
               strcmp(spin_system.control.method,'goodwin');

% Process isotope list
if isfield(control,'isotopes')

    % Input validation
    if (~iscell(control.isotopes))||(~all(cellfun(@ischar,control.isotopes(:))))
        error('control.isotopes must be a cell array of character strings.');
    end
    for n=1:numel(control.isotopes)
        if ~ismember(control.isotopes{n},spin_system.comp.isotopes)
            error('control.isotopes refers to spins that are not present.');
        end
    end

    % Absorb isotope list
    spin_system.control.isotopes=control.isotopes;
    control=rmfield(control,'isotopes');

else

    % Complain and bomb out
    error('active isotope list must be supplied in control.isotopes field.');

end

% Process control channel map
if isfield(control,'channels')

    % Input validation
    if (~isnumeric(control.channels))||(~isreal(control.channels))||...
       (~isvector(control.channels))||isempty(control.channels)
        error('control.channels must be a real numeric vector.');
    end
    if (~all(mod(control.channels,1)==0))||any(control.channels<1)
        error('elements of control.channels must be positive integers.');
    end
    if any(control.channels>numel(spin_system.control.isotopes))
        error('elements of control.channels must not exceed isotope count.');
    end

    % Absorb control channel map
    spin_system.control.channels=control.channels(:);
    control=rmfield(control,'channels');

else

    % Complain and bomb out
    error('control channel map must be supplied in control.channels field.');

end

% Process control operators
if isfield(control,'operators')

    % Input validation
    if (~iscell(control.operators))||(~all(cellfun(@ismatrix,control.operators(:))))
        error('control.operators must be a cell array of matrices.');
    end

    % Reject non-Hermitian controls where unitarity is required
    if need_herm_gens
        check_hermiticity(control.operators,'control generators');
    end

    % Control operator count
    spin_system.control.ncontrols=numel(control.operators);

    % Match the channel map to the control operators
    if numel(spin_system.control.channels)~=spin_system.control.ncontrols
        error('control.channels must have one element per control operator.');
    end

    % Absorb control operators and clean them up
    for n=1:spin_system.control.ncontrols
        spin_system.control.operators{n}=clean_up(spin_system,control.operators{n},...
                                                  spin_system.tols.liouv_zero);
    end
    control=rmfield(control,'operators');

    % Inform the user
    report(spin_system,[pad('Number of control operators',60) ...
                        int2str(spin_system.control.ncontrols)]);

    % Precompute control-control commutators if necessary
    if strcmp(spin_system.control.integrator,'trapezium')

        % Commutator array and index preallocation
        spin_system.control.cc_comm=cell(spin_system.control.ncontrols, ...
                                         spin_system.control.ncontrols);
        spin_system.control.cc_comm_idx=false(spin_system.control.ncontrols, ...
                                              spin_system.control.ncontrols);

        % Commutator calculation
        for n=1:spin_system.control.ncontrols

            % Pair this operator with each control operator
            for m=1:spin_system.control.ncontrols

                % Commutator itself (usually very sparse, not a pain to store)
                spin_system.control.cc_comm{n,m}=comm(spin_system.control.operators{n},...
                                                      spin_system.control.operators{m});

                % Keep a logical table of commutators (true when they commute)
                comm_norm=norm(spin_system.control.cc_comm{n,m},1);
                spin_system.control.cc_comm_idx(n,m)=(comm_norm<spin_system.tols.liouv_zero);

            end

        end

        % Inform the user
        n_commute=(nnz(spin_system.control.cc_comm_idx)-numel(spin_system.control.operators))/2;
        report(spin_system,[pad('Number of commuting control pairs',60) int2str(n_commute)]);

    end
    
else

    % Complain and bomb out
    error('control operators must be supplied in control.operators field.');

end

% Validate gate targets or process the ordinary state pair lists
if gate_mode

    % Require Hilbert-space rectangles and a BFGS method
    if (~strcmp(spin_system.bas.formalism,'zeeman-hilb'))||...
       (~strcmp(spin_system.control.integrator,'rectangle'))||...
       (~ismember(spin_system.control.method,{'lbfgs','rbfgs'}))
        error(['control.gate_targets requires rectangle Hilbert-space '...
               'propagation and a BFGS method.']);
    end

    % Get the Hilbert dimension from the control operators
    dim=size(spin_system.control.operators{1},1);

    % Use the generator Hermiticity tolerance relative to the identity norm
    unit_tol=1e-10*sqrt(dim);

    % Check each target for size, finite entries, and unitarity
    for n=1:numel(control.gate_targets)
        U=control.gate_targets{n};
        if ~isfloat(U)||~isequal(size(U),[dim dim])||...
           any(~isfinite(U),'all')||...
           norm(U'*U-eye(dim),'fro')>unit_tol
            error('each gate target must be unitary and match the Hilbert dimension.');
        end
    end

    % Store the validated gate targets
    spin_system.control.gate_targets=control.gate_targets;
    control=rmfield(control,'gate_targets');

else

    % Absorb initial states
    spin_system.control.rho_init=control.rho_init;
    control=rmfield(control,'rho_init');

    % Inform the user
    report(spin_system,[pad('Initial states per ensemble member',60)...
                        int2str(numel(spin_system.control.rho_init))]);

    % Absorb target states
    spin_system.control.rho_targ=control.rho_targ;
    control=rmfield(control,'rho_targ');

    % Inform the user
    report(spin_system,[pad('Target states per ensemble member',60)...
                        int2str(numel(spin_system.control.rho_targ))]);

end

% Stroboscopic steady state switch
if isfield(control,'steady')

    % Input validation
    if ~islogical(control.steady)||~isscalar(control.steady)
        error('control.steady must be true() or false()');
    end
    if control.steady&&(~strcmp(spin_system.bas.formalism,'sphten-liouv'))
        error('stroboscopic steady states require sphten-liouv formalism.');
    end

    % Absorb stroboscopic steady state switch
    spin_system.control.steady=control.steady;
    control=rmfield(control,'steady');

    % Inform the user
    if spin_system.control.steady
        report(spin_system,[pad('Stroboscopic steady state',60)  'on']);
    else
        report(spin_system,[pad('Stroboscopic steady state',60)  'off']);
    end

else

    % Default is user-specified states
    spin_system.control.steady=false();

    % Inform the user
    report(spin_system,[pad('Stroboscopic steady state',60) 'off']);

end

% Process prefix function
if isfield(control,'prefix')

    % Input validation
    if ~isa(control.prefix,'function_handle')
        error('control.prefix must contain a function handle.');
    end
    
    % Absorb prefix function
    spin_system.control.prefix=control.prefix;
    control=rmfield(control,'prefix');
    
    % Inform the user
    report(spin_system,[pad('Prefix sequence function',60) '@' ...
                        char(spin_system.control.prefix)]);
                    
else
    
    % Empty prefix function
    spin_system.control.prefix=[];
    
    % Inform the user
    report(spin_system,[pad('Prefix sequence function',60) 'none']);
    
end

% Process suffix function
if isfield(control,'suffix')

    % Input validation
    if ~isa(control.suffix,'function_handle')
        error('control.suffix must contain a function handle.');
    end
    
    % Absorb suffix function
    spin_system.control.suffix=control.suffix;
    control=rmfield(control,'suffix');
    
    % Inform the user
    report(spin_system,[pad('Suffix sequence function',60) '@' ...
                        char(spin_system.control.suffix)]);
                    
else
    
    % Empty suffix function
    spin_system.control.suffix=[];
    
    % Inform the user
    report(spin_system,[pad('Suffix sequence function',60) 'none']);
    
end

% Process distortion functions
if isfield(control,'distortion')

    % Input validation
    if ~iscell(control.distortion)
        error('control.distortion must be a cell array of function handles.');
    end
    for n=1:numel(control.distortion)
        if ~isa(control.distortion{n},'function_handle')
            error('control.distortion must be a cell array of function handles.');
        end
    end
    
    % Absorb distortion functions
    spin_system.control.distortion=control.distortion;
    control=rmfield(control,'distortion');
    
    % Inform the user
    report(spin_system,[pad('Waveform distortion stage count',60)   ...
                        int2str(size(spin_system.control.distortion,2))]);
    report(spin_system,[pad('Waveform distortion ensemble size',60) ...
                        int2str(size(spin_system.control.distortion,1))]);

    % Block methods that use exact Hessians
    if ismember(spin_system.control.method,{'newton','goodwin'})
        error('waveform distortions are not available with exact-Hessian methods.');
    end

else
    
    % Only one function that does nothing
    spin_system.control.distortion={@no_dist};
    
    % Inform the user
    report(spin_system,[pad('Waveform distortion stages',60) 'none']);
    report(spin_system,[pad('Waveform distortion ensemble',60) 'none']);
    
end

% Process dead time
if isfield(control,'dead_time')

    % Absorb dead time
    spin_system.control.dead_time=control.dead_time;
    control=rmfield(control,'dead_time');
    
else
    
    % Default is zero dead time
    spin_system.control.dead_time=0;
    
end

% Inform the user
report(spin_system,[pad('Dead time, seconds',60) ...
                         num2str(spin_system.control.dead_time,'%.9g')]);

% Process power levels
if isfield(control,'pwr_levels')

    % Input validation
    if (~isnumeric(control.pwr_levels))||(~isreal(control.pwr_levels))||...
       (~isrow(control.pwr_levels))||any(~isfinite(control.pwr_levels(:)))||...
       any(control.pwr_levels(:)<=0)
        error('control.pwr_levels must be a row vector of finite positive real numbers.');
    end

    % Absorb power levels
    spin_system.control.pwr_levels=control.pwr_levels; 
    control=rmfield(control,'pwr_levels');

    % Inform the user
    report(spin_system,[pad('Control power ensemble size',60) ...
                        int2str(numel(spin_system.control.pwr_levels))]);
    report(spin_system,[pad('   Max power multiplier, Hz',60) ...
                        num2str(max(spin_system.control.pwr_levels)/(2*pi),'%.9g')]);
    report(spin_system,[pad('   Min power multiplier, Hz',60) ...
                        num2str(min(spin_system.control.pwr_levels)/(2*pi),'%.9g')]);

else

    % Complain and bomb out
    error('power levels must be specified in control.pwr_levels field.');

end

% Process offset distributions
if isfield(control,'offsets')&&isfield(control,'off_ops')
    
    % Basic type validation
    if ~iscell(control.offsets)
        error('control.offsets must be a cell array of row vectors.');
    end
    if ~iscell(control.off_ops)
        error('control.offsets must be a cell array of square matrices.');
    end
    if numel(control.offsets)~=numel(control.off_ops)
        error('control.offsets and control.off_ops must have the same size.');
    end

    % Content validation
    for n=1:numel(control.offsets)
        if (~isnumeric(control.offsets{n}))||...
           (~isreal(control.offsets{n}))||...
           (~isrow(control.offsets{n}))
            error('elements of control.offsets must be row vectors of real numbers.');
        end
        if (~isnumeric(control.off_ops{n}))||...
           (size(control.off_ops{n},1)~=size(control.off_ops{n},2))
            error('elements of control.off_ops must be square matrices.');
        end
        if size(control.off_ops{n},1)~=size(spin_system.control.operators{1},1)
            error('control.off_ops must have the same dimension as the control operators.');
        end
    end

    % Reject non-Hermitian offsets where unitarity is required
    if need_herm_gens
        check_hermiticity(control.off_ops,'offset operators');
    end

    % Absorb offset distributions
    spin_system.control.offsets=control.offsets;
    control=rmfield(control,'offsets');

    % Clean up and absorb offset operators
    spin_system.control.off_ops=clean_up(spin_system,control.off_ops,...
                                         spin_system.tols.liouv_zero);
    control=rmfield(control,'off_ops');

    % Inform the user
    report(spin_system,[pad('Number of offset channels',60) ...
                        int2str(numel(spin_system.control.offsets))]);
    for n=1:numel(spin_system.control.offsets)
        report(spin_system,[pad(['   Channel ' int2str(n) ', ensemble size'],60) ...
                           int2str(numel(spin_system.control.offsets{n}))]);
        report(spin_system,[pad(['   Channel ' int2str(n) ', min offset, Hz'],60) ...
                           num2str(min(spin_system.control.offsets{n}),'%+.9g')]);
        report(spin_system,[pad(['   Channel ' int2str(n) ', max offset, Hz'],60) ...
                           num2str(max(spin_system.control.offsets{n}),'%+.9g')]);
    end
                
else
    
    % Default is no offsets
    spin_system.control.offsets={};
    spin_system.control.off_ops={};
    
end

% Process Bloch-Siegert settings
if isfield(control,'bsiegert')
    
    % Absorb the switch
    spin_system.control.bsiegert=control.bsiegert;
    control=rmfield(control,'bsiegert');
    
    % Branch on the switch
    if spin_system.control.bsiegert
        
        % Refuse methods that use exact Hessians
        if ismember(spin_system.control.method,{'newton','goodwin'})
            error('Bloch-Siegert corrections are not available with exact-Hessian methods.');
        end
        
        % Refuse the trapezium integrator
        if strcmp(spin_system.control.integrator,'trapezium')
            error('Bloch-Siegert corrections are not available for trapezium integrator.');
        end
        
        % Get the isotope for each control channel
        ch_isotopes=spin_system.control.isotopes(spin_system.control.channels);

        % Keep the directions of the unit transverse controls
        quad_axes=cell(size(ch_isotopes));
        quad_tol=1e-6;

        % Corrected channels need waveform values to be physical nutation frequencies
        for n=1:numel(ch_isotopes)

            % Canonical transverse operators of the channel
            Lx_ch=operator(spin_system,'Lx',ch_isotopes{n});
            Ly_ch=operator(spin_system,'Ly',ch_isotopes{n});

            % Project the control operator onto the quadratures
            quad_x=hdot(Lx_ch,spin_system.control.operators{n})/hdot(Lx_ch,Lx_ch);
            quad_y=hdot(Ly_ch,spin_system.control.operators{n})/hdot(Ly_ch,Ly_ch);

            % Require a unit quadrature of the canonical operators
            resid=spin_system.control.operators{n}-quad_x*Lx_ch-quad_y*Ly_ch;
            if (norm(resid,'fro')>quad_tol*norm(Lx_ch,'fro'))||(abs(quad_x^2+quad_y^2-1)>quad_tol)
                error('with control.bsiegert, control operators must be unit quadratures of Lx and Ly on their channel isotope.');
            end

            % Squared amplitudes add only for orthogonal axes on the same carrier
            axis_xy=[quad_x;quad_y];
            quad_axes{n}=axis_xy/norm(axis_xy,2);
            for k=1:(n-1)
                if strcmp(ch_isotopes{k},ch_isotopes{n})&&...
                   (abs(dot(quad_axes{k},quad_axes{n}))>quad_tol)
                    error('Spinach:optimcon:bss_quadratures',...
                          'with control.bsiegert, controls %d and %d on %s must be orthogonal quadratures.',...
                          k,n,ch_isotopes{n});
                end
            end

        end

        % Carrier frequency of each control channel
        carrier_frq=zeros(1,numel(ch_isotopes));
        for n=1:numel(ch_isotopes)
            carrier_frq(n)=-spin(ch_isotopes{n})*spin_system.inter.magnet;
        end

        % Keep the carriers in the data structure
        spin_system.control.carrier_frq=carrier_frq;

        % Build the response operators, stored without clean-up
        spin_system.control.resp_ops=bss_ops(spin_system,ch_isotopes,carrier_frq);
        
        % Inform the user
        report(spin_system,[pad('Bloch-Siegert shifts',60) 'enabled']);
        
    else
        
        % Inform the user
        report(spin_system,[pad('Bloch-Siegert shifts',60) 'disabled']);
        
    end
    
else
    
    % Default is disabled
    spin_system.control.bsiegert=false();
    
end

% Process sequence timing
if isfield(control,'pulse_dt')

    % Input validation
    if (~isnumeric(control.pulse_dt))||(~isreal(control.pulse_dt))||...
       (~isrow(control.pulse_dt))||any(~isfinite(control.pulse_dt(:)))||...
       any(control.pulse_dt(:)<=0)
        error('control.pulse_dt must be a row vector of positive real numbers.');
    end

    % Extract timing parameters
    spin_system.control.pulse_dt=control.pulse_dt;
    spin_system.control.pulse_dur=sum(control.pulse_dt);
    spin_system.control.pulse_nsteps=numel(control.pulse_dt);
    control=rmfield(control,'pulse_dt');

    % Inform the user
    report(spin_system,[pad('Duration of the control sequence, seconds',60) ...
                        num2str(spin_system.control.pulse_dur,'%.9g')]);
    report(spin_system,[pad('Number of intervals in the control sequence',60)...
                        int2str(spin_system.control.pulse_nsteps)]);

    % Specify the number of values
    switch spin_system.control.integrator
        
        case 'rectangle'
            
            % Piecewise-constant: use one generator per step
            spin_system.control.pulse_ntpts=spin_system.control.pulse_nsteps;
        
        case 'trapezium'

            % Piecewise-linear: use left and right generators per step
            spin_system.control.pulse_ntpts=spin_system.control.pulse_nsteps+1;

        otherwise

            % Complain and bomb out
            error('unknown integrator type.');

    end

    % Inform the user
    report(spin_system,[pad('Control coefficient array length',60)...
                        int2str(spin_system.control.pulse_ntpts)]);

else

    % Complain and bomb out
    error('interval duration infomation in control.pulse_dt must be provided.');
  
end

% Process drift generators
if isfield(control,'drifts')

    % Input validation
    if ~iscell(control.drifts)
        error('control.drifts must be a cell array (over the ensemble) of cell arrays (over time) of matrices.');
    end
    for n=1:numel(control.drifts)

        % Check the container and type of each drift sequence
        if ~iscell(control.drifts{n})
            error('control.drifts must be a cell array (over ensemble) of cell arrays (over time) of matrices.');
        end
        if ~all(cellfun(@ismatrix,control.drifts{n}(:)))
            error('control.drifts must be a cell array (over ensemble) of cell arrays (over time) of matrices.');
        end

        % Check time sampling and operator dimensions
        if (numel(control.drifts{n})~=1)&&(numel(control.drifts{n})~=spin_system.control.pulse_ntpts)
            error(['need either 1 or ' int2str(spin_system.control.pulse_ntpts) ...
                   ' elements in control.drift{' int2str(n) ...
                   '}, found ' int2str(numel(control.drifts{n})) ' elements.']);
        end
        if ~all(cellfun(@(m)isequal(size(m),size(spin_system.control.operators{1})),...
                        control.drifts{n}(:)))
            error('drift generators must have the same dimension as the control operators.');
        end

    end
    if ~all(cellfun(@numel,control.drifts(:))==numel(control.drifts{1}))
        error('all time-dependent drifts must have the same number of time slices.');
    end

    % Reject non-Hermitian drifts where unitarity is required
    if need_herm_gens
        for n=1:numel(control.drifts)
            check_hermiticity(control.drifts{n},'drift generators');
        end
    end
    
    % Inform the user
    report(spin_system,[pad('Drift generator ensemble size',60) ...
                        int2str(numel(control.drifts))]);
    if isscalar(control.drifts{1})
        report(spin_system,[pad('Time-dependent drift generator',60) 'no']);
    else
        report(spin_system,[pad('Time-dependent drift generator',60) 'yes']);
    end

    % Absorb drift generators and their count
    spin_system.control.drifts=control.drifts;
    spin_system.control.ndrifts=numel(control.drifts);
    control=rmfield(control,'drifts');

else
    
    % Complain and bomb out
    error('drift generators must be supplied in control.drifts field.');

end

% Absorb the amplitude profile
if isfield(control,'amplitudes')

    % Store the profile (validated in grape_phase)
    spin_system.control.amplitudes=control.amplitudes;
    control=rmfield(control,'amplitudes');

end

% Store the optional quadrature weights in drift order
if isfield(control,'drift_weights')
    spin_system.control.drift_weights=double(control.drift_weights);
    control=rmfield(control,'drift_weights');
end

% Process freeze mask
if isfield(control,'freeze')

    % Freeze masks act on time points, waveform bases mix them
    if isfield(control,'basis')
        error('control.freeze cannot be combined with control.basis.');
    end

    % Store the mask (validated in fmaxnewton)
    spin_system.control.freeze=logical(control.freeze);
    control=rmfield(control,'freeze');

    % Make sure not everything is frozen
    if all(spin_system.control.freeze,'all')
        error('the entire waveform is frozen.');
    end
    
    % Inform the user
    report(spin_system,[pad('Freeze mask supplied',60) 'yes']);
    
else

    % Store an empty array
    spin_system.control.freeze=[];
    
    % Inform the user
    report(spin_system,[pad('Freeze mask supplied',60) 'no']);
    
end      

% Process iteration limit
if isfield(control,'max_iter')

    % Input validation
    if (~isnumeric(control.max_iter))||(~isreal(control.max_iter))||...
       (~isscalar(control.max_iter))||(mod(control.max_iter,1)~=0)||...
       (control.max_iter<0)
        error('control.max_iter must be a non-negative real integer.');
    end
    
    % Absorb the specification
    spin_system.control.max_iter=control.max_iter;
    control=rmfield(control,'max_iter');
    
else
    
    % Default is 100
    spin_system.control.max_iter=100;
    
end

% Inform the user
report(spin_system,[pad('Maximum number of iterations',60) ...
                    pad(num2str(spin_system.control.max_iter),20)]);

% HADES takes explicit problem scales instead of derivative stopping tolerances
if strcmp(spin_system.control.method,'hades')

    % Consume the stochastic search parameters
    for name={'hades_length','hades_sigma','hades_step'}

        % Absorb the field, complain if iterations need it
        key=name{1};
        if isfield(control,key)
            spin_system.control.(key)=double(control.(key));
            control=rmfield(control,key);
        elseif spin_system.control.max_iter>0
            error('control.%s is required for positive HADES iteration counts.',key);
        end

    end

else

    % Process step norm tolerance
    if isfield(control,'tol_x')

        % Input validation
        if (~isnumeric(control.tol_x))||(~isreal(control.tol_x))||...
           (~isscalar(control.tol_x))||(control.tol_x<0)
            error('control.tol_x must be a non-negative real scalar.');
        end

        % Absorb the spec
        spin_system.control.tol_x=control.tol_x;
        control=rmfield(control,'tol_x');

    else

        % Default is 0.1%
        spin_system.control.tol_x=1e-3;

    end

    % Inform the user
    report(spin_system,[pad('Termination tolerance on |delta_x|',60) ...
                        pad(num2str(spin_system.control.tol_x,'%0.8g'),20)]);

    % Process gradient norm tolerance
    if isfield(control,'tol_g')

        % Input validation
        if (~isnumeric(control.tol_g))||(~isreal(control.tol_g))||...
           (~isscalar(control.tol_g))||(control.tol_g<0)
            error('control.tol_g must be a non-negative real scalar.');
        end

        % Absorb the spec
        spin_system.control.tol_g=control.tol_g;
        control=rmfield(control,'tol_g');

    else

        % Default is 1e-6
        spin_system.control.tol_g=1e-6;

    end

    % Inform the user
    report(spin_system,[pad('Termination tolerance on |grad(x)|',60) ...
                        pad(num2str(spin_system.control.tol_g,'%0.8g'),20)]);

end

% Set up BFGS history
if ismember(spin_system.control.method,{'lbfgs','rbfgs'})
    
    % Decide history length
    if isfield(control,'n_grads')

        % Input validation
        if (~isnumeric(control.n_grads))||(~isreal(control.n_grads))||...
           (~isscalar(control.n_grads))||(mod(control.n_grads,1)~=0)||...
           (control.n_grads<2)
            error('control.n_grads must be a real integer gerater than 1.');
        end
        
        % Absorb the spec
        spin_system.control.n_grads=control.n_grads;
        control=rmfield(control,'n_grads');
        
    else
        
        % Default is 50 gradients
        spin_system.control.n_grads=50;
        
    end
    
    % Inform the user
    report(spin_system,[pad('Number of gradients in BFGS history',60) ...
                        pad(num2str(spin_system.control.n_grads),20)]);
    
end

% Process phase cycle
if isfield(control,'phase_cycle')

    % Input validation
    if (~isnumeric(control.phase_cycle))||(~isreal(control.phase_cycle))
        error('control.phase_cycle must be a real numeric array.');
    end
    if mod(numel(spin_system.control.operators),2)~=0
        error('phase cycles require an even number of control operators.');
    end
    if size(control.phase_cycle,2)~=numel(spin_system.control.operators)/2+2
        error(['each phase cycle line must have '...
               int2str(numel(spin_system.control.operators)/2+2) ' elements.']);
    end

    % Absorb phase cycle specification
    spin_system.control.phase_cycle=control.phase_cycle;
    control=rmfield(control,'phase_cycle');
    
    % Inform the user
    report(spin_system,[pad('Number of phase cycle elements',60) ...
                        int2str(size(spin_system.control.phase_cycle,1))]);
    
else
    
    % Empty array with one row
    spin_system.control.phase_cycle=zeros(1,0);
    
    % Inform the user
    report(spin_system,[pad('Number of phase cycle elements',60) '0']);
    
end

% Process basis set
if isfield(control,'basis')

    % Input validation
    if (~isnumeric(control.basis))||(~isreal(control.basis))
        error('control.basis must be a real matrix.');
    end
    if size(control.basis,2)~=spin_system.control.pulse_ntpts
        error(['the number of columns in control.basis must be ' ...
               int2str(spin_system.control.pulse_ntpts)]);
    end
    overlap_matrix=control.basis*control.basis';
    if norm(overlap_matrix-eye(size(overlap_matrix)),1)>1e-6
        error('waveform basis is not orthonormal.');
    end

    % Absorb waveform basis
    spin_system.control.basis=control.basis; 
    control=rmfield(control,'basis');

    % Inform the user
    report(spin_system,[pad('Number of waveform basis functions',60) ...
                        int2str(size(spin_system.control.basis,1))]);
                    
else

    % Empty array for the basis set
    spin_system.control.basis=[];

end

% Process keyhole schedule
if isfield(control,'keyholes')

    % Input validation
    if strcmp(spin_system.control.integrator,'trapezium')
        error('keyholes are not supported with trapezium integrator.');
    end
    if ~iscell(control.keyholes)
        error('control.keyholes must be a cell array.');
    end
    if numel(control.keyholes)~=spin_system.control.pulse_ntpts
        error(['control.keyholes must have ' ...
               int2str(spin_system.control.pulse_ntpts) ' elements.']);
    end
    for n=1:numel(control.keyholes)

        % Allow only empty slots or function handles
        if (~isempty(control.keyholes{n}))&&(~isa(control.keyholes{n},'function_handle'))
            error('non-empty elements of control.keyholes must be function handles.');
        end
        if isa(control.keyholes{n},'function_handle')

            % Probe the map on complex states of the appropriate shape
            dims=size(spin_system.control.rho_init{1});
            a=randn(dims)+1i*randn(dims);
            b=randn(dims)+1i*randn(dims);
            keyhole=control.keyholes{n};
            ka=keyhole(a); kb=keyhole(b);

            % Check idempotence and complex linearity
            if ~(norm(ka-keyhole(ka),'fro')<=1e-6*norm(a,'fro'))
                error('keyhole functions must be idempotent.');
            end
            if ~(norm(ka+kb-keyhole(a+b),'fro')<=1e-6*norm(a+b,'fro'))||...
               ~(norm(1i*ka-keyhole(1i*a),'fro')<=1e-6*norm(a,'fro'))
                error('keyhole functions must be complex-linear.');
            end

            % The backward sweep uses the same map for the adjoint action
            lhs=hdot(a,kb); rhs=hdot(ka,b);
            if ~(abs(lhs-rhs)<=1e-6*max(abs(lhs),abs(rhs)))
                error('keyhole functions must be self-adjoint.');
            end

        end

    end
    
    % Absorb keyhole schedule
    spin_system.control.keyholes=control.keyholes;
    control=rmfield(control,'keyholes');
    
    % Inform the user
    report(spin_system,[pad('Keyholes present',60) 'yes']);
    
else
    
    % Set up empty keyhole schedule
    spin_system.control.keyholes=cell(1,spin_system.control.pulse_ntpts);
    
    % Inform the user
    report(spin_system,[pad('Keyholes present',60) 'no']);
    
end

% Process penalties                
if isfield(control,'penalties')&&isfield(control,'p_weights')

    % Input validation
    if (~iscell(control.penalties))||any(~cellfun(@ischar,control.penalties(:)))
        error('control.penalties must be a cell array of character strings.');
    end
    if any(~ismember(control.penalties(:),{'none','NS','SNS','DNS','SNSA'}))
        error('elements of control.penalties can be ''none'',''NS'', ''SNS'', ''SNSA'', or ''DNS''');
    end
    if (~isnumeric(control.p_weights))||(~isreal(control.p_weights))||...
       (~isrow(control.p_weights))||any(control.p_weights(:)<0)
            error('control.p_weights must be a row vector of non-negative real numbers.');
    end
    if numel(control.p_weights)~=numel(control.penalties)
        error('control.p_weights must have one weight per entry in control.penalties.');
    end
    
    % Absorb penalties and their weights
    spin_system.control.penalties=control.penalties; control=rmfield(control,'penalties');
    spin_system.control.p_weights=control.p_weights; control=rmfield(control,'p_weights');
    
else
    
    % Default is SNS penalty
    spin_system.control.penalties={'SNS'};
    spin_system.control.p_weights=100.0;
    
end

% Inform the user
for n=1:numel(spin_system.control.penalties)
    report(spin_system,[pad(['Penalty function ' num2str(n) ', weight ' ...
                              num2str(spin_system.control.p_weights(n),'%.9g')],60)...
                              spin_system.control.penalties{n}]);
end

% Process lower and upper bounds
if isfield(control,'u_bound')&&isfield(control,'l_bound')

    % Expected waveform dimensions
    wf_dims=[spin_system.control.ncontrols spin_system.control.pulse_ntpts];

    % Input validation
    if (~isnumeric(control.u_bound))||(~isreal(control.u_bound))||...
       any(isnan(control.u_bound(:)))
        error('control.u_bound must be a real scalar or a real array, free of NaN.');
    end
    if (~isnumeric(control.l_bound))||(~isreal(control.l_bound))||...
       any(isnan(control.l_bound(:)))
        error('control.l_bound must be a real scalar or a real array, free of NaN.');
    end
    if (~isscalar(control.u_bound))&&(~isequal(size(control.u_bound),wf_dims))
        error(['control.u_bound must be a scalar or have dimensions ' int2str(wf_dims) '.']);
    end
    if (~isscalar(control.l_bound))&&(~isequal(size(control.l_bound),wf_dims))
        error(['control.l_bound must be a scalar or have dimensions ' int2str(wf_dims) '.']);
    end
    if any(control.u_bound-control.l_bound<0,'all')
        error('control.u_bound must be greater than or equal to control.l_bound.');
    end
    if ((~isscalar(control.u_bound))||(~isscalar(control.l_bound)))&&...
       ismember('SNSA',spin_system.control.penalties)
        error('array bounds are not supported with SNSA amplitude penalty.');
    end
    if ((~isscalar(control.u_bound))||(~isscalar(control.l_bound)))&&...
       isfield(spin_system.control,'amplitudes')
        error('array bounds are not supported for phase-modulated optimisations.');
    end
        
    % Absorb bounds
    spin_system.control.u_bound=control.u_bound; control=rmfield(control,'u_bound');
    spin_system.control.l_bound=control.l_bound; control=rmfield(control,'l_bound');  
    
else
    
    % Default is nominal power
    spin_system.control.u_bound=+1;
    spin_system.control.l_bound=-1;  
    
end

% Inform the user
if isscalar(spin_system.control.u_bound)
    report(spin_system,[pad('SNS penalty ceiling, fraction of power level',60) ...
                             num2str(spin_system.control.u_bound,'%+.9g')]);
else
    report(spin_system,[pad('SNS penalty ceiling, fraction of power level',60) ...
                             'array ' int2str(size(spin_system.control.u_bound)) ...
                             ', range [' num2str(min(spin_system.control.u_bound(:)),'%+.9g') ...
                             ',' num2str(max(spin_system.control.u_bound(:)),'%+.9g') ']']);
end
if isscalar(spin_system.control.l_bound)
    report(spin_system,[pad('SNS penalty floor, fraction of power level',60) ...
                             num2str(spin_system.control.l_bound,'%+.9g')]);
else
    report(spin_system,[pad('SNS penalty floor, fraction of power level',60) ...
                             'array ' int2str(size(spin_system.control.l_bound)) ...
                             ', range [' num2str(min(spin_system.control.l_bound(:)),'%+.9g') ...
                             ',' num2str(max(spin_system.control.l_bound(:)),'%+.9g') ']']);
end

% Count targets for correlated ensemble construction
if gate_mode
    target_count=numel(spin_system.control.gate_targets);
    target_kind='gate target';
else
    target_count=numel(spin_system.control.rho_init);
    target_kind='state pair';
end

% Process ensemble correlations
if isfield(control,'ens_corrs')

    % Input validation
    if (~iscell(control.ens_corrs))||(~all(cellfun(@ischar,control.ens_corrs)))
        error('control.ens_corrs must be a cell array of character strings.');
    end
    for n=1:numel(control.ens_corrs)
        if ~ismember(control.ens_corrs{n},{'rho_ens','rho_drift',...
                                           'power_drift','dist_drift'})
            error('control.ens_corrs contains an unknown ensemble correlation setting')
        end
    end
    if ismember('rho_ens',control.ens_corrs)&&(numel(control.ens_corrs)>1)
        error('rho_ens cannot be combined with other ensemble correlations.');
    end
    if ismember('rho_drift',control.ens_corrs)&&...
       (target_count~=spin_system.control.ndrifts)
        error('rho_drift correlation needs one %s per drift.',target_kind);
    end
    if ismember('power_drift',control.ens_corrs)&&...
       (numel(spin_system.control.pwr_levels)~=spin_system.control.ndrifts)
        error('power_drift correlation needs one power level per drift.');
    end

    % Check the size of the drift-linked distortion ensemble
    if ismember('dist_drift',control.ens_corrs)&&...
       (size(spin_system.control.distortion,1)~=spin_system.control.ndrifts)
        error('dist_drift correlation needs one distortion row per drift.');
    end

    % Absorb ensemble correlations
    spin_system.control.ens_corrs=control.ens_corrs;
    control=rmfield(control,'ens_corrs');

else

    % No ensemble correlations
    spin_system.control.ens_corrs={};

end

% Inform the user
for n=1:numel(spin_system.control.ens_corrs)
    report(spin_system,[pad('Ensemble correlation',60) ...
                        spin_system.control.ens_corrs{n}]);
end

% Process ensemble budget
if isfield(control,'budget')

    % Input validation
    if (~isnumeric(control.budget))||(~isreal(control.budget))||...
       (~isscalar(control.budget))||isnan(control.budget)||(control.budget<=0)
        error('control.budget must be a positive real scalar.');
    end
    if isfinite(control.budget)&&(control.budget>1)&&(mod(control.budget,1)~=0)
        error('a control.budget above one must be an integer member count.');
    end

    % Absorb ensemble budget
    spin_system.control.budget=control.budget;
    control=rmfield(control,'budget');

else

    % Default is all ensemble members
    spin_system.control.budget=Inf;

end

% Inform the user
if isfinite(spin_system.control.budget)
    if spin_system.control.budget>1
        report(spin_system,[pad('Ensemble budget',60) ...
                            num2str(spin_system.control.budget,'%.9g')]);
    else
        report(spin_system,[pad('Ensemble budget fraction',60) ...
                            num2str(spin_system.control.budget,'%.9g')]);
    end
else
    report(spin_system,[pad('Ensemble budget',60) 'all']);
end

% Plotting options
if isfield(control,'plotting')

    % Input validation
    if (~iscell(control.plotting))||any(~cellfun(@ischar,control.plotting(:)))
        error('control.plotting must be a cell array of character strings.');
    end
    if any(~ismember(control.plotting(:),{'xy_controls','phi_controls','trajectory'...
                                          'amp_controls','frq_controls','correlation_order',...
                                          'coherence_order','local_each_spin',...
                                          'total_each_spin','level_populations',...
                                          'robustness','spectrogram','time_by_slice'}))
        error('unrecognised element encountered in control.plotting');
    end

    % Absorb the specification
    spin_system.control.plotting=control.plotting;
    control=rmfield(control,'plotting');
    
else
    
    % Default is no plotting
    spin_system.control.plotting={};
    
end

% Distortion before plotting
if isfield(control,'distplot')

    % Input validation
    if (~iscell(control.distplot))||...
        any(~cellfun(@(x)isa(x,'function_handle'),control.distplot(:)))
        error('control.distplot must be a cell array of function handles.');
    end
    
    % Absorb the specification
    spin_system.control.distplot=control.distplot;
    control=rmfield(control,'distplot');
    
else
    
    % Plot ideal waveform by default
    spin_system.control.distplot={};
    
end

% Process trajectory options
if isfield(control,'traj_opts')

    % Input validation
    if (~iscell(control.traj_opts))||any(~cellfun(@ischar,control.traj_opts(:)))
        error('control.traj_opts must be a cell array of character strings.');
    end
    if any(~ismember(control.traj_opts(:),{'average'}))
        error('unrecognised element encountered in control.traj_opts');
    end
   
    % Absorb the specification
    spin_system.control.traj_opts=control.traj_opts;
    control=rmfield(control,'traj_opts');
    
else
    
    % Default is no sum
    spin_system.control.traj_opts={};
    
end

% Process trajectory penalty operators
if isfield(control,'traj_pen')

    % Input validation
    if (~iscell(control.traj_pen))||isempty(control.traj_pen)
        error('control.traj_pen must be a non-empty cell array.');
    end
    for n=1:numel(control.traj_pen)
        switch spin_system.bas.formalism
            case {'sphten-liouv','zeeman-liouv'}
                if (~isnumeric(control.traj_pen{n}))||(~iscolumn(control.traj_pen{n}))||...
                   (numel(control.traj_pen{n})~=numel(spin_system.control.rho_init{1}))
                    error('control.traj_pen must be a cell array of state-sized column vectors.');
                end
            case {'zeeman-hilb','zeeman-wavef'}
                if (~isnumeric(control.traj_pen{n}))||(~ismatrix(control.traj_pen{n}))||...
                   (size(control.traj_pen{n},1)~=size(control.traj_pen{n},2))||...
                   (size(control.traj_pen{n},1)~=size(spin_system.control.rho_init{1},1))
                    error('control.traj_pen must be a cell array of square matrices of the drift dimension.');
                end
            otherwise
                error('unrecognised formalism specification.');
        end
    end
    if ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-wavef'})
        check_hermiticity(control.traj_pen,'trajectory penalty operators');
    end
    if ismember(spin_system.control.method,{'newton','goodwin'})
        error('trajectory penalties are not available with Hessian-based methods.');
    end
    if spin_system.control.steady
        error('trajectory penalties are not available with stroboscopic steady states.');
    end
    if ~isempty(spin_system.control.phase_cycle)
        error('trajectory penalties are not available with phase cycles.');
    end

    % Absorb the specification
    spin_system.control.traj_pen=control.traj_pen;
    control=rmfield(control,'traj_pen');

else

    % Default is no trajectory penalty
    spin_system.control.traj_pen={};

end

% Inform the user
report(spin_system,[pad('Trajectory penalty operators',60) ...
                    int2str(numel(spin_system.control.traj_pen))]);

% Process fidelity time weighting
if isfield(control,'fid_type')

    % Input validation
    if (~ischar(control.fid_type))||(~ismember(control.fid_type,{'terminal','average'}))
        error('control.fid_type can be ''terminal'' or ''average''.');
    end
    if strcmp(control.fid_type,'average')&&ismember(spin_system.control.method,{'newton','goodwin'})
        error('time-averaged fidelity is not available with Hessian-based methods.');
    end
    if strcmp(control.fid_type,'average')&&spin_system.control.steady
        error('time-averaged fidelity is not available with stroboscopic steady states.');
    end

    % Absorb the specification
    spin_system.control.fid_type=control.fid_type;
    control=rmfield(control,'fid_type');

else

    % Default is the fidelity at the last node
    spin_system.control.fid_type='terminal';

end

% Inform the user
switch spin_system.control.fid_type
    case 'terminal'
        report(spin_system,[pad('Fidelity timing',60) 'endpoint']);
    case 'average'
        report(spin_system,[pad('Fidelity timing',60) 'average']);
end

% Process checkpoint file
if isfield(control,'checkpoint')

    % Input validation
    if ~ischar(control.checkpoint)
        error('control.checkpoint must be a character string.');
    end
    
    % Store checkpoint file name
    spin_system.control.checkpoint=control.checkpoint;
    control=rmfield(control,'checkpoint');
    
    % Inform the user
    report(spin_system,[pad('Checkpoint file name (scratch directory)',60) ...
                        spin_system.control.checkpoint]);
                    
end

% Process video file name
if (~isempty(spin_system.control.plotting))&&...
     isfield(control,'video_file')

    % Input validation
    if ~ischar(control.video_file)
        error('control.video_file must be a character string.');
    end

    % A HADES frame must contain a plotted diagnostic, not just a trajectory request
    if strcmp(spin_system.control.method,'hades')&&...
       isempty(setdiff(spin_system.control.plotting,{'trajectory','time_by_slice'}))
        error('HADES video_file requires at least one diagnostic plot panel.');
    end

    % Absorb the video file name
    spin_system.control.video_file=control.video_file;
    control=rmfield(control,'video_file');
    
    % Inform the user
    report(spin_system,[pad('Video file name',60) ...
                        spin_system.control.video_file]);
                 
end

% In Liouville space, warn about non-Hermitian controls
if ~all(cellfun(@ishermitian,spin_system.control.operators))
    report(spin_system,'WARNING: not all control operators are Hermitian');
end

% Warn that plotting is expensive
if ~isempty(spin_system.control.plotting)
    report(spin_system,'WARNING: diagnostic plots are computationally expensive');
end

% Warn that StStSt ignores the initial condition
if spin_system.control.steady
    report(spin_system,'WARNING: stroboscopic steady state mode, rho_init ignored.');
end

% Internal parameters that users do not need to know about
spin_system.control.ls_c1=1e-2;                        % Line search: sufficient decrease condition
spin_system.control.ls_c2=0.9;                         % Line search: curvature condition on grad
spin_system.control.ls_tau1=3;                         % Line search: bracket expansion factor
spin_system.control.ls_tau2=0.1;                       % Line search: left section contraction
spin_system.control.ls_tau3=0.5;                       % Line search: right section contraction
spin_system.control.reg_max_iter=2500;                 % RFO: max regularisation iterations
spin_system.control.reg_alpha=1;                       % RFO: initial scaling factor
spin_system.control.reg_phi=0.5;                       % RFO: conditioning multiplier
spin_system.control.reg_max_cond=eps()^(-1/3)/(2*pi);  % RFO: max condition number

% HADES parameters from Lindale et al., arXiv:2612.01801, and the accompanying SPINFORGE code
if strcmp(spin_system.control.method,'hades')&&(spin_system.control.max_iter>0)

    % Internal constants with their sources
    spin_system.control.hades_fraction=0.2;                                   % Paper, Section 2.4
    spin_system.control.hades_beta1=0.1^(1/spin_system.control.hades_length); % Paper, Section 4.2
    spin_system.control.hades_beta2=0.99;                                     % Paper, Section 4.2
    spin_system.control.hades_eps=1e-8;                                       % SPINFORGE ADAM denominator floor
    spin_system.control.hades_rmin=1e-8;                                      % SPINFORGE curvature deadband
    spin_system.control.hades_target=0.5;                                     % Paper, Equation 6
    spin_system.control.hades_rate=0.1;                                       % Paper, Equation 6
    spin_system.control.hades_shrink=0.95;                                    % Paper, convex curvature
    spin_system.control.hades_log_bounds=[-log(2) log(1.2)];                  % SPINFORGE logarithmic update bounds
    spin_system.control.hades_step_bounds=[0.01 100];                         % SPINFORGE, relative to initial step
    spin_system.control.hades_trials=6;                                       % SPINFORGE, first trial plus five
    spin_system.control.hades_window=100;                                     % SPINFORGE minimum monitor window
    spin_system.control.hades_gain=0.01;                                      % SPINFORGE, one percent of total gain

end

% Accept pulse sequence parameters
if isfield(control,'parameters')
    spin_system.control.parameters=control.parameters;
    control=rmfield(control,'parameters');
    report(spin_system,'control.parameters received without parsing.');
end

% Consume physical gamma-group identifiers before checking for extra fields
if isfield(control,'gamma_groups')

    % Grouping requires terminal squared overlap and first derivatives
    if ~strcmp(spin_system.control.fidelity,'square')||...
       ~ismember(spin_system.control.method,{'lbfgs','rbfgs'})||...
       ~strcmp(spin_system.control.fid_type,'terminal')
        error('gamma_groups requires terminal square fidelity and a first-derivative method.');
    end

    % Exclude trajectory penalties from the grouped objective
    if ~isempty(spin_system.control.traj_pen)
        error('Spinach:optimcon:gammaTrajectoryPenalty',...
              'gamma_groups does not support trajectory penalties.');
    end

    % Number the distinct drift labels consecutively
    [~,~,spin_system.control.gamma_groups]=unique(control.gamma_groups);
    control=rmfield(control,'gamma_groups');

end

% Build the ensemble case catalog
[spin_system.control.catalog,...
 spin_system.control.ens_sizes,...
 case_weights]=ens_catalog(spin_system.control);
n_cases=size(spin_system.control.catalog,1);

% Match the state pairs or gate targets to the correlated ensemble
if ismember('rho_ens',spin_system.control.ens_corrs)&&...
   (target_count~=prod(spin_system.control.ens_sizes(2:end)))
    error('rho_ens correlation needs one %s per ensemble member.',target_kind);
end

% Compile quadrature weights on the catalogue actually selected by the budget
catalog=spin_system.control.catalog;
if isfield(control,'ens_weights')

    % Evaluate the user map on the compiled catalogue
    weights=control.ens_weights(catalog);
    control=rmfield(control,'ens_weights');

    % Input validation
    if (~isnumeric(weights))||(~isreal(weights))||(~isequal(size(weights),[n_cases 1]))||...
       any(~isfinite(weights))||any(weights<0)||(~any(weights>0))||(~isfinite(sum(double(weights))))
        error('control.ens_weights must return a nonnegative finite column with positive finite total mass.');
    end

    % Absorb the weights
    weights=double(weights);

elseif isfield(spin_system.control,'drift_weights')

    % Use the drift quadrature in the same reduction as catalogue maps
    weights=case_weights;

else

    % Default is uniform weights
    weights=ones(n_cases,1);

end
spin_system.control.ens_weights=weights;

% Compile the disjoint training groups and the fixed validation selection
if strcmp(spin_system.control.method,'hades')

    % Group zero is reserved for cases excluded from all training batches
    if isfield(control,'hades_groups')

        % Evaluate the user map on the compiled catalogue
        groups=control.hades_groups(catalog);
        control=rmfield(control,'hades_groups');

        % Input validation
        if (~isnumeric(groups))||(~isreal(groups))||(~isequal(size(groups),[n_cases 1]))||...
           any(~isfinite(groups))||any(groups<0)||any(groups~=fix(groups))
            error('control.hades_groups must return a column of nonnegative finite integers.');
        end

    else

        % Default is a single training group
        groups=ones(n_cases,1);

    end

    % Make sure there is something to train on
    if ~any((groups>0)&(weights>0))
        error('control.hades_groups has no training group with positive mass.');
    end
    spin_system.control.hades_groups=groups;

    % Evaluate the monitor on the same support at every check
    if isfield(control,'hades_check')

        % Evaluate the user map on the compiled catalogue
        check=control.hades_check(catalog);
        control=rmfield(control,'hades_check');

        % Input validation
        if (~islogical(check))||(~isequal(size(check),[n_cases 1]))||(~any(check&(weights>0)))
            error('control.hades_check must return a logical column selecting positive mass.');
        end

    else

        % Default is the whole ensemble
        check=true(n_cases,1);

    end
    spin_system.control.hades_check=check;

end

% Catch unparsed fields
unparsed=fieldnames(control);
if ~isempty(unparsed)
    for n=1:numel(unparsed)
        report(spin_system,['ERROR: unrecognised or mismatched option - ' unparsed{n}]);
    end
    error('there are problems with the control structure.');
end

% Index each retained row by gamma group and all non-drift coordinates
if isfield(spin_system.control,'gamma_groups')
    group_catalogue=spin_system.control.catalog;
    group_catalogue(:,2)=spin_system.control.gamma_groups(group_catalogue(:,2));
    [~,~,spin_system.control.gamma_groups]=unique(group_catalogue,'rows');
end

% Report the weighted full-ensemble size
report(spin_system,[pad('Ensemble cases per objective evaluation',60) ...
                    int2str(nnz(weights))]);

% Report the parallel load balance ceiling
nworkers=poolsize;
if nworkers>0
    balance=n_cases/(nworkers*ceil(n_cases/nworkers));
    report(spin_system,[pad('Parallel pool size, workers',60) ...
                        int2str(nworkers)]);
    report(spin_system,[pad('Full catalogue count-only efficiency ceiling',60) ...
                        num2str(balance,'%.3f')]);
end

% Record the names of the worker-resident invariants
frozen_fields={'drifts','operators','off_ops','cc_comm','cc_comm_idx','resp_ops'};
spin_system.control.frozen_fields=frozen_fields(isfield(spin_system.control,frozen_fields));

% Assign ensemble cases to workers in blocks that are contiguous in the drift generator index
[~,order]=sortrows(spin_system.control.catalog,2);
nblocks=max(nworkers,1);
block_sizes=diff(round(linspace(0,n_cases,nblocks+1)));

% Spread each training group across workers without redistributing any live drifts
if strcmp(spin_system.control.method,'hades')

    % Report the group occupancy rather than interpreting the full grid as a batch
    training=(weights>0)&(groups>0);
    [~,~,group_ids]=unique(groups(training));
    counts=accumarray(group_ids,1);
    report(spin_system,sprintf('HADES: %d groups, %d to %d cases/group, %d to %d maximum cases/worker.',...
                               numel(counts),min(counts),max(counts),...
                               ceil(min(counts)/nblocks),ceil(max(counts)/nblocks)));

    % A single full group already has the ordinary drift-sorted assignment
    if (nblocks>1)&&((~isscalar(counts))||(~all(training)))

        % Sort the cases by training group, massless cases in their own stratum
        [~,~,strata]=unique(groups);
        strata(weights==0)=0;
        [strata,perm]=sort(strata(order));
        order=order(perm);

        % Rank each case within its stratum
        edges=[0;find(diff(strata));n_cases];
        counts=diff(edges);
        ranks=(1:n_cases)'-repelem(edges(1:end-1),counts);

        % Deal each stratum evenly across the workers
        owners=1+mod(ceil(nblocks*(ranks-0.5)./repelem(counts,counts))-1+repelem(cumsum(counts<nblocks),counts),nblocks);
        [owners,perm]=sort(owners);
        order=order(perm);
        block_sizes=accumarray(owners,1,[nblocks 1])';

    end

end
spin_system.control.worker_cases=mat2cell(order',1,block_sizes)';

% Record the pool identity, zero when there is no pool
pool=gcp('nocreate'); spin_system.control.pool_id=0;
if nworkers>0
    if ~pool.SpmdEnabled
        error('ensemble() runs spmd blocks: the parallel pool must have SpmdEnabled set to true.');
    end
    spin_system.control.pool_id=pool.ID;
end

% Publish the common frozen problem once
common=spin_system; common.control=rmfield(common.control,'drifts');
spin_system.control.invariants=parallel.pool.Constant(common);

% Publish the drift generators, each worker getting only its block's
if nworkers>0

    % Allocate one drift selection per worker
    drift_slices=Composite(nworkers);
    for w=1:nworkers

        % Keep only the drifts required by this worker
        needed=unique(spin_system.control.catalog(spin_system.control.worker_cases{w},2));
        slice=cell(size(spin_system.control.drifts)); slice(needed)=spin_system.control.drifts(needed);
        drift_slices{w}=slice;

    end
    spin_system.control.drift_slices=parallel.pool.Constant(drift_slices);

else

    % Use all drifts in serial execution
    spin_system.control.drift_slices=parallel.pool.Constant(spin_system.control.drifts);

end

% Keep heavy invariants off the per-evaluation communication path
spin_system.control=rmfield(spin_system.control,spin_system.control.frozen_fields);

end

% Refuses a set of generators when any of them is not Hermitian
function check_hermiticity(generators,generator_kind)

% Over the supplied generators
for n=1:numel(generators)

    % Get pertinent norms
    norm_a=cheap_norm(generators{n}-generators{n}');
    norm_b=cheap_norm(generators{n});

    % Check the norms
    if norm_a>1e-10*norm_b
        error(['all ' generator_kind ' must be Hermitian in zeeman-hilb '...
               'and zeeman-wavef formalisms, and under '...
               'control.method=''goodwin''.']);
    end

end

end

% Consistency enforcement
function grumble(spin_system,control)
if ~isstruct(spin_system)
    error('spin_system must be a Spinach data structure.');
end
if ~isstruct(control)
    error('control must be a structure.');
end
if isfield(control,'fidelity')&&(~ischar(control.fidelity))
    error('control.fidelity must be a character string.');
end
if isfield(control,'dead_time')
    if (~isnumeric(control.dead_time))||(~isreal(control.dead_time))||...
       (~isscalar(control.dead_time))||(control.dead_time<0)
        error('control.dead_time must be a non-negative real number.');
    elseif isfield(control,'gate_targets')&&(control.dead_time~=0)
        error('Spinach:optimcon:gate_dead_time',...
              'control.dead_time must be zero for gate targets.');
    end
end
if isfield(control,'bsiegert')
    if (~islogical(control.bsiegert))||(~isscalar(control.bsiegert))
        error('control.bsiegert must be a logical scalar.');
    elseif isfield(control,'gate_targets')&&control.bsiegert
        error('Spinach:optimcon:gate_bsiegert',...
              'control.bsiegert must be false for gate targets.');
    end
end
if isfield(control,'gate_targets')
    if isfield(control,'fidelity')&&(~strcmp(control.fidelity,'square'))
        error('control.fidelity must be square for gate targets.');
    end
    forbidden={'rho_init','rho_targ','phase_cycle','keyholes','traj_pen',...
               'traj_opts','prefix','suffix','steady','fid_type','plotting',...
               'gamma_groups'};
    for k=1:numel(forbidden)
        if isfield(control,forbidden{k})
            error('control.%s cannot be used with control.gate_targets.',...
                  forbidden{k});
        end
    end
    if (~iscell(control.gate_targets))||isempty(control.gate_targets)||...
       (~isvector(control.gate_targets))
        error(['control.gate_targets must be a nonempty cell vector '...
               'of unitary matrices.']);
    end
else
    if ~isfield(control,'rho_init')
        error('initial states must be supplied in control.rho_init field.');
    end
    if ~isfield(control,'rho_targ')
        error('target states must be supplied in control.rho_targ field.');
    end
    state_fields={'rho_init','rho_targ'};
    for k=1:numel(state_fields)
        states=control.(state_fields{k});
        switch spin_system.bas.formalism
            case 'zeeman-hilb'
                if (~iscell(states))||...
                   any(~cellfun(@(x)isnumeric(x)&&ismatrix(x)&&...
                                    (size(x,1)==size(x,2)),states(:)))
                    error('control.%s must be a cell array of square matrices.',...
                          state_fields{k});
                end
            case {'sphten-liouv','zeeman-liouv','zeeman-wavef'}
                if (~iscell(states))||...
                   any(~cellfun(@(x)isnumeric(x)&&iscolumn(x),states(:)))
                    error('control.%s must be a cell array of column vectors.',...
                          state_fields{k});
                end
            otherwise
                error('unrecognised formalism specification.');
        end
    end
    if numel(control.rho_targ)~=numel(control.rho_init)
        error(['control.rho_init and control.rho_targ must contain '...
               'equal numbers of states.']);
    end
end
if isfield(control,'drift_weights')
    if isfield(control,'ens_weights')
        error('specify either drift_weights or ens_weights, not both.');
    end
    weights=control.drift_weights;
    if (~isfield(control,'drifts'))||(~isnumeric(weights))||...
       (~iscolumn(weights))||(~isreal(weights))||...
       (numel(weights)~=numel(control.drifts))||...
       any(~isfinite(weights))||any(weights<0)
        error('Spinach:optimcon:badDriftWeights',...
              ['control.drift_weights must be a column of finite '...
               'non-negative real weights, one per drift.']);
    end
end
if isfield(control,'gamma_groups')&&isfield(control,'drifts')
    groups=control.gamma_groups;
    if (~isnumeric(groups))||(~isreal(groups))||(~isrow(groups))||...
       (numel(groups)~=numel(control.drifts))||any(~isfinite(groups))||...
       any(groups<1)||any(mod(groups,1)~=0)
        error(['control.gamma_groups must be a row of positive integer '...
               'labels, one per drift.']);
    end
end
for name={'ens_weights','hades_groups','hades_check'}
    key=name{1};
    if isfield(control,key)&&(~isa(control.(key),'function_handle'))
        error('control.%s must be a catalogue map function handle.',key);
    end
end
if isfield(control,'method')&&isequal(control.method,'hades')
    if any(isfield(control,{'tol_x','tol_g','n_grads'}))
        error('tol_x, tol_g, and n_grads are not HADES parameters; use max_iter and the fixed monitor.');
    end
    for name={'hades_length','hades_step','hades_sigma'}
        key=name{1};
        if isfield(control,key)
            value=control.(key);
            if (~isnumeric(value))||(~isreal(value))||(~isscalar(value))||(~isfinite(value))||(value<=0)
                error('control.%s must be a finite positive real scalar.',key);
            end
        end
    end
    if isfield(control,'hades_length')&&(control.hades_length~=fix(control.hades_length))
        error('control.hades_length must be a positive integer.');
    end
elseif any(isfield(control,{'hades_length','hades_sigma','hades_step','hades_groups','hades_check'}))
    error('hades_length, hades_sigma, hades_step, hades_groups, and hades_check require method hades.');
end
if isfield(control,'method')&&ismember(control.method,{'newton','goodwin'})&&...
   isfield(control,'keyholes')&&iscell(control.keyholes)&&...
   ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv','zeeman-wavef'})&&...
   any(~cellfun(@isempty,control.keyholes(:)))
    error('Liouville and wavefunction keyholes with Newton/Goodwin Hessians are not implemented.');
end
end

% Whenever anyone accuses some person of being 'unfeeling' he means that
% that person is just. He means that that person has no causeless emotions
% and will not grant him a feeling which he does not deserve [...] justice
% is the opposite of charity.
%
% Ayn Rand, "Atlas Shrugged"

