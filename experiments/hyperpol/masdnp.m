% Magic angle spinning DNP simulation returning the rotor- and
% powder-averaged enhancement. This function takes a lot
% of inspiration from the code donated by Fred Mentink, please ci-
% te Fred's papers if you are using it. Syntax:
%
%                dnp=masdnp(spin_system,parameters)
%
% Parameters:
%
%     parameters.spins     -  the spins to microwave
%
%     parameters.rate      -  spinning rate, Hz
% 
%     parameters.axis      -  spinning axis direction vector.
%
%     parameters.max_rank  -  rotor discretisation grid rank
%
%     parameters.mw_pwr    -  microwave power, rad/s
%
%     parameters.mw_frq    -  microwave frequency, Hz
%
%     parameters.mw_time   -  microwave irradiation time before
%                             rotor averaging, seconds
%
%     parameters.grid      -  the name of the spherical avera-
%                             ging grid
%
%     parameters.coil      -  detection state
%
%     parameters.verbose   -  set this to 1 to enable diag-
%                             nostic output (default: 0)
%
% Outputs:
%
%     dnp - dimensionless ratio of the rotor-averaged signal
%           to its thermal equilibrium value, averaged over
%           powder orientations
%
% Note: before assuming steady state, increase parameters.mw_time
%       until the enhancement converges independently of grid
%       refinement. The function does not check this.
%
% Note: increase the rotor rank and the spherical grid size until
%       the answer stops changing. You will likely need huge values
%       for both parameters.
%
% Note: this function must be called directly, without a context
%       wrapper.
%
% ilya.kuprov@weizmann.ac.il
% fmentink@magnet.fsu.edu
%
% <https://spindynamics.org/wiki/index.php?title=masdnp.m>

function dnp=masdnp(spin_system,parameters)

% Default diagnostic output
if ~isfield(parameters,'verbose'), parameters.verbose=0; end

% Check consistency
grumble(spin_system,parameters);

% Convert microwave frequency into offset
parameters.offset=parameters.mw_frq-spin_system.inter.magnet*spin(parameters.spins{1})/(2*pi);

% Microwave operator
Hmw=(operator(spin_system,'L+',parameters.spins{1})+...
     operator(spin_system,'L-',parameters.spins{1}))/2;
 
% Relaxation superoperator
R=relaxation(spin_system);

% Thermal equilibrium state
rho_eq=equilibrium(spin_system,hamiltonian(assume(spin_system,'labframe'),'left'));

% Get the averaging grid
sph_grid=load([spin_system.sys.root_dir filesep 'kernel' filesep 'grids' ...
                                        filesep parameters.grid '.mat']);

% Shut up and inform the user
report(spin_system,['powder average being computed over ' ...
                    num2str(numel(sph_grid.weights)) ' orientations.']);
if ~parameters.verbose
    report(spin_system,'pulse sequence silenced to avoid excessive output.');
    spin_system.sys.output='hush';
end

% Rotor frame stacks without rotating frames
parameters.masframe='rotor'; parameters.rframes={};

% Get the answer going
dnp=0;

% Loop over the grid weights
parfor n=1:numel(sph_grid.weights) %#ok<*PFBNS>
    
    % Set the current orientation
    localpar=parameters;
    localpar.orientation=[sph_grid.alphas(n) ...
                          sph_grid.betas(n)  ...
                          sph_grid.gammas(n)];      
    
    % Rotor stack generation
    H=rotor_stack(spin_system,localpar,'esr');
    nsteps=numel(H);

    % Compute the slice frequency without saturating integer counters
    if isinteger(localpar.rate)
        slice_rate=count_product(localpar.rate,nsteps);
        dt=1/slice_rate;
        rate=slice_rate/nsteps;
    else
        rate=localpar.rate;
        dt=1/(nsteps*rate);
    end
    
    % Separate complete revolutions from the remaining rotor slices
    if isinteger(localpar.mw_time)
        cycles=count_product(localpar.mw_time,rate);
    else
        cycles=localpar.mw_time*rate;
    end
    periods=floor(cycles);
    slices=(cycles-periods)*nsteps;
    delay=(slices-floor(slices))*dt;

    % Apply the ordered period propagator an integer number of times
    rho_st=rho_eq;
    if periods>0

        % Integrate one rotor period
        P=speye(size(H{1}));
        for k=1:nsteps
            P=propagator(spin_system,H{k}+localpar.mw_pwr*Hmw+1i*R,dt)*P;
        end
        rho_st=(P^periods)*rho_st;

    end

    % Advance to the slice containing the first sample
    for k=1:floor(slices)
        rho_st=step(spin_system,H{k}+localpar.mw_pwr*Hmw+1i*R,rho_st,dt);
    end

    % Start the readout stack at the current rotor interval
    H=circshift(H,-floor(slices));

    % Sample the left endpoint of each rotor interval
    rho=zeros([numel(rho_eq) nsteps],'like',1i); rho(:,1)=rho_st;
    for k=2:nsteps
        rho(:,k)=step(spin_system,H{k-1}+localpar.mw_pwr*Hmw+1i*R,rho(:,k-1),dt);
    end

    % Enhancement factor
    Hz_eq=localpar.coil'*rho_eq;

    % Account for an irradiation time between rotor grid points
    if delay>0

        % Propagate from the left endpoints to the sampling times
        for k=1:nsteps
            rho(:,k)=step(spin_system,H{k}+localpar.mw_pwr*Hmw+1i*R,rho(:,k),delay);
        end

    end

    % Average the projected samples over a rotor period
    Hz_dnp=mean(localpar.coil'*rho);
    dnp=dnp+sph_grid.weights(n)*Hz_dnp/Hz_eq;
    
end
        
end

% Sum equal increments by binary doubling without integer rounding
function total=count_product(count,increment)

% Each bit represents a block of twice as many increments
total=zeros(1,'like',increment);
while count>0
    if bitget(count,1), total=total+increment; end
    count=bitshift(count,-1);
    increment=increment+increment;
end

end

% Consistency enforcement
function grumble(spin_system,parameters)
if ~ismember(spin_system.bas.formalism,{'zeeman-liouv','sphten-liouv'})
    error('this function is only available in Liouville space.');
end
if ~isfield(parameters,'max_rank')
    error('parameters.max_rank subfield must be present.');
elseif (~isnumeric(parameters.max_rank))||(~isreal(parameters.max_rank))||...
       (mod(parameters.max_rank,1)~=0)||(parameters.max_rank<0)
    error('parameters.max_rank must be a positive real integer.');
end
if ~isfield(parameters,'rate')
    error('parameters.rate subfield must be present.');
elseif (~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
       (~isscalar(parameters.rate))||(~isfinite(parameters.rate))||...
       (parameters.rate<=0)
    error('parameters.rate must be a positive real scalar.');
end
if ~isfield(parameters,'axis')
    error('parameters.axis subfield must be present.');
elseif (~isnumeric(parameters.axis))||(~isreal(parameters.axis))||...
       (~isrow(parameters.axis))||(numel(parameters.axis)~=3)
    error('parameters.axis must be a row vector of three real numbers.');
end
if ~isfield(parameters,'spins')
    error('parameters.spins variable must be specified.');
elseif isempty(parameters.spins)
    error('parameters.spins variable cannot be empty.');
elseif ~iscell(parameters.spins)
    error('parameters.spins variable must be a cell array.');
elseif ~all(cellfun(@ischar,parameters.spins))
    error('all elements of parameters.spins cell array must be strings.');
elseif any(~ismember(parameters.spins,spin_system.comp.isotopes))
    error('parameters.spins refers to a spin that is not present in the system.');
end
if ~isfield(parameters,'grid')
    error('spherical averaging grid must be specified in parameters.grid variable.');
elseif isempty(parameters.grid)
    error('parameters.grid variable cannot be empty.');
elseif ~ischar(parameters.grid)
    error('parameters.grid variable must be a character string.');
end
if ~isfield(parameters,'coil')
    error('detection state must be specified in parameters.coil variable.');
end
if ~isfield(parameters,'mw_pwr')
    error('microwave power must be specified in parameters.mw_pwr field.');
end
if (~isnumeric(parameters.mw_pwr))||(~isreal(parameters.mw_pwr))||...
   (numel(parameters.mw_pwr)~=1)||(parameters.mw_pwr<0)
    error('parameters.mw_pwr must be a non-negative real scalar.');
end
if ~isfield(parameters,'mw_frq')
    error('microwave frequency must be specified in parameters.mw_frq field.');
end
if (~isnumeric(parameters.mw_frq))||(~isreal(parameters.mw_frq))||...
   (numel(parameters.mw_frq)~=1)
    error('parameters.mw_frq must be a real scalar.');
end
if ~isfield(parameters,'mw_time')
    error('microwaving time must be specified in parameters.mw_time field.');
end
if (~isnumeric(parameters.mw_time))||(~isreal(parameters.mw_time))||...
   (~isscalar(parameters.mw_time))||(~isfinite(parameters.mw_time))||...
   (parameters.mw_time<0)
    error('parameters.mw_time must be a finite non-negative real scalar.');
end
if (~isnumeric(parameters.verbose))||(~isreal(parameters.verbose))||...
   (numel(parameters.verbose)~=1)
    error('parameters.verbose must be a real scalar.');
end
end

% If you have a garden and a library, you have 
% everything you need. 
%
% Marcus Tullius Cicero

