% Slow passage detection - calculates spectrum values at the user-
% specified frequency positions. Two experiments are available:
%
%    linear     - the Fourier transform of the Liouville - von Neumann
%                 equation, giving the linear response to the initial
%                 state. The biggest advantage over the fid+fft style
%                 detection is easy parallelization and the possibi-
%                 lity of getting spectrum values at specific frequ-
%                 encies without recalculating the entire free in-
%                 duction decay.
%
%    saturated  - the steady state under continuous irradiation of
%                 the specified strength, computed at each offset
%                 of the irradiated spins; see Gupta, Dzikovski,
%                 and Freed, doi:10.1007/s00723-021-01390-7
%
% Syntax:
%
%         spectrum=slowpass(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.sweep         vector with two elements giving
%                             the spectrum frequency extents
%                             in Hz
%
%    parameters.npoints       number of points in the spectrum
%
%    parameters.coil          detection state
%
%    parameters.mode          'linear' (default) or 'saturated'
%
%    parameters.rho0          initial state, linear mode only
%
%    parameters.spins         cell array with the irradiated
%                             isotope, saturated mode only
%
%    parameters.irr_powers    irradiation nutation frequency
%                             in Hz, saturated mode only
%
%    H  - Hamiltonian matrix, received from context function
%
%    R  - relaxation superoperator, received from context function
%
%    K  - kinetics superoperator, received from context function
%
% Outputs:
%
%    spectrum  - linear mode: the spectrum of the system with the
%                specified starting state detected on the specified
%                coil state within the frequency interval requested,
%                in the unnormalised FFT amplitude convention; satu-
%                rated mode: steady state expectation value of the
%                coil state at each offset frequency, unscaled
%
% Note: in linear mode, relaxation must be present in the system
%       dynamics, or the matrix inversion operation would fail to
%       converge. The relaxation matrix R must *not* be thermalized.
%
% Note: in linear mode, Liouville-space identity components are ex-
%       cluded only when the identity sector is decoupled from spin
%       order in both directions, to within tols.liouv_zero. Its
%       resolvent block is shifted by 1 inverse second to remove
%       stationary poles; the spin-order block is unchanged. Spa-
%       tial contexts supply parameters.spc_dim for the space-ti-
%       mes-spin embedding. Coupled identity sectors, including
%       selective reactions, and wavefunction inputs retain their
%       original resolvent.
%
% Note: in saturated mode, the relaxation matrix R must be therma-
%       lized, the formalism must be sphten-liouv, and the basis
%       must retain populations and both transverse coherence or-
%       ders of the irradiated spins. Substance concentrations
%       must be conserved; in gridfree context, the equilibrium
%       orientation distribution must be uniform.
%
% alexey.bogdanov@weizmann.ac.il
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=slowpass.m>

function spectrum=slowpass(spin_system,parameters,H,R,K)

% Default to the linear response
if ~isfield(parameters,'mode'), parameters.mode='linear'; end

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Get the frequency grid
freq_grid=2*pi*linspace(parameters.sweep(1),...
                        parameters.sweep(2),...
                        parameters.npoints)';

% Saturated detection is a separate steady state problem
if strcmp(parameters.mode,'saturated')
    spectrum=saturated(spin_system,parameters,H,R,K,freq_grid); return;
end

% Preallocate the answer
spectrum=zeros(size(freq_grid),'like',1i);

% Move into adjoint representation if needed
[spin_system,parameters,H,R,K]=sim2liouv(spin_system,parameters,H,R,K);

% Compose the Liouvillian
L=H+1i*R+1i*K;

% Compute subspace projectors
projectors=reduce(spin_system,L,parameters.coil);

% Get identity directions only in Liouville-space formalisms
U=sparse(size(L,1),0);
if ~strcmp(spin_system.bas.formalism,'zeeman-wavef')

    % Get normalised unit states, one per substance
    U=cell(1,spin_system.bas.nsubst);
    for n=1:spin_system.bas.nsubst
        unit_system=spin_system; unit_system.chem.concs(:)=0;
        unit_system.chem.concs(n)=1; U{n}=unit_state(unit_system);
    end
    U=[U{:}];

    % Embed the spin identities in every spatial basis coordinate
    if isfield(parameters,'spc_dim')
        U=kron(speye(parameters.spc_dim),U);
    end
end

% Loop over subspaces
for k=1:numel(projectors)
    
    % Project into the current subspace
    rho0_subs=projectors{k}'*parameters.rho0;
    coil_subs=projectors{k}'*parameters.coil;
    L_subs=projectors{k}'*L*projectors{k};
    Id_subs=speye(size(L_subs));

    % Normalise the projected identity directions
    U_subs=projectors{k}'*U; U_subs=U_subs(:,any(U_subs,1));
    U_subs=U_subs./sqrt(sum(abs(U_subs).^2,1));

    % Remove identities only when they decouple from spin order in both directions
    unit_block=U_subs'*L_subs*U_subs;
    if norm(L_subs*U_subs-U_subs*unit_block,1)<=spin_system.tols.liouv_zero&&...
       norm(U_subs'*L_subs-unit_block*U_subs',1)<=spin_system.tols.liouv_zero
        rho0_subs=rho0_subs-U_subs*(U_subs'*rho0_subs);
        coil_subs=coil_subs-U_subs*(U_subs'*coil_subs);
        L_subs=L_subs-1i*(U_subs*U_subs');
    end
    
    % Run backslash on the GPU if instructed
    if ismember('gpu',spin_system.sys.enable)
        
        % Inform the user
        report(spin_system,'using GPU backslash path...');
        
        % Move the objects to GPU
        rho0_subs=gpuArray(full(rho0_subs)); L_subs=gpuArray(full(L_subs));
        coil_subs=gpuArray(full(coil_subs)); Id_subs=gpuArray(Id_subs);
        
        % Run the calculation using backslash
        parfor n=1:numel(freq_grid)
            spectrum_subs=dot(coil_subs,((1i*L_subs+1i*freq_grid(n)*Id_subs)\rho0_subs));
            spectrum(n)=spectrum(n)+gather(spectrum_subs);
        end
        
    else
       
        % For large problems use GMRES
        if (size(rho0_subs,1)>5000)&&(size(rho0_subs,2)==1)
            
            % Inform the user
            report(spin_system,'using preconditioned CPU GMRES path...');
            
            % Get preconditioners
            [M1,M2]=ilu(1i*L_subs+1i*mean(freq_grid)*Id_subs,...
                        struct('type','crout','droptol',1e-3));
            report(spin_system,['nnz(L)='    num2str(nnz(L_subs)) ...
                                ', nnz(M1)=' num2str(nnz(M1))     ...
                                ', nnz(M2)=' num2str(nnz(M2))]);

            % Run the calculation in parallel
            parfor n=1:numel(freq_grid)
            
                % Run using preconditioned GMRES
                spectrum(n)=spectrum(n)+coil_subs'*gmres(1i*L_subs+1i*freq_grid(n)*Id_subs,...
                                        rho0_subs,10,1e-6,numel(rho0_subs),M1,M2);
                
            end
            
        else   
            
            % Inform the user
            report(spin_system,'using CPU backslash path...');
            
            % Run the calculation in parallel
            parfor n=1:numel(freq_grid)
                
                % Run using backslash on CPU
                spectrum(n)=spectrum(n)+dot(coil_subs,((1i*L_subs+1i*freq_grid(n)*Id_subs)\rho0_subs));
                
            end
            
        end
    
    end
    
end

% Get the sampling rate implied by the frequency grid
sample_rate=abs(parameters.sweep(2)-parameters.sweep(1))*...
            parameters.npoints/(parameters.npoints-1);

% Match the unnormalised FFT amplitude convention
spectrum=spectrum*sample_rate;

end

% Steady state detection under continuous irradiation
function spectrum=saturated(spin_system,parameters,H,R,K,freq_grid)

% Get the irradiation and the frequency offset operators
irr_op=operator(spin_system,'Lx',parameters.spins{1});
offs_op=operator(spin_system,'Lz',parameters.spins{1});

% Embed the spin operators in every spatial basis coordinate
if isfield(parameters,'spc_dim')
    irr_op=kron(speye(parameters.spc_dim),irr_op);
    offs_op=kron(speye(parameters.spc_dim),offs_op);
end

% Compose the Liouvillian at zero offset
L=H+1i*R+1i*K+2*pi*parameters.irr_powers*irr_op;

% Substance concentrations are conserved: pin the unit states
unit_idx=spin_system.bas.offsets(1:end-1)+1;
active=true(size(L,1),1); active(unit_idx)=false;

% Thermalised relaxation turns the unit states into the source
source=-L(active,unit_idx)*spin_system.chem.concs(:);

% Project out the unit states
L=L(active,active); offs_op=offs_op(active,active);
coil=parameters.coil(active);

% Preallocate the answer
spectrum=zeros(size(freq_grid),'like',1i);

% For large problems use GMRES
if size(L,1)>1e5

    % Inform the user
    report(spin_system,'using preconditioned CPU GMRES path...');

    % Scale the problem by its typical diagonal element
    diag_mags=full(abs(diag(L)));
    scale=median(diag_mags(diag_mags>0));
    L=L/scale; offs_op=offs_op/scale; source=source/scale;

    % Preallocate convergence diagnostics
    flags=zeros(size(freq_grid));
    residuals=zeros(size(freq_grid));

    % Run the calculation in parallel
    parfor n=1:numel(freq_grid)

        % Get the Liouvillian and its preconditioners at the current offset
        A=L+freq_grid(n)*offs_op;
        [M1,M2]=ilu(A+1e-6*speye(size(A)),struct('type','crout','droptol',1e-3));

        % Run right-preconditioned GMRES
        [rho,flag]=gmres(@(x)A*(M2\(M1\x)),source,10,1e-6,numel(source));
        rho=M2\(M1\rho);

        % Store the signal and the convergence diagnostics
        spectrum(n)=dot(coil,rho);
        flags(n)=flag; residuals(n)=norm(A*rho-source);

    end

    % Catch convergence failures
    failed=find((flags~=0)|(residuals>1e-6*norm(source)),1);
    if ~isempty(failed)
        error('steady-state GMRES did not converge at offset %g Hz.',...
              freq_grid(failed)/(2*pi));
    end

else

    % Inform the user
    report(spin_system,'using CPU backslash path...');

    % Run the calculation in parallel
    parfor n=1:numel(freq_grid)

        % Run using backslash on CPU
        spectrum(n)=dot(coil,(L+freq_grid(n)*offs_op)\source);

    end

end

% Add the contribution of the pinned unit states
spectrum=spectrum+parameters.coil(unit_idx)'*spin_system.chem.concs(:);

% Catch non-finite solutions
if any(~isfinite(spectrum))
    error('steady-state solve returned non-finite values.');
end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if (~ischar(parameters.mode))||(~isrow(parameters.mode))||...
   (~ismember(parameters.mode,{'linear','saturated'}))
    error('parameters.mode must be either linear or saturated.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if ~isfield(parameters,'sweep')
    error('spectral range must be specified in parameters.sweep variable.');
end
if (~isnumeric(parameters.sweep))||(~isreal(parameters.sweep))||(numel(parameters.sweep)~=2)
    error('parameters.sweep vector must have two real elements');
end
if ~isfield(parameters,'npoints')
    error('number of points must be specified in parameters.npoints variable.');
end
if (~isnumeric(parameters.npoints))||(numel(parameters.npoints)~=1)||...
   (~isreal(parameters.npoints))||(parameters.npoints<2)||(mod(parameters.npoints,1)~=0)
    error('parameters.npoints should be an integer greater than one.');
end
if ~isfield(parameters,'coil')
    error('the detection state must be specified in parameters.coil variable.');
end
if (~isnumeric(parameters.coil))||(~ismatrix(parameters.coil))
    error('parameters.coil must be a numeric matrix.');
end
if size(parameters.coil,1)~=size(H,2)
    error('parameters.coil must have the same number of rows as H.');
end
if strcmp(parameters.mode,'linear')
    if ~isfield(parameters,'rho0')
        error('the initial state must be specified in parameters.rho0 variable.');
    end
    if (~isnumeric(parameters.rho0))||(~ismatrix(parameters.rho0))
        error('parameters.rho0 must be a numeric matrix.');
    end
    if size(parameters.rho0,1)~=size(H,2)
        error('parameters.rho0 must have the same number of rows as H.');
    end
else
    if size(H,1)~=size(H,2)
        error('saturated mode requires square generators.');
    end
    if ~strcmp(spin_system.bas.formalism,'sphten-liouv')
        error('saturated mode requires spherical-tensor Liouville space.');
    end
    if any(~isfinite(parameters.sweep))
        error('parameters.sweep must contain finite offsets.');
    end
    if (~iscolumn(parameters.coil))||any(~isfinite(nonzeros(parameters.coil)))
        error('saturated mode requires a single finite detection column.');
    end
    if ~isfield(parameters,'spins')
        error('the irradiated isotope must be specified in parameters.spins variable.');
    end
    if (~iscell(parameters.spins))||(numel(parameters.spins)~=1)||(~ischar(parameters.spins{1}))
        error('parameters.spins must be a cell array with one character string.');
    end
    if ~isfield(parameters,'irr_powers')
        error('the nutation frequency must be specified in parameters.irr_powers variable.');
    end
    if (~isnumeric(parameters.irr_powers))||(~isreal(parameters.irr_powers))||...
       (~isscalar(parameters.irr_powers))||(parameters.irr_powers<0)||...
       (~isfinite(parameters.irr_powers))
        error('parameters.irr_powers must be a finite non-negative real scalar.');
    end
    unit_idx=spin_system.bas.offsets(1:end-1)+1;
    if norm(H(:,unit_idx)+1i*R(:,unit_idx)+1i*K(:,unit_idx),1)<=spin_system.tols.liouv_zero
        error('relaxation superoperator is not thermalised, set inter.equilibrium.');
    end
    if norm(H(unit_idx,:)+1i*R(unit_idx,:)+1i*K(unit_idx,:),1)>spin_system.tols.liouv_zero
        error('the unit coordinate is not conserved, check relaxation and kinetics.');
    end
end
end

% "Our first rule here, Miss Taggart," he answered, "is that
%  one must always see for oneself."
%
% Ayn Rand, "Atlas Shrugged"


