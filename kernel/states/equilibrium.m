% Returns the thermal equilibrium state at the current temperature. If the
% anisotropic part and the orientation parameters are not given, uses the
% isotropic Hamiltonian, otherwise uses the full Hamiltonian at the speci-
% fied orientation. Syntax:
%
%              rho=equilibrium(spin_system,I,Q,euler_angles)
%
% Parameters:
%
%    I            - isotropic part of the Hamiltonian left side pro-
%                   duct superoperator (in Liouville space) or Hamil-
%                   tonian (in Hilbert space). If this argument is
%                   omitted, the Hamiltonian is built here and used
%                   to compute the thermal equilibrium state.
%
%    Q            - irreducible components of the anisotropic part
%                   of the Hamiltonian left side product superopera-
%                   tor (in Liouville space) or Hamiltonian (in Hil-
%                   bert space), as returned by hamiltonian.m; this
%                   is needed when the thermal equilibrium state de-
%                   pends on the system orientation.
%
%    euler_angles - a row vector of Euler angles (in radians) speci-
%                   fying the system orientation relative to the in-
%                   put orientation. If the angles are not supplied,
%                   only isotropic part of the Hamiltonian is used.
%
% Outputs:
%
%    rho          - thermal equilibrium density matrix (Hilbert spa-
%                   ce) or state vector (Liouville space); each
%                   block has trace equal to its concentration
%
% WARNING: Liouville space calculations must supply left side product su-
%          peroperators, not commutation superoperators.
%
% WARNING: assumptions supplied to the hamiltonian.m call that generates
%          I and Q must be 'labframe'.
%
% WARNING: spin system ground states are commonly degenerate; absolute
%          zero temperatures are not supported.
%
% Note: segmented Hamiltonians must have no cross-substance blocks after
%       the orientation-dependent contribution has been added.
%
% ledwards@cbs.mpg.de
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=equilibrium.m>

function rho=equilibrium(spin_system,I,Q,euler_angles)

% Account for the orientation
if nargin==4
    
    % Check consistency
    grumble(spin_system,I,Q,euler_angles);
    
    % Build anisotropic Hamiltonian
    I=I+orientation(Q,euler_angles);
    
elseif nargin==2
    
    % Check consistency
    grumble(spin_system,I);

elseif nargin==1

    % Check consistency before building the Hamiltonian
    grumble(spin_system);

    % Build the isotropic Hamiltonian
    I=hamiltonian(assume(spin_system,'labframe'),'left');
    
else
    
    % Complain and bomb out
    error('incorrect number of input arguments.');
    
end

% Reject coupling between independent substance blocks after orientation assembly
if spin_system.bas.nsubst>1
    for n=1:spin_system.bas.nsubst
        idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
        if nnz(I(idx,:))~=nnz(I(idx,idx))
            error('Spinach:equilibrium:crossSubstanceHamiltonian',...
                  'Hamiltonian must not contain cross-substance blocks (substance %d).',n);
        end
    end
end

% Get the temperature factor
beta_factor=spin_system.tols.hbar/(spin_system.tols.kbol*spin_system.rlx.temperature);

% Decide how to proceed
switch spin_system.bas.formalism
    
    case {'sphten-liouv','zeeman-liouv'}  % Liouville space formalisms

        % Get the bare trace directions, including in empty substances
        unit_system=spin_system;
        unit_system.chem.concs(:)=1;
        unit=spones(unit_state(unit_system));

        % Propagate and normalise each substance independently
        rho=full(unit);
        for n=1:spin_system.bas.nsubst

            % Keep implicit single-substance Hamiltonians intact
            idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
            if spin_system.bas.nsubst==1
                block=I;
            else
                block=I(idx,idx);
            end

            % Test for a commutator relative to the local energy scale
            id=unit(idx);
            action=block*id;
            if (nnz(block)>0)&&(norm(action,1)<=eps*cheap_norm(block)*norm(id,1))
                error('Spinach:equilibrium:notLeftProduct',...
                      'H and Q must be left side product superops, not commutation superops (substance %d).',n);
            end

            % A constant energy shift cancels from the Gibbs ratio
            offset=dot(id,action)/dot(id,id);
            if offset~=0, block=block-offset*speye(size(block,1)); end

            % Bound each imaginary-time exponential in norm by e
            nsteps=max(1,ceil(abs(beta_factor)*cheap_norm(block)));
            current=id;
            for k=1:nsteps

                % Stay within the substep budget of the propagation module
                if k>2e4
                    error('energy range too wide or temperature too low - switch to Hilbert space.');
                end

                % Propagate by one interval
                next=step(spin_system,block,current,-1i*beta_factor/nsteps);
                if isa(next,'gpuArray'), next=gather(next); end
                if ~allfinite(next)
                    error('numerical accuracy issues, temperature too low - switch to Hilbert space.');
                end

                % Divide out the partition factor before the next interval
                next=next/dot(id,next);
                if isequal(next,current), break; end
                current=next;

            end

            % Apply the concentration only once
            rho(idx)=spin_system.chem.concs(n)*current;

        end

    case {'zeeman-hilb'}  % Hilbert space

        % Apply the stock trace normalisation independently to each block
        if spin_system.bas.nsubst>1

            % Compute the individual equilibrium blocks before assembly
            blocks=cell(spin_system.bas.nsubst,1);
            for n=1:spin_system.bas.nsubst

                % Restrict the system and Hamiltonian to one substance
                idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
                local_system=spin_system; local_system.bas.nsubst=1;
                local_system.bas.nstates=numel(idx); local_system.bas.offsets=[0;numel(idx)];
                local_system.chem.concs=spin_system.chem.concs(n);
                blocks{n}=equilibrium(local_system,I(idx,idx));

            end
            rho=blkdiag(blocks{:}); return

        end
        
        % Estimate the norm
        mat_norm=abs(beta_factor)*cheap_norm(I);
            
        % Determine scaling and squaring parameters
        n_squarings=max([0 ceil(log2(mat_norm))]); scaling_factor=2^n_squarings;
            
        % Each squaring doubles errors in the log population ratios
        beta_factor=beta_factor/scaling_factor;
        spin_system.tols.prop_chop=spin_system.tols.prop_chop/scaling_factor;
            
        % Compute density matrix as a propagator in imaginary time
        rho=propagator(spin_system,I,-1i*beta_factor);
            
        % Move to GPU if appropriate
        if ismember('gpu',spin_system.sys.enable), rho=gpuArray(rho); end
            
        % Renormalise after each squaring for numerical stability
        if scaling_factor>1
            for n=1:n_squarings
                rho=rho*rho; rho=rho/trace(rho);
                rho=clean_up(spin_system,rho,spin_system.tols.prop_chop);
            end
        end
            
        % Return the concentration-weighted state on the CPU
        if isa(rho,'gpuArray'), rho=gather(rho); end
        rho=spin_system.chem.concs(1)*(rho/trace(rho));
            
end
        
end
    
% Consistency enforcement
function grumble(spin_system,I,Q,euler_angles)
if strcmp(spin_system.bas.formalism,'zeeman-wavef')
    error('Spinach:equilibrium:wavefunction',...
          'thermal equilibrium is not supported in zeeman-wavef formalism.');
end
if (nargin>=2)&&~isnumeric(I)
    error('isotropic Hamiltonian I must be numeric.');
end
if isempty(spin_system.rlx.temperature)
    error('temperature must be specified in inter.temperature');
end
if spin_system.rlx.temperature==0
    error('absolute zero temperature is not supported.');
end
if nargin==4
    if ~iscell(Q)
        error('anisotropy basis Q must be a cell array.');
    end
    if (~isnumeric(euler_angles))||(~isreal(euler_angles))||...
       (numel(euler_angles)~=3)
        error('euler_angles must be a real three-element vector.');
    end
end
end

% Compassion is a wonderful thing. It's what one feels when one looks at
% a squashed caterpillar. An elevating experience. One can let oneself go
% and spread - you know, like taking a girdle off. You don't have to hold
% your stomach, your heart or your spirit up -- when you feel compassion. 
% All you have to do is look down. It's much easier. When you look up, you
% get a pain in the neck. [...] Oh, it has an antithesis - but such a hard,
% demanding one... admiration, Mrs. Jones, admiration. But that takes more
% than a girdle. So I say that anyone for whom we can't feel sorry is a
% vicious person.
%
% Ayn Rand, "The Fountainhead"

