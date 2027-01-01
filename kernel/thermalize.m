% Modifies the relaxation superoperator to drive the system to the user-
% specified target state (inhomogeneous master equation formalism) or to
% the equilibrium state of the lab frame Hamiltonian at the temperature
% provided by the user (DiBari-Levitt formalism). Syntax:
%
%           R=thermalize(spin_system,R,HLSPS,T,rho_eq,method)
%
% Parameters:
%
%     R       - symmetric negative semidefinite bare relaxation
%               superoperator with the identity in its kernel;
%               available from relaxation.m with
%               inter.equilibrium set to 'zero'
%
%     HLSPS   - lab-frame left multiplication superoperator,
%               HLSPS(X)=Hlab*X in rad/s, from hamiltonian.m
%               (also call orientation.m if necessary); pass
%               an empty array for IME
%
%     T       - absolute temperature in kelvin; pass an empty
%               array for IME
%
%     rho_eq  - unit-concentration target in each substance block,
%               from equilibrium with chem.concs set to ones; not required for
%               the DiBari-Levitt formalism (pass empty array)
%
%     method  - 'dibari' for DiBari-Levitt thermalisation,
%               'IME' for the inhomogeneous master equation
%
% Outputs:
%
%     R       - thermalised relaxation superoperator; in zeeman-hilb
%               IME, @(t,rho) returns the matrix derivative instead
%
% Note: IME is applied independently to each substance block. The target
%       states have trace one per block (unit first coordinate in
%       sphten-liouv). Acting on concentration-weighted states
%       scales the target by the instantaneous population, including zero.
%       Cross-substance blocks of R are not supported in IME.
%       Hilbert IME takes R in vectorised per-substance Liouville blocks
%       (dimension sum(D_n^2)) and a block-diagonal rho_eq. Its
%       output is a matrix RHS, not a Hamiltonian or a step generator.
%
% Note: the DiBari branch requires Liouville space. Its one-sided
%       thermal factor gives detailed balance for symmetric population
%       rates, but need not preserve Hermiticity on coherences. IME
%       fixes the target without guaranteeing positive transition rates.
%
% ilya.kuprov@weizmann.ac.il
% fije@inano.au.dk
%
% <https://spindynamics.org/wiki/index.php?title=thermalize.m>

function R=thermalize(spin_system,R,HLSPS,T,rho_eq,method)

% Check consistency
grumble(spin_system,R,HLSPS,T,rho_eq,method);

% Expose Hilbert IME as a matrix derivative rather than a Hamiltonian
if strcmp(spin_system.bas.formalism,'zeeman-hilb')&&strcmp(method,'IME')

    % Extract the equilibrium blocks for the individual substances
    blocks=cell(spin_system.bas.nsubst,1);
    for n=1:spin_system.bas.nsubst
        idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
        blocks{n}=rho_eq(idx,idx);
    end

    % Apply thermalisation in Zeeman Liouville space
    zeeman=spin_system; zeeman.bas.formalism='zeeman-liouv';
    zeeman.bas.nstates=spin_system.bas.nstates.^2;
    zeeman.bas.offsets=[0;cumsum(zeeman.bas.nstates)];
    R=thermalize(zeeman,R,[],[],hilb2liouv(blocks,'statevec'),'IME');

    % Expose the result as a Hilbert space action
    R=@(t,rho)hilb_action(spin_system,R,t,rho);
    return

end

% Choose the method
switch method
    
    case 'IME'

        % Apply IME independently within each substance block
        for n=1:spin_system.bas.nsubst
            idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
            switch spin_system.bas.formalism
                case 'sphten-liouv'
                    U=sparse(1,1,1,numel(idx),1);
                case 'zeeman-liouv'
                    U=speye(prod(spin_system.comp.mults(spin_system.chem.parts{n})));
                    U=U(:);
                otherwise
                    error('this function is only available in Liouville space.');
            end
            R(idx,idx)=R(idx,idx)-(R(idx,idx)*rho_eq(idx))*U';
        end

    case 'dibari'
        
        % Get the temperature factor
        beta=spin_system.tols.hbar/(spin_system.tols.kbol*T);

        % Modify the relaxation superoperator
        R=R*propagator(spin_system,HLSPS,1i*beta);
        
    otherwise
        
        % Complain and bomb out
        error('unknown thermalization method.');
        
end

end

% Consistency enforcement
function grumble(spin_system,R,HLSPS,T,rho_eq,method)
if strcmp(spin_system.bas.formalism,'zeeman-wavef')
    error('Spinach:thermalize:wavefunction',...
          'thermalisation is not supported in zeeman-wavef formalism.');
end
if (~isnumeric(R))||(size(R,1)~=size(R,2))
    error('R must be a square matrix.');
end
if strcmp(spin_system.bas.formalism,'zeeman-hilb')
    if ~ischar(method)||~strcmp(method,'IME')
        error('Spinach:thermalize:hilbertMethod','only IME thermalisation is supported in zeeman-hilb formalism.');
    end
    dim=spin_system.bas.offsets(end);
    if size(R,1)~=sum(spin_system.bas.nstates.^2)||any(~isfinite(R),'all')
        error('Spinach:thermalize:hilbertMap','Hilbert IME requires a finite direct-sum Liouville relaxation map.');
    end
    if ~isnumeric(rho_eq)||~isequal(size(rho_eq),[dim dim])||any(~isfinite(rho_eq),'all')
        error('Spinach:thermalize:hilbertTarget','Hilbert IME requires a finite block-diagonal target matrix.');
    end
    for n=1:spin_system.bas.nsubst
        idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
        if nnz(rho_eq(idx,:))~=nnz(rho_eq(idx,idx))
            error('Spinach:thermalize:hilbertTarget','Hilbert IME requires a finite block-diagonal target matrix.');
        end
    end
    return
end
unit_system=spin_system; unit_system.chem.concs(:)=1;
unit=unit_state(unit_system);
if strcmp(spin_system.bas.formalism,'zeeman-liouv')
    for n=1:spin_system.bas.nsubst
        idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
        u=spones(unit(idx));
        unit(idx)=u/norm(u,2);
    end
end
leak=abs(R*unit); cols=find(unit);
source=(R(:,cols)-R(cols,:)')*unit(cols);
roundoff=spin_system.tols.rlx_zero*norm(unit,1)/2+nnz(unit)*eps(underlyingType(R))*(abs(R)*unit);
if (norm(leak,2)>1e-10)&&((norm(source,2)>1e-10)||any(leak>roundoff))
    error('R appears to be thermalized already.');
end
if ~ischar(method)
    error('method must be a character string.');
end
if ~ismember(method,{'IME','dibari'})
    error('method must be ''IME'' or ''dibari''.');
end
if strcmp(method,'IME')
    if spin_system.bas.nsubst>1
        for n=1:spin_system.bas.nsubst
            idx=(spin_system.bas.offsets(n)+1):spin_system.bas.offsets(n+1);
            if nnz(R(idx,:))~=nnz(R(idx,idx))
                error('Spinach:thermalize:crossSubstanceRelaxation',...
                      'IME relaxation must not contain cross-substance blocks (substance %d).',n);
            end
        end
    end
    if isempty(rho_eq)
        error('rho_eq cannot be empty for IME formalism.');
    end
    if (~isnumeric(rho_eq))||(~iscolumn(rho_eq))
        error('rho_eq must be a column vector.');
    end
    if size(rho_eq,1)~=size(R,1)
        error('rho_eq and R must have matching dimensions.');
    end
    trace_tol=max(1e-10,sqrt(max(spin_system.bas.nstates))*eps(underlyingType(rho_eq)));
    if any(abs(chem_concs(spin_system,rho_eq)-1)>trace_tol)
        error('Spinach:thermalize:targetConcentration',...
              'IME requires unit-concentration target blocks; request equilibrium with chem.concs set to ones.');
    end
end
if strcmp(method,'dibari')
    if isempty(HLSPS)
        error('HLSPS cannot be empty for DiBari-Levitt formalism.');
    end
    if (~isnumeric(HLSPS))||(~isequal(size(HLSPS),size(R)))
        error('HLSPS and R must have matching dimensions.');
    end
    if (nnz(HLSPS)>0)&&(norm(HLSPS*unit,2)<1e-8)
        error('HLSPS appears to be a commutation superoperator.');
    end
    if isempty(T)
        error('T cannot be empty for DiBari-Levitt formalism.');
    end
    if (~isnumeric(T))||(~isreal(T))||(~isscalar(T))||(T<=0)
        error('T must be a positive real scalar.');
    end
end
end

% Tretyakov, the owner of the famous picture gallery in St Petersburg, had
% ordered the guards not to let Ilya Repin, a famous painter, into the gal-
% lery after Repin was repeatedly seen turning up with brushes and paints,
% and making small fixes to his works that the gallery had bought.

