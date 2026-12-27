% Sparse Hamiltonian eigensystem from Rayleigh-Schroedinger
% perturbation theory or exact diagonalisation for field-swept
% EPR spectroscopy. Syntax:
%
%  [E,V,dE,T,LP]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,B)
%
% Parameters:
%
%     Hz   -  laboratory frame Hamiltonian, containing only
%             Zeeman terms at spin_system.inter.magnet Tesla;
%             this reference field must be non-zero
%
%     Hc   -  laboratory frame Hamiltonian, containing all 
%             spin-spin couplings, but no Zeeman terms
%
%     Hmw  -  observable operator without the amplitude pre-
%             factor (2-norm should be around 1)
%
%     B    -  magnetic field, Tesla
%
%     parameters.rspt_order - perturbation theory order to use
%                             to account for the off-diagonal
%                             part of the Hamiltonian, Inf for
%                             exact diagonalisation
%
%     parameters.rho0 - [optional] when a matrix, sets a user-
%                       specified thermal equilibrium state;
%                       when a function handle f(B,alp,bet,gam)
%                       sets the function to call to obtain
%                       the thermal equilibrium at each orien-
%                       tation and magnetic field; if not pro-
%                       vided, the thermal equilibrium is com-
%                       puted at the current temperature, ori-
%                       entation, and magnetic field
%
%     parameters.orientation - Euler angles [alp bet gam] in
%                              radians, required for the rho0
%                              callback when requesting LP
%
% Outputs:
%
%     E    - a column vector of energies (rad/s), ascending
%            within each symmetry block; blocks retain the
%            order of the symmetry projectors
%
%     V    - a matrix with eigenvectors in columns, sorted 
%            left to right in the same order as the energies
%
%     dE   - field slopes real(diag(V'*Hz*V))/R in rad/s/T,
%            in energy order, approximate at finite order
%
%     T    - squared transition magnitudes abs(V'*Hmw*V).^2
%
%     LP   - a column vector of energy level populations, sor-
%            ted in the same order as the energies
%
% Note: both the eigensystem and default equilibrium use
%       H=(B/R)*Hz+Hc, where R=spin_system.inter.magnet.
%       Orders 1 to 4 assume weak mixing and non-degenerate
%       diagonal levels. Use Inf for degeneracy or strong mixing.
%       Within a repeated energy level, exact diagonalisation
%       selects eigenvectors of the projected Zeeman operator.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=rspt_eig.m>

function [E,V,dE,T,LP]=rspt_eig(spin_system,parameters,Hz,Hc,Hmw,B)

% Check consistency
grumble(spin_system,parameters,Hz,Hc,Hmw,B);

% Recursive call for symmetry
if isfield(spin_system.bas,'sym_fact')

    % Preallocate irrep output blocks
    irr_projectors={};
    for s=1:spin_system.bas.nsubst
        for n=1:numel(spin_system.bas.sym_fact(s).irr_dimensions)
            P=spin_system.bas.sym_fact(s).irr_projectors{n};
            irr_projectors{end+1}=[sparse(spin_system.bas.offsets(s),size(P,2)); P;...
                sparse(spin_system.bas.offsets(end)-spin_system.bas.offsets(s+1),size(P,2))]; %#ok<AGROW>
        end
    end
    n_irreps=numel(irr_projectors);
    E=cell(n_irreps,1); V=cell(1,n_irreps);

    % Loop over irreps
    for n=1:n_irreps

        % Extract irrep projector
        P=irr_projectors{n};

        % Project Hamiltonian components
        HzIrr=P'*Hz*P; HzIrr=(HzIrr+HzIrr')/2; 
        HcIrr=P'*Hc*P; HcIrr=(HcIrr+HcIrr')/2; 

        % Project microwave operator
        HmwIrr=P'*Hmw*P; HmwIrr=(HmwIrr+HmwIrr')/2;

        % Issue a recursive call
        spin_system_nosym=spin_system;
        spin_system_nosym.bas=rmfield(spin_system.bas,'sym_fact');
        [E{n},V{n}]=rspt_eig(spin_system_nosym,parameters,...
                             HzIrr,HcIrr,HmwIrr,B);

        % Project back
        V{n}=P*V{n};

    end

    % Concatenate irrep blocks
    E=cell2mat(E); V=cell2mat(V);

else

    % Hamiltonian
    H=(B/spin_system.inter.magnet)*Hz+Hc; H=full((H+H')/2);

    % Decide the method
    switch parameters.rspt_order

        case {1,2,3,4}

            % Diag and off-diag Hamiltonian
            H_diag=diag(H); H_offd=H-diag(diag(H));
            
            % Call perturbation theory
            [E,V]=rspert(H_diag,H_offd,parameters.rspt_order);

        case Inf

            % Full diagonalisation
            [V,E]=eig(H,'vector');

        otherwise

            % Complain and bomb out
            error('unsupported perturbation theory order.');

    end

end

% Sort within each symmetry block, preserving its position in the direct sum
if ~isfield(spin_system.bas,'sym_fact')

    % Apply the same permutation to energies and eigenvectors
    [E,idx]=sort(E,'ascend');
    V=V(:,idx);

    % Resolve first-order splittings even in two-output symmetry calls
    if isinf(parameters.rspt_order)&&(nargout>1)

        % Screen small non-zero gaps at the eigensolver roundoff scale
        gaps=diff(E);
        near=find((gaps>0)&(gaps<=numel(E)*eps(norm(E,inf))));
        if ~isempty(near)

            % Treat a gap as unresolved only if the residual bounds overlap
            cols=unique([near;near+1]);
            err=zeros(size(E));
            err(cols)=vecnorm(H*V(:,cols)-V(:,cols).*E(cols).',2,1);
            gaps(near)=gaps(near)-err(near)-err(near+1);

        end

        % Keep resolved levels separate even when the spectral range is large
        edges=[0;find(gaps>0);numel(E)];
        for n=find(diff(edges)>1).'

            % Diagonalise the field derivative restricted to this eigenspace
            idx=(edges(n)+1):edges(n+1);
            G=V(:,idx)'*Hz*V(:,idx);
            [U,~]=eig((G+G')/2);
            V(:,idx)=V(:,idx)*U;

        end

    end

end

% Hellmann-Feynman dE/dB, if required
if nargout>2, dE=real(diag(V'*Hz*V))/spin_system.inter.magnet; end

% Transition moments, if required
if nargout>3, T=abs(V'*Hmw*V).^2; end

% Energy level populations, if required
if (nargout>4)&&isfield(parameters,'rho0')

    % User-specified equilibrium
    if isa(parameters.rho0,'function_handle')

        % Orientation-dependent
        rho0=parameters.rho0(B,parameters.orientation(1),...
                               parameters.orientation(2),...
                               parameters.orientation(3));

    else

        % Orientation-independent
        rho0=parameters.rho0;

    end

    % Level populations
    LP=real(diag(V'*rho0*V));

elseif nargout>4

    % Hamiltonian
    H=(B/spin_system.inter.magnet)*Hz+Hc; H=(H+H')/2;

    % Thermal equilibrium
    rho0=equilibrium(spin_system,H);

    % Level populations
    LP=real(diag(V'*rho0*V));

end

end

% Consistency enforcement
function grumble(spin_system,parameters,Hz,Hc,Hmw,B)
if (~isfield(spin_system,'inter'))||(~isfield(spin_system.inter,'magnet'))||...
   (~isnumeric(spin_system.inter.magnet))||(~isreal(spin_system.inter.magnet))||...
   (~isscalar(spin_system.inter.magnet))||(~isfinite(spin_system.inter.magnet))||...
   (spin_system.inter.magnet==0)
    error('spin_system.inter.magnet must be a finite non-zero real scalar.');
end
if ~isfield(parameters,'rspt_order')
    error('parameters.rspt_order subfield must be present.');
end
if (~isnumeric(parameters.rspt_order))||...
   (~isreal(parameters.rspt_order))||...
   (~isscalar(parameters.rspt_order))||...
   (parameters.rspt_order<1)
    error('parameters.rspt_order must be a positive integer or Inf.');
end
if (~isnumeric(Hz))||(size(Hz,1)~=size(Hz,2))||...
   (~isnumeric(Hc))||(size(Hc,1)~=size(Hc,2))||...
   (~isnumeric(Hmw))||(size(Hmw,1)~=size(Hmw,2))
    error('Hc, Hz, Hmw must be square matrices.');
end
if (~isnumeric(B))||(~isreal(B))||(~isscalar(B))
    error('B must be a real scalar.');
end
end

% Мне бы водки речушку
% Да баб деревеньку.
% Я бы пил потихоньку
% И е..ал помаленьку.
% 
% Сергей Есенин

