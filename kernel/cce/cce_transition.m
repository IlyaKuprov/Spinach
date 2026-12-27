% Resolve an ordered observed-spin transition in the actual laboratory frame.
%
% Syntax:
%
%   [transition,meta]=cce_transition(spin_system,parameters,assumptions)
%
% Parameters:
%
%   spin_system                  - canonical create output or compiled
%                                  cce_model with tensors in rad/s
%
%   parameters.observed          - row of physical spin IDs
%
%   parameters.transition.spins  - same ordered row as parameters.observed
%
%   parameters.transition        - transition specified by exactly one of ms,
%                                  levels, or the pair alpha and beta
%
%   parameters.transition.ms     - two columns of magnetic quantum numbers, one
%                                  row per observed spin
%
%   parameters.transition.levels - 1-by-2 row of distinct indices in ascending
%                                  energy order
%
%   parameters.transition.alpha  - first normalised column in descending-m
%                                  product order
%
%   parameters.transition.beta   - second normalised column orthogonal to alpha
%                                  in the same ordering
%
%   parameters.orientation       - 1-by-3 Euler-angle row in radians, default
%                                  zero angles
%
%   parameters.cce.bath_spins    - resolved row of bath IDs for compiled ms reuse
%
%   parameters.cce.expansion     - expansion mode resolved by cce_options
%
%   parameters.cce.second_order  - resolved second-order settings structure
%
%   parameters.cce.backend       - 'auto', 'direct', or 'stock'
%
%   assumptions                  - stock assume name or cell row of arguments
%
% Outputs:
%
%   transition - ordered alpha and beta columns with physical IDs in spins
%
%   meta       - selector, ordering, energies, signed gap and nearest gaps in
%                rad/s, eigenstate residuals, and frame. Non-eigenstates have
%                NaN nearest gaps and explicit residuals
%
% Note: Compiled ms reuse requires the compilation orientation and
%       assumptions and the resolved CCE settings above.
%       Only the observed subsystem is diagonalised. An unresolved degenerate
%       manifold requires explicit orthonormal states rather than energy
%       indices. No optical population or nuclear polarisation is prepared.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_transition.m>

function [transition,meta]=cce_transition(spin_system,parameters,assumptions)

% Resolve the default frame and the single-name shorthand
if isstruct(parameters)&&isscalar(parameters)&&~isfield(parameters,'orientation')
    parameters.orientation=[0 0 0];
end
if ischar(assumptions)&&isrow(assumptions)&&~isempty(assumptions)
    assumptions={assumptions};
end

% Check the selection before constructing the observed subsystem
grumble(spin_system,parameters,assumptions);

% Preserve the caller's random stream across stock subsystem construction
rng_state=rng;
rng_restore=onCleanup(@()rng(rng_state));
selection=parameters.transition;
ids=parameters.observed;
dims=spin_system.comp.mults(ids);
dimension=prod(dims);

% Construct only the observed Hamiltonian in the declared physical frame
if ~reuse_compiled(spin_system,parameters)

    % Build the observed subsystem in the full Zeeman basis
    system=spin_system;
    if isfield(system,'bas')
        system=rmfield(system,'bas');
    end
    system=kill_spin(system,setdiff(1:spin_system.comp.nspins,ids));
    bas.formalism='zeeman-hilb';
    bas.approximation={'none'};
    system=basis(system,bas);
    system=assume(system,assumptions{:});
    [H,Q]=hamiltonian(system);
    H=full(H+orientation(Q,parameters.orientation));

    % Preserve the caller's tensor-product ordering rather than sorting spin IDs
    if numel(ids)>1

        % Restore the requested order of the tensor factors
        [~,order]=ismember(ids,sort(ids));
        indices=reshape(1:dimension,fliplr(spin_system.comp.mults(sort(ids))));
        indices=permute(indices,numel(ids)+1-fliplr(order));
        indices=indices(:);
        H=H(indices,indices);

    end

else

    % Reuse the compiled observed subsystem without exterior mean fields
    p=parameters;
    p.cce.meanfield='none';
    p.cce.approximation='generalized';
    config=struct('configuration_id',1,'state_id',1,'weight',1);
    [system,~]=cce_subsystem(spin_system,p,[],config,[]);
    [H,~,~,~]=cce_generators(system,p,[]);
    H=full(H);

end

% Check Hermiticity at the rounding scale of the observed Hamiltonian
tolerance=dimension*eps(max(1,norm(H,'fro')));
if norm(H-H','fro')>tolerance
    error('cce_transition:hermiticity','The observed Hamiltonian must be Hermitian.');
end
[V,D]=eig((H+H')/2,'vector');
[energies,order]=sort(real(D));
V=V(:,order);

% Resolve product magnetic quantum numbers or energy-ordered eigenstates
if isfield(selection,'ms')

    % Construct the two product states in the Zeeman basis
    vectors=ones(1,2);
    for n=1:numel(ids)
        columns=zeros(dims(n),2);
        for k=1:2
            index=(dims(n)-1)/2-selection.ms(n,k)+1;
            columns(index,k)=1;
        end
        vectors=[kron(vectors(:,1),columns(:,1)) ...
                 kron(vectors(:,2),columns(:,2))];
    end
    kind='ms';

elseif isfield(selection,'levels')

    % Check for degeneracy and fix the eigenvector phases
    for k=selection.levels
        others=setdiff(1:dimension,k);
        if any(abs(energies(k)-energies(others))<=tolerance)
            error('cce_transition:degeneracy',...
                  'Energy indices do not resolve this manifold; supply explicit alpha/beta states.');
        end
    end
    vectors=V(:,selection.levels);
    for k=1:2
        [~,pivot]=max(abs(vectors(:,k)));
        vectors(:,k)=vectors(:,k)*conj(vectors(pivot,k))/abs(vectors(pivot,k));
    end
    kind='levels';

else

    % Use the two supplied state vectors
    vectors=[selection.alpha selection.beta];
    kind='explicit';

end

% Return the ordered states and their physically meaningful energy metadata
transition=struct('spins',ids,'alpha',vectors(:,1),'beta',vectors(:,2));
meta=struct('selector',kind,'spins',ids,'multiplicities',dims,...
            'ordering','descending_m','orientation',parameters.orientation,...
            'assumptions',{assumptions},'energy_units','rad/s');
meta.energies=real(diag(vectors'*H*vectors)).';
meta.gap=meta.energies(2)-meta.energies(1);
meta.residuals=zeros(1,2);
meta.nearest_gaps=NaN(1,2);
meta.eigenvalues=energies.';
for k=1:2
    meta.residuals(k)=norm(H*vectors(:,k)-meta.energies(k)*vectors(:,k),2);
    if meta.residuals(k)<=tolerance
        gaps=sort(abs(energies-meta.energies(k)));
        meta.nearest_gaps(k)=gaps(2);
    end
end
meta.degeneracy_tolerance=tolerance;

end

% Identify selectors that use the compiled tensors rather than a fresh Hamiltonian
function native=reuse_compiled(spin_system,p)

% Restrict reuse to coherent Hilbert-space product states
native=isfield(spin_system,'cce')&&isfield(p.transition,'ms')&&...
       strcmp(spin_system.bas.formalism,'zeeman-hilb')&&...
       ~any(isfield(p,{'bath_state','bath_samples'}))&&...
       (~isfield(p,'bath_jumps')||isempty(p.bath_jumps));

end

% Validate physical spin IDs and exactly one descriptive transition selector
function grumble(spin_system,p,assumptions)
if ~isstruct(p)||~isscalar(p)||~all(isfield(p,{'observed','transition'}))
    error('cce_transition:inputs','parameters.observed and transition are required.');
end
ids=p.observed;
if ~isnumeric(ids)||~isreal(ids)||~isrow(ids)||isempty(ids)||...
   any(~isfinite(ids))||any(ids~=fix(ids))||any(ids<1)||...
   any(ids>spin_system.comp.nspins)||numel(unique(ids))~=numel(ids)
    error('cce_transition:spins','Observed spin IDs must be a distinct valid row.');
end
s=p.transition;
if ~isstruct(s)||~isscalar(s)||~isfield(s,'spins')||~isequal(s.spins,ids)||...
   ~isempty(setdiff(fieldnames(s),{'spins','ms','levels','alpha','beta'}))
    error('cce_transition:selector','The selector must name the ordered observed spins and supported fields.');
end
explicit=isfield(s,'alpha')||isfield(s,'beta');
if double(isfield(s,'ms'))+double(isfield(s,'levels'))+double(explicit)~=1
    error('cce_transition:selector','Choose exactly one of ms, levels or alpha/beta.');
end
dims=spin_system.comp.mults(ids);
dimension=prod(dims);
if isfield(s,'ms')
    if ~isnumeric(s.ms)||~isreal(s.ms)||~isequal(size(s.ms),[numel(ids) 2])||...
       any(~isfinite(s.ms),'all')
        error('cce_transition:ms','ms must be a finite n-observed-by-2 real array.');
    end
    indices=(dims(:)-1)/2-s.ms+1;
    if any(indices<1,'all')||any(indices>dims(:),'all')||...
       any(indices~=fix(indices),'all')||isequal(s.ms(:,1),s.ms(:,2))
        error('cce_transition:ms','Invalid or identical magnetic-quantum-number states.');
    end
elseif isfield(s,'levels')
    if ~isnumeric(s.levels)||~isreal(s.levels)||~isequal(size(s.levels),[1 2])||...
       any(~isfinite(s.levels))||any(s.levels~=fix(s.levels))||...
       any(s.levels<1)||any(s.levels>dimension)||s.levels(1)==s.levels(2)
        error('cce_transition:levels','levels must be two distinct valid energy indices.');
    end
else
    if ~all(isfield(s,{'alpha','beta'}))||~isnumeric(s.alpha)||~isnumeric(s.beta)||...
       ~isequal(size(s.alpha),[dimension 1])||~isequal(size(s.beta),[dimension 1])||...
       any(~isfinite(s.alpha))||any(~isfinite(s.beta))
        error('cce_transition:states','Explicit states must be finite columns of the observed dimension.');
    end
    vectors=[s.alpha s.beta];
    if norm(vectors'*vectors-eye(2),'fro')>dimension*eps*max(1,norm(vectors,'fro')^2)
        error('cce_transition:states','Explicit transition states must be orthonormal.');
    end
end
if ~isnumeric(p.orientation)||~isreal(p.orientation)||...
   ~isequal(size(p.orientation),[1 3])||any(~isfinite(p.orientation))
    error('cce_transition:orientation','orientation must be a finite Euler-angle row in radians.');
end
if ~(iscell(assumptions)&&isrow(assumptions)&&~isempty(assumptions)&&ischar(assumptions{1}))
    error('cce_transition:assumptions','Supply the explicit stock assume arguments.');
end
if reuse_compiled(spin_system,p)
    if ~isfield(spin_system.cce,'orientation')||~isequal(p.orientation,spin_system.cce.orientation)
        error('cce_transition:orientation','Recompile for the requested orientation.');
    end
    if ~isequal(assumptions,spin_system.cce.assumptions)
        error('cce_transition:assumptions','Recompile for the requested assumptions.');
    end
    if ~isfield(p,'cce')||~isstruct(p.cce)||~isscalar(p.cce)||...
       ~all(isfield(p.cce,{'bath_spins','expansion','second_order','backend'}))
        error('cce_transition:options','Supply resolved CCE options from cce_options.');
    end
end
end

