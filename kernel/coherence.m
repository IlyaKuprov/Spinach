% Coherence order selection function - keeps only the specified orders
% of coherence in the state vector. This is useful as an analytical re-
% placement for complicated phase cycles. Syntax:
%
%                   rho=coherence(spin_system,rho,spec)
%
% Arguments:
%
%     rho    -  a state vector or a horizontal stack thereof;
%               in zeeman-hilb, a density matrix or a horizon-
%               tal stack thereof
%
%     spec   -  a cell array containing the specification of
%               which coherences to keep on which spins. For
%               example
%                         {{'13C',[1 -1]},{'1H',-1}} 
%
%               keeps the states that have coherence order 
%
%                      ((1 OR -1 on 13C) AND (-1 on 1H))
%
%               each spin selector may be an isotope name, a vector
%               of one-based spin indices, 'electrons', 'nuclei',
%               or 'all'
%
% Outputs:
%
%   rho     - same shape as the input, with unselected coherence
%             components set to zero
%
% Note: this function requires sphten-liouv, zeeman-liouv, or zeeman-
%       hilb formalism; Fokker-Planck direct products are supported
%       in the Liouville space formalisms. In zeeman-hilb, the densi-
%       ty matrices are stretched into Liouville space, filtered the-
%       re, and folded back. Both Zeeman formalisms require a
%       single substance.
%
% ilya.kuprov@weizmann.ac.il
% ledwards@cbs.mpg.de
%
% <https://spindynamics.org/wiki/index.php?title=coherence.m>

function rho=coherence(spin_system,rho,spec)

% Check consistency
grumble(spin_system,rho,spec);

% Store dimension statistics
spn_dim=spin_system.bas.offsets(end);
if strcmp(spin_system.bas.formalism,'zeeman-hilb')
    spn_dim=spn_dim^2;
end
spc_dim=numel(rho)/spn_dim;
problem_dims=size(rho);

% Fold indirect dimensions
rho=reshape(rho,[spn_dim spc_dim]);

% Compute coherence order bookkeeping array
switch spin_system.bas.formalism

    case 'sphten-liouv'

        % Projection quantum numbers of basis states
        M=cell(spin_system.bas.nsubst,1);
        for n=1:spin_system.bas.nsubst
            [~,M{n}]=lin2lm(spin_system.bas.basis{n});
        end

    case {'zeeman-liouv','zeeman-hilb'}

        % Construct exact ket-minus-bra projection labels
        mults=spin_system.comp.mults; hdim=prod(mults);
        M=zeros(spn_dim,spin_system.comp.nspins);
        for n=1:spin_system.comp.nspins
            levels=((mults(n)-1)/2:-1:-(mults(n)-1)/2)';
            levels=kron(ones(prod(mults(1:(n-1))),1),...
                        kron(levels,ones(prod(mults((n+1):end)),1)));
            M(:,n)=repmat(levels,hdim,1)-kron(levels,ones(hdim,1));
        end

end

% Preallocate state mask array
state_mask=false(spn_dim,numel(spec));

% Loop over specifications
for n=1:numel(spec)

    % Parse spin specification
    if ischar(spec{n}{1})
        
        % Symbolic specification
        if strcmp(spec{n}{1},'all')
            spins=1:numel(spin_system.comp.isotopes);
        elseif strcmp(spec{n}{1},'electrons')
            spins=cellfun(@iselectron,spin_system.comp.isotopes);
        elseif strcmp(spec{n}{1},'nuclei')
            spins=cellfun(@isnucleus,spin_system.comp.isotopes);
        else
            spins=strcmp(spec{n}{1},spin_system.comp.isotopes);
        end
        
    else
        
        % Specification by number
        spins=spec{n}{1};
        
    end
    
    % Determine coherence order of each basis state
    if strcmp(spin_system.bas.formalism,'sphten-liouv')
        if islogical(spins), spins=find(spins); end
        coherence_orders=zeros(spn_dim,1);
        for k=1:spin_system.bas.nsubst
            local_spins=ismember(spin_system.chem.parts{k},spins);
            idx=(spin_system.bas.offsets(k)+1):spin_system.bas.offsets(k+1);
            coherence_orders(idx)=sum(M{k}(:,local_spins),2);
        end
    else
        coherence_orders=sum(M(:,spins),2);
    end
  
    % Wipe all coherence orders except those specified by the user
    state_mask(:,n)=ismember(coherence_orders,spec{n}{2});
        
end

% Intersect state masks
state_mask=all(state_mask,2);

% Apply the state mask
rho(~state_mask,:)=0;

% Unfold indirect dimensions
rho=reshape(rho,problem_dims);

% Report overly destructive calls
if norm(rho,1)<1e-10
    report(spin_system,'WARNING - all magnetization appears to have been destroyed by this call.');
end

end

% Consistency enforcement
function grumble(spin_system,rho,spec)
if isfield(spin_system.bas,'basis')&&~iscell(spin_system.bas.basis)
    error('Spinach:basis:retiredGlobalBasis',...
          'the global bas.basis matrix is retired; use bas.basis{n} and bas.offsets from basis().');
end
if isfield(spin_system.bas,'irrep')
    error('Spinach:basis:retiredIrrep',...
          'bas.irrep is retired; use bas.sym_fact(n).irr_projectors and irr_dimensions.');
end
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv','zeeman-hilb'})
    error('analytical coherence order selection is only available for sphten-liouv, zeeman-liouv, and zeeman-hilb formalisms.');
end
if ~isnumeric(rho)
    error('the state vector(s) must be numeric.');
end
if (~strcmp(spin_system.bas.formalism,'sphten-liouv'))&&(spin_system.bas.nsubst>1)
    error('multi-substance Zeeman coherence selection is not yet supported.');
end
if mod(numel(rho),spin_system.bas.offsets(end))~=0
    error('the number of elements in rho must be a multiple of the dimension of the spin state space.');
end
if ~iscell(spec)
    error('spec must be a cell array of cell arrays, e.g. {{''13C'',[1 -1]},{''1H'',-1}}');
end
for n=1:numel(spec)
    if (~iscell(spec{n}))||(numel(spec{n})~=2)
        error('each element of spec must be a two-element cell array.');
    end
    if ischar(spec{n}{1})
        if (~ismember(spec{n}{1},{'all','electrons','nuclei'}))&&...
           (~ismember(spec{n}{1},spin_system.comp.isotopes))
            error('spec spin string must be ''all'', ''electrons'', ''nuclei'', or an isotope present in the system.');
        end
    elseif isnumeric(spec{n}{1})
        if (~isvector(spec{n}{1}))||(~isreal(spec{n}{1}))||any(spec{n}{1}<1)||...
           any(mod(spec{n}{1},1)~=0)||any(spec{n}{1}>spin_system.comp.nspins)
            error('spin numbers in spec must be a vector of positive integers within the system bounds.');
        end
    else
        error('spin specification in spec must be ''all'', ''electrons'', ''nuclei'', an isotope string, or a vector of spin numbers.');
    end
    if (~isnumeric(spec{n}{2}))||(~isvector(spec{n}{2}))||(~isreal(spec{n}{2}))||...
       any(mod(spec{n}{2},1)~=0)
        error('coherence orders in spec must be a vector of real integers.');
    end
end
end

% There was a time when men were afraid that somebody would reveal
% some secret of theirs that was unknown to their fellows. Nowadays,
% they're afraid that somebody will name what everybody knows. Have
% you practical people ever thought that that's all it would take
% to blast your whole, big, complex structure, with all your laws
% and guns -- just somebody naming the exact nature of what it is
% you're doing?
%
% Ayn Rand, "Atlas Shrugged"

