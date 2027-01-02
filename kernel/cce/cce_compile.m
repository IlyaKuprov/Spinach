% Compile canonical tensors and metadata for native cluster expansion.
% Syntax:
%
%   spin_system=cce_compile(spin_system,parameters,assumptions)
%
% Parameters:
%
%   spin_system           - create output with validated tolerances and
%                           spin_system.tols.cce_mem in bytes (default Inf),
%                           set via sys.tols.cce_mem before create
%
%   parameters            - native settings from cce_options and the
%                           orientation in radians
%
%   parameters.bath_jumps - jump operators selecting zeeman-liouv; otherwise
%                           the existing basis formalism is kept, or
%                           zeeman-hilb used if absent
%
%   assumptions           - stock interaction assumption string or cell of
%                           arguments
%
% Outputs:
%
%   spin_system - system with assumptions applied and stale basis arrays
%                 removed. The cce subfield holds canonical tensors in rad/s,
%                 coordinates in Angstrom, and retained approximation data.
%                 Observed and bath IDs keep caller order; groups use physical
%                 IDs
%
% Note: Local representations are complete, not restricted bases. No full-bath
%       basis is constructed.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_compile.m>

function spin_system=cce_compile(spin_system,parameters,assumptions)

% Validate the compiler inputs before copying or rotating physical tensors
grumble(spin_system,parameters,assumptions);

% Carry only a supported representation, never full-system basis arrays
formalism='zeeman-hilb';
if isfield(spin_system,'bas')
    formalism=spin_system.bas.formalism;
    spin_system=rmfield(spin_system,'bas');
end

% Relaxation needs Liouville space
if isfield(parameters,'bath_jumps')&&~isempty(parameters.bath_jumps)
    formalism='zeeman-liouv';
end

% Apply the requested stock approximation without building a basis
if ischar(assumptions)
    assumptions={assumptions};
end
spin_system=assume(spin_system,assumptions{:});

% Copy immutable source metadata and stable physical identifiers
spin_system.bas.formalism=formalism;
spin_system.cce.manifold_projectors=struct();
spin_system.cce.assumptions=assumptions;
cutoff=inf;
if isfield(parameters.cce,'interaction_cutoff')
    cutoff=parameters.cce.interaction_cutoff;
end

% Count spins in the full system
nspins=spin_system.comp.nspins;

% Rotate canonical Cartesian tensors into the requested laboratory frame
rotation=euler2dcm(parameters.orientation);
spin_system.cce.zeeman=cell(1,nspins);
spin_system.cce.quadratic=repmat({zeros(3)},1,nspins);
spin_system.cce.quadratic_strength=repmat({'ignore'},1,nspins);
spin_system.cce.pairs=struct('ids',{},'tensor',{},'retained',{});
spin_system.cce.omitted_pairs=zeros(0,2);
for n=1:nspins
    spin_system.cce.zeeman{n}=rotation*spin_system.inter.zeeman.matrix{n}*rotation.';
end

% Index the directed records and rotate the on-site terms
list=spin_system.inter.coupling.matrix;
from=cell2mat(list(:,1));
to=cell2mat(list(:,2));
index=sparse(from,to,1:size(list,1),nspins,nspins);
omit=false(size(list,1),1);
for r=find(from==to).'

    % Rotate significant on-site tensors and retain their strength labels
    n=from(r);
    tensor=list{r,3};
    if norm(tensor,2)>2*pi*spin_system.tols.inter_cutoff
        spin_system.cce.quadratic{n}=rotation*tensor*rotation.';
    end
    spin_system.cce.quadratic_strength{n}=spin_system.inter.coupling.strength{r,3};

end

% Flag periodic pairs with at least one recorded image inside the cutoff
near_image=[];
prox=spin_system.inter.proximity;
if isfinite(cutoff)&&~isempty(prox)&&~isempty(spin_system.inter.pbc)
    inside=cellfun(@(v)any(vecnorm(v,2,2)<=cutoff),prox(:,3));
    near_image=sparse(cell2mat(prox(:,1)),cell2mat(prox(:,2)),inside,nspins,nspins);
end

% Combine opposite directions in ascending unordered physical pair order
[k_ids,n_ids]=find(tril(index+index.',-1));
for p=1:numel(n_ids)

    % Accumulate both independently labelled directions
    n=n_ids(p);
    k=k_ids(p);
    tensor=zeros(3);
    retained=zeros(3);
    for direction=1:2

        % Retrieve the directed coupling and its aligned label
        if direction==1
            row=index(n,k);
        else
            row=index(k,n);
        end
        if row==0
            continue
        end
        value=list{row,3};
        if norm(value,2)<=2*pi*spin_system.tols.inter_cutoff
            continue
        end

        % Separate the stock isotropic and anisotropic numerical cutoffs
        isotropic=trace(value)/3;
        anisotropic=value-isotropic*eye(3);
        if abs(isotropic)<=2*pi*spin_system.tols.inter_cutoff
            isotropic=0;
        end
        [~,rank_one,rank_two]=mat2sphten(anisotropic);
        if norm(rank_one,2)<=spin_system.tols.liouv_zero&&...
           norm(rank_two,2)<=spin_system.tols.liouv_zero
            anisotropic=zeros(3);
        end
        value=isotropic*eye(3)+anisotropic;

        % Stock spherical pair convention transposes each ordered cell
        value=rotation*value.'*rotation.';
        part=retain_pair(value,spin_system.inter.coupling.strength{row,3});
        if direction==2
            value=value.';
            part=part.';
        end
        tensor=tensor+value;
        retained=retained+part;

    end

    % Apply only the explicitly requested physical distance cutoff
    if isfinite(cutoff)&&(norm(tensor,'fro')>0)

        % Check that both coordinates are available before screening
        if isempty(spin_system.inter.coordinates{n})||isempty(spin_system.inter.coordinates{k})
            error('finite interaction_cutoff requires coordinates for every coupled pair.');
        end

        % Screen the summed tensor only if every separation exceeds the cutoff
        if (isempty(near_image)||~(near_image(n,k)||near_image(k,n)))&&...
           (norm(spin_system.inter.coordinates{n}-spin_system.inter.coordinates{k},2)>cutoff)

            % Record the omitted pair and suppress both directed interactions
            spin_system.cce.omitted_pairs(end+1,:)=[n k];
            rows=[index(n,k) index(k,n)];
            omit(rows(rows>0))=true;
            tensor=zeros(3);
            retained=zeros(3);

        end

    end

    % A cancelled bare tensor can still have a nonzero retained part
    if any(tensor,'all')||any(retained,'all')
        spin_system.cce.pairs(end+1)=struct('ids',[n k],'tensor',tensor,'retained',retained);
    end

end

% Remove pruned directions and their aligned strength records
spin_system.inter.coupling.matrix(omit,:)=[];
spin_system.inter.coupling.strength(omit,:)=[];

% Bound tensor rotation and carrier subtraction
spin_system.cce.canonical_roundoff=0;
for n=1:nspins

    % Bound tensor rotation and carrier subtraction before small residuals
    scale=norm(spin_system.inter.zeeman.matrix{n},'fro')+...
          abs(spin_system.inter.basefrqs(n));
    spin_system.cce.canonical_roundoff=spin_system.cce.canonical_roundoff+27*eps*scale;

end

% Exclude execution-only options from the physical model fingerprint
physical=parameters;
for name={'checkpoint','retain_raw','convergence'}
    if isfield(physical.cce,name{1})
        physical.cce=rmfield(physical.cce,name{1});
    end
end
spin_system.cce.source_hash=md5_hash({spin_system.comp,spin_system.inter,spin_system.tols,...
                            physical,assumptions,formalism});

% Declare the validated direct domain rather than guessing new physics
spin_system.cce.direct_supported=ismember(assumptions{1},{'labframe','nmr','esr','deer','deer-zz'});
spin_system.cce.fallback_reason='';
if ~spin_system.cce.direct_supported
    spin_system.cce.fallback_reason='unvalidated assumption set';
end
if any(~cellfun(@isempty,spin_system.inter.giant.coeff))
    spin_system.cce.direct_supported=false;
    spin_system.cce.fallback_reason='giant-spin spherical terms';
end
if isfield(spin_system.inter,'modes')
    spin_system.cce.direct_supported=false;
    spin_system.cce.fallback_reason='spin-boson terms';
end
if strcmp(parameters.cce.backend,'direct')&&~spin_system.cce.direct_supported
    error('direct Hamiltonian is not validated for %s.',spin_system.cce.fallback_reason);
end

% Resolve the observed transition after compiling its native tensor model
if isfield(parameters,'transition')

    % Resolve the observed transition and check its storage requirements
    [spin_system.cce.transition,spin_system.cce.transition_meta]=cce_transition(spin_system,parameters,assumptions);
    dimension=numel(spin_system.cce.transition.alpha);
    if 32*dimension^2>spin_system.tols.cce_mem
        error('observed projectors exceed sys.tols.cce_mem.');
    end
    spin_system.cce.manifold_projectors.alpha=spin_system.cce.transition.alpha*spin_system.cce.transition.alpha';
    spin_system.cce.manifold_projectors.beta=spin_system.cce.transition.beta*spin_system.cce.transition.beta';

end

end

% Apply the stock Cartesian retention convention to an ordered pair
function tensor=retain_pair(tensor,strength)
switch strength

    case 'strong'

        % Retain every Cartesian component

    case 'secular'

        % Retain zero total Zeeman quantum order including antisymmetric xy
        value=(tensor(1,1)+tensor(2,2))/2;
        cross=(tensor(1,2)-tensor(2,1))/2;
        tensor=[value cross 0;-cross value 0;0 0 tensor(3,3)];

    case 'zz'

        % Retain the longitudinal product only
        tensor=diag([0 0 tensor(3,3)]);

    case 'z*'

        % Retain the first spin longitudinal components
        tensor(1:2,:)=0;

    case '*z'

        % Retain the second spin longitudinal components
        tensor(:,1:2)=0;

    case 'ignore'

        % Remove the entire ordered interaction
        tensor=zeros(3);

    otherwise

        % Leave unsupported domains for the stock backend
        tensor=zeros(3);

end

end

% Validate the compiler-owned geometry, representation, and numerical policy
function grumble(spin_system,parameters,assumptions)
if ~isstruct(spin_system)||~isscalar(spin_system)||~isfield(spin_system,'comp')||...
   ~isstruct(parameters)||~isscalar(parameters)||...
   ~all(isfield(parameters,{'observed','orientation','cce'}))
    error('cce_compile:input','Supply a Spinach system and native CCE parameters.');
end
if ~(ischar(assumptions)&&isrow(assumptions)&&~isempty(assumptions))&&...
   ~(iscell(assumptions)&&isrow(assumptions)&&~isempty(assumptions)&&ischar(assumptions{1}))
    error('cce_compile:assumptions','Supply explicit stock assume arguments.');
end
if ~isnumeric(parameters.orientation)||~isreal(parameters.orientation)||...
   ~isequal(size(parameters.orientation),[1 3])||any(~isfinite(parameters.orientation))
    error('cce_compile:orientation','Supply a finite 1-by-3 orientation in radians.');
end
for ids={parameters.observed,parameters.cce.bath_spins}
    value=ids{1};
    if ~isnumeric(value)||~isreal(value)||(~isempty(value)&&~isrow(value))||...
       any(~isfinite(value)|value<1|value>spin_system.comp.nspins|value~=fix(value))||...
       numel(unique(value))~=numel(value)
        error('cce_compile:spins','Supply distinct physical spin identifiers in rows.');
    end
end
if isempty(parameters.observed)||~isempty(intersect(parameters.observed,parameters.cce.bath_spins))
    error('cce_compile:spins','Observed spins must be nonempty and disjoint from the bath.');
end
if isfield(spin_system,'bas')&&...
   ~ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-liouv'})
    error('cce_compile:formalism','Only complete Zeeman representations are supported.');
end
end

