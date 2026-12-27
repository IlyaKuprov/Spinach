% Compile an overlapping nearest-neighbour proton-cluster expansion.
% Syntax:
%
%          spin_system=lcce_compile(spin_system,order,pair_cutoff)
%
% Parameters:
%
%    spin_system - create() output: one electron followed by protons in
%                  file order, positions in Angstrom, common proton Zeeman
%                  tensor, and no relaxation or exchange. Set prox_cutoff=0;
%                  supply only the electron-proton coupling tensors.
%
%    order       - integer size of each nearest-proton neighbourhood, 2..8,
%                  no larger than the proton count
%
%    pair_cutoff - positive scalar proton-proton cutoff in Angstrom,
%                  inclusive
%
% Outputs:
%
%    spin_system - updated system with the family in spin_system.lcce
%
% Each proton generates one neighbourhood; duplicates are identified as
% unordered sets. All subsets and all pairs inside the cutoff contribute
% once. Integer powers convert this product of irreducible factors into
% a product of raw echoes; zero-power raw echoes are not needed.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=lcce_compile.m>

function spin_system=lcce_compile(spin_system,order,pair_cutoff)

% Check consistency
grumble(spin_system,order,pair_cutoff);

% Keep physical file order to resolve distance ties and attribute raw echoes
xyz=vertcat(spin_system.inter.coordinates{2:end});
n_protons=size(xyz,1);
if size(unique(xyz,'rows'),1)~=n_protons
    error('proton coordinates must be distinct.');
end
nearest=zeros(n_protons,order);
for k=1:n_protons
    [~,row]=mink(sum((xyz-xyz(k,:)).^2,2),order);
    nearest(k,:)=sort(row);
end
[top,first]=unique(nearest,'rows','first');

% Include every pair within the cutoff, even outside the nearest clusters
[from,to]=nearby_points(xyz,xyz,pair_cutoff);
edges=[from(from<to) to(from<to)];
sites=cell(order,1);
powers=cell(order,1);
counts=zeros(1,order);
for k=order:-1:2

    % Form this layer of the downward closure
    choices=nchoosek(1:order,k);
    rows=cell(size(choices,1),1);
    for n=1:numel(rows)
        rows{n}=top(:,choices(n,:));
    end
    rows=vertcat(rows{:});
    if k==2
        rows=[rows;edges]; %#ok<AGROW>
    end
    rows=unique(rows,'rows');
    counts(k)=size(rows,1);

    % One copy of each irreducible factor, less those present in larger raw echoes
    weights=ones(size(rows,1),1);
    for n=k+1:order

        % Accumulate powers of nonzero supersets onto their k-subsets
        choices=nchoosek(1:n,k);
        for j=1:size(choices,1)
            [~,idx]=ismember(sites{n}(:,choices(j,:)),rows,'rows');
            weights=weights-accumarray(idx,powers{n},size(weights));
        end

    end

    % Keep only raw signals needed by the final product
    keep=(weights~=0);
    sites{k}=rows(keep,:);
    powers{k}=weights(keep);
    if k==2
        spin_system.lcce.bonds=rows;
    end

end

% Map top-level raw signals to the first proton that generated each cluster
[~,top_rows]=ismember(top,sites{order},'rows');
spin_system.lcce.centres=zeros(size(sites{order},1),1);
spin_system.lcce.centres(top_rows)=first;
spin_system.lcce.sites=sites;
spin_system.lcce.powers=powers;
spin_system.lcce.counts=counts;

end

% Consistency enforcement
function grumble(spin_system,order,pair_cutoff)
if ~isstruct(spin_system)||~isfield(spin_system,'comp')||...
   ~strcmp(spin_system.comp.isotopes{1},'E')||...
   ~all(strcmp(spin_system.comp.isotopes(2:end),'1H'))||...
   any(cellfun(@isempty,spin_system.inter.coordinates))||...
   ~isempty(spin_system.rlx.theories)||~isscalar(spin_system.chem.parts)
    error('one located electron and a located proton bath without relaxation or exchange are required.');
end
if ~isempty(spin_system.inter.pbc)
    error('lcce_compile:periodic','Local CCE requires an isolated spin system with empty inter.pbc.');
end
if ~isnumeric(order)||~isreal(order)||~isscalar(order)||~ismember(order,2:8)||...
   order>=spin_system.comp.nspins
    error('order must be an integer from 2 to 8 not exceeding the proton count.');
end
if ~isnumeric(pair_cutoff)||~isreal(pair_cutoff)||~isscalar(pair_cutoff)||...
   ~isfinite(pair_cutoff)||pair_cutoff<=0
    error('pair_cutoff must be a finite positive distance in Angstrom.');
end
pairs=spin_system.inter.coupling.matrix;
ids=sort(reshape(cell2mat(pairs(:,1:2)),[],2),2);
if spin_system.tols.prox_cutoff~=0||any(ids(:,1)~=1)||...
   ~isequal(sort(ids(:,2)),(2:spin_system.comp.nspins).')
    error('set prox_cutoff=0 and supply one hyperfine tensor per proton, with no other couplings.');
end
shifts=spin_system.inter.zeeman.matrix(2:end);
if ~all(cellfun(@(z)isequal(z,shifts{1}),shifts))
    error('a common proton Zeeman interaction is required.');
end
end

