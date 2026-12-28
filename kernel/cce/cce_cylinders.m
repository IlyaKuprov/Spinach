% Resolve maximal interlaced conditioning cylinders and their sizes. Syntax:
%
%   [cylinders,counts]=cce_cylinders(mults,sites,clusters,bath,spec)
%
% Parameters:
%
%   mults                - row of spin multiplicities
%
%   sites                - target spin indices, empty for the reference
%
%   clusters             - cluster family with physical site indices
%
%   bath                 - row of bath spin indices
%
%   spec.condition_sites - optional non-empty cell of vectors of unique
%                          bath spin indices, empty sets allowed. If
%                          omitted, use the target's superclusters
%
% Outputs:
%
%   cylinders - cell of maximal conditioning site sets
%
%   counts    - product state counts before merging overlapping rows
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_cylinders.m>

function [cylinders,counts]=cce_cylinders(mults,sites,clusters,bath,spec)

% Check consistency
grumble(mults,sites,clusters,bath,spec);

% Resolve the supplied cylinders or the selected supercluster family
if isfield(spec,'condition_sites')

    % Use the supplied conditioning sites
    cylinders=spec.condition_sites;

else

    % Collect the site sets of superclusters
    included=arrayfun(@(parent)all(ismember(sites,parent.sites)),clusters);
    cylinders={sites};
    if any(included)
        cylinders={clusters(included).sites};
    end

end

% Remove contained cylinders before charging the explicit enumeration budget
keep=true(size(cylinders));
for j=1:numel(cylinders)

    % Retain only the first occurrence of each maximal cylinder
    for k=1:numel(cylinders)
        if j~=k&&all(ismember(cylinders{j},cylinders{k}))&&...
           (numel(cylinders{j})<numel(cylinders{k})||j>k)
            keep(j)=false;
        end
    end

end

% Count the enumerated states before allocating storage
cylinders=cylinders(keep);
dimensions=mults(bath);
counts=cellfun(@(set_ids)prod(dimensions(ismember(bath,set_ids))),cylinders);

end

% Consistency enforcement
function grumble(mults,sites,clusters,bath,spec)
if ~isnumeric(mults)||~isnumeric(sites)||~isnumeric(bath)||...
   (~isempty(clusters)&&(~isstruct(clusters)||~isfield(clusters,'sites')))||...
   ~isstruct(spec)||~isscalar(spec)
    error('cce_cylinders:input','Spin multiplicities, site indices, cluster family and interlaced settings required.');
end
if isfield(spec,'condition_sites')
    if ~iscell(spec.condition_sites)||isempty(spec.condition_sites)
        error('cce_cylinders:sites','Supply a non-empty cell of conditioning site sets.');
    end
    for k=1:numel(spec.condition_sites)
        ids=spec.condition_sites{k};
        if ~isnumeric(ids)||~isreal(ids)||(~isempty(ids)&&~isvector(ids))||...
           ~all(ismember(ids,bath),'all')||numel(unique(ids))~=numel(ids)
            error('cce_cylinders:sites','Each conditioning set must contain distinct bath spin indices.');
        end
    end
end
end

