% Deterministic physical-spin partitions and bounded exact-patch adaptation.
% Syntax:
%
%   partition=cce_partition(spin_system,graph,parameters,pulse_sequence)
%
% Parameters:
%
%   spin_system                            - compiled spin system
%
%   graph                                  - physical bath connectivity
%
%   parameters.cce.groups                  - explicit groups for a user
%                                            partition
%
%   parameters.cce.expansion               - cluster expansion policy
%
%   parameters.cce.order                   - expansion order
%
%   parameters.cce.partition.mode          - 'user', 'coupling', 'spatial', or
%                                            'adaptive'
%
%   parameters.cce.partition.max_dimension - maximum Hilbert dimension of each
%                                            group and each exact patch
%
%   parameters.cce.partition.group_count   - number of spatial groups
%
%   parameters.cce.partition.max_rounds    - round limit for spatial or
%                                            adaptive partitioning
%
%   parameters.cce.partition.adaptive      - optional flag enabling adaptation.
%                                            This flag or adaptive mode
%                                            requires patches, patch_atol,
%                                            patch_rtol, pilot_configs,
%                                            heldout_configs, max_rounds, and
%                                            max_probes. Interlaced sampling
%                                            requires a fixed partition.
%
%   parameters.cce.partition.patches       - nonempty cell array of nonempty
%                                            rows of distinct bath IDs for
%                                            adaptive partitioning
%
%   pulse_sequence                         - experiment handle passed to
%                                            cce_evaluate
%
% Outputs:
%
%   partition - frozen groups of physical IDs, dimensions, completion flag,
%               mode, and pilot and validation diagnostics
%
% Note: completion checks patch agreement, not sample independence.
%       Supply separate pilot, validation, and production draws when
%       independence is required. Deterministic records may be reused.
%
% See also cce_clusters, cce_graph.
% Reference: https://doi.org/10.1103/PhysRevB.110.L220302
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_partition.m>

function partition=cce_partition(spin_system,graph,parameters,pulse_sequence)

% Validate native partition controls before constructing internal selections
grumble(spin_system,graph,parameters,pulse_sequence);

% Canonicalise physical group membership
p=parameters.cce.partition;
ids=graph.bath_ids;
[~,positions]=ismember(ids,1:spin_system.comp.nspins);
dims=spin_system.comp.mults(positions);
groups=num2cell(ids);
if isfield(parameters.cce,'groups')&&~isempty(parameters.cce.groups)
    groups=cellfun(@sort,parameters.cce.groups,'UniformOutput',false);
end
[~,order]=sort(cellfun(@min,groups));
groups=groups(order);

% Initialise partition diagnostics
diagnostics=struct('probes',0,'rounds',0,'reason','',...
                   'pilot_error',[],'heldout_error',[]);
complete=true;

% Merge strongest inter-group edges with physical-ID tie breaking
if strcmp(p.mode,'coupling')

    % Repeat until no admissible edge remains
    while true

        % Map bath sites to their current groups
        edges=zeros(0,4);
        [~,sites]=ismember([groups{:}],ids);
        ng=numel(groups);
        vertices=cell(size(groups));
        for k=1:ng
            vertices{k}=repmat(k,size(groups{k}));
        end

        % Find coupled group pairs from the sparse site membership map
        group=sparse(sites,[vertices{:}],1,numel(ids),ng);
        [left,right]=find(triu(group.'*spones(graph.pair_norm)*group,1));
        for k=1:numel(left)

            % Identify the two groups joined by this edge
            a=left(k);
            b=right(k);
            if dimension([groups{a} groups{b}],ids,dims)<=p.max_dimension

                % Score the admissible merge by its inter-group coupling norm
                [~,ia]=ismember(groups{a},ids);
                [~,ib]=ismember(groups{b},ids);
                strength=norm(graph.pair_norm(ia,ib),'fro');
                edges(end+1,:)=[-strength min(groups{a}) a b]; %#ok<AGROW>

            end

        end

        % Stop merging when no coupled pair fits the dimension limit
        if isempty(edges)
            break;
        end

        % Merge the strongest admissible pair
        edges=sortrows(edges,[1 2 4]);
        a=edges(1,3);
        b=edges(1,4);
        groups{a}=sort([groups{a} groups{b}]);
        groups(b)=[];

    end

end

% Assign farthest-first spatial seeds subject to exact Hilbert capacities
if strcmp(p.mode,'spatial')&&~isempty(ids)

    % Start the seed list at the first site
    xyz=vertcat(spin_system.inter.coordinates{positions});
    seeds=1;
    for k=2:p.group_count

        % Find the site farthest from its nearest seed
        distance=inf(numel(ids),1);
        for j=seeds
            distance=min(distance,sum((xyz-xyz(j,:)).^2,2));
        end
        distance(seeds)=-inf;
        [~,next]=max(distance);
        seeds(end+1)=next; %#ok<AGROW>

    end

    % Initialise each group with its seed
    groups=cell(1,p.group_count);
    for k=1:p.group_count
        groups{k}=ids(seeds(k));
    end
    for k=setdiff(1:numel(ids),seeds,'stable')

        % Try seeds in order of increasing distance
        [~,order]=sort(sum((xyz(seeds,:)-xyz(k,:)).^2,2));
        placed=false;
        for g=order.'
            if dimension([groups{g} ids(k)],ids,dims)<=p.max_dimension
                groups{g}=sort([groups{g} ids(k)]);
                placed=true;
                break;
            end
        end

        % Reject a site that fits within none of the spatial groups
        if ~placed
            error('cce_partition:capacity','Spatial group capacity is insufficient.');
        end

    end

    % Accept only strict centroid-objective improvements within the swap budget
    for r=1:p.max_rounds

        % Evaluate the current grouping before testing swaps
        improved=false;
        old=spatial_objective(groups,ids,xyz);
        for a=1:numel(groups)

            % Visit partner groups after the first group
            for b=a+1:numel(groups)

                % Test exchanges between the two groups
                for x=groups{a}

                    % Pair this site with each site in the other group
                    for y=groups{b}

                        % Construct the partition after exchanging two sites
                        candidate=groups;
                        candidate{a}=sort([setdiff(groups{a},x) y]);
                        candidate{b}=sort([setdiff(groups{b},y) x]);
                        if max(cellfun(@(g)dimension(g,ids,dims),candidate))<=p.max_dimension&&...
                           spatial_objective(candidate,ids,xyz)<old
                            groups=candidate;
                            improved=true;
                            break;
                        end

                    end

                    % Stop testing sites after an accepted swap
                    if improved
                        break;
                    end

                end

                % Stop testing partner groups after accepting a swap
                if improved
                    break;
                end

            end

            % End the search for this round after a swap
            if improved
                break;
            end

        end

        % Record the round and stop if no swap improved the objective
        diagnostics.rounds=r;
        if ~improved
            break;
        end

    end

    % Flag the round ceiling after a successful last swap
    if improved
        complete=false;
        diagnostics.reason='spatial_iteration_ceiling';
    end

end

% Run optional fixed-pilot adaptation before freezing the production partition
adaptive=strcmp(p.mode,'adaptive')||(isfield(p,'adaptive')&&p.adaptive);
if adaptive&&complete

    % Both cohorts remain resident throughout pilot selection and validation
    pilot=p.pilot_configs;
    heldout=p.heldout_configs;
    metadata=whos('pilot','heldout');
    count=min(numel(p.patches)*(numel(pilot)+numel(heldout)),p.max_probes);
    bytes=sum([metadata.bytes])+3*8*count;
    if ~isfinite(bytes)||bytes>spin_system.tols.cce_mem
        error('cce_partition:memory',...
              'Pilot and held-out configurations exceed sys.tols.cce_mem.');
    end

    % Measure the pilot error for the initial groups
    [objective,errors,used,valid]=patches(groups,p.pilot_configs,0);
    diagnostics.probes=used;
    diagnostics.pilot_error=errors;
    complete=valid&&objective<=1;
    for r=1:p.max_rounds

        % Stop adaptation if the pilot criterion is met or the probe is invalid
        if complete||~valid
            break;
        end

        % Initialise the best candidate for this round
        best=objective;
        accepted=false;
        selected=groups;
        selected_errors=errors;
        for a=1:numel(groups)

            % Visit each later group as a merge partner
            for b=a+1:numel(groups)

                % Skip merges that exceed the capacity
                if dimension([groups{a} groups{b}],ids,dims)>p.max_dimension
                    continue;
                end

                % Evaluate the merged partition on the pilot cohort
                candidate=groups;
                candidate{a}=sort([groups{a} groups{b}]);
                candidate(b)=[];
                [value,candidate_errors,used,valid]=patches(candidate,p.pilot_configs,diagnostics.probes);
                diagnostics.probes=used;
                if ~valid
                    break;
                end

                % Allow bounded progress through unresolved intermediate reductions
                if value<best||(isinf(value)&&isinf(best)&&~accepted)

                    % Retain this merge and its pilot errors
                    best=value;
                    selected=candidate;
                    accepted=true;
                    selected_errors=candidate_errors;

                end

            end

            % Stop testing merges if the probe is invalid
            if ~valid
                break;
            end

        end

        % Record the round, stop on no accepted merge or an invalid probe
        diagnostics.rounds=r;
        if ~valid||~accepted
            break;
        end

        % Adopt the selected merge and check its pilot error against tolerance
        groups=selected;
        objective=best;
        errors=selected_errors;
        diagnostics.pilot_error=errors;
        complete=objective<=1;

    end

    % Require all held-out spin_configs to pass using the frozen pilot-selected groups
    if complete

        % Validate the frozen groups on held-out configurations
        [held,errors,used,valid]=patches(groups,p.heldout_configs,diagnostics.probes);
        diagnostics.heldout_error=errors;
        diagnostics.probes=used;
        complete=valid&&held<=1;
        if ~complete
            diagnostics.reason='heldout_failure_or_probe_ceiling';
        end

    else

        % Record failure to meet the pilot criterion
        diagnostics.reason='patch_tolerance_or_round_probe_dimension_ceiling';

    end

end

% Return canonical groups and expose exhausted validation budgets explicitly
[~,order]=sort(cellfun(@min,groups));
groups=groups(order);
partition=struct('groups',{groups},'dimensions',cellfun(@(g)dimension(g,ids,dims),groups),...
                 'complete',complete,'diagnostics',diagnostics,'mode',p.mode);

% Evaluate exact patches against the production group expansion
function [objective,errors,used,valid]=patches(candidate,spin_configs,used)

    % Choose the same group order as production
    objective=0;
    errors=[];
    valid=true;
    evaluation=parameters;
    evaluation.cce.groups=candidate;
    evaluation.cce.expansion='standard';
    if strcmp(parameters.cce.expansion,'disjoint')
        evaluation.cce.order=1;
    end
    if strcmp(parameters.cce.expansion,'disjoint_inter')
        evaluation.cce.order=2;
    end

    % Reserve checkpoint ownership for the production scheduler
    if isfield(evaluation.cce,'checkpoint')
        evaluation.cce=rmfield(evaluation.cce,'checkpoint');
    end

    % Compare every declared patch with the downward-closed group expansion
    for n=1:numel(p.patches)

        % Check the patch dimension
        sites=p.patches{n};
        if dimension(sites,ids,dims)>p.max_dimension
            valid=false;
            objective=inf;
            return;
        end

        % Restrict the candidate partition to this patch
        local=evaluation;
        local.cce.bath_spins=sites;
        local.cce.groups=cellfun(@(g)intersect(g,sites),candidate,'UniformOutput',false);
        local.cce.groups=local.cce.groups(~cellfun(@isempty,local.cce.groups));
        local_graph=cce_graph(spin_system,local);
        family=cce_clusters(spin_system,local_graph,local);

        % Determine the number of output components
        dc=prod(spin_system.comp.mults(parameters.observed));
        components=1;
        if isfield(parameters,'output')&&strcmp(parameters.output,'density')
            components=dc^2;
        elseif isfield(parameters,'coil')&&iscell(parameters.coil)
            components=numel(parameters.coil);
        end

        % Check storage for the patch records
        times=parameters.times;
        bytes=3*(numel(family)+2)*...
              (numel(times)*(25*components+16*dc^2)+1024);
        if ~isfinite(bytes)||bytes>spin_system.tols.cce_mem
            error('cce_partition:memory',...
                  'Patch cluster records exceed sys.tols.cce_mem.');
        end

        % Prepare the reference clusters and locate the full patch
        empty=struct('id',0,'sites',[]);
        whole=struct('id',1,'sites',sort(sites));
        full=find(arrayfun(@(entry)isequal(sort(entry.sites),sort(sites)),family),1);
        for s=1:numel(spin_configs)

            % Respect the probe budget before evaluating this configuration
            if used>=p.max_probes
                valid=false;
                objective=inf;
                return;
            end

            % Evaluate the empty cluster and the complete patch
            used=used+1;
            state=spin_configs(s);
            state.weight=1;
            baseline=cce_evaluate(spin_system,empty,state,pulse_sequence,evaluation);
            exact=cce_evaluate(spin_system,whole,state,pulse_sequence,evaluation);

            % Evaluate the cluster family for the same configuration
            records=repmat(baseline,1,numel(family));
            for c=1:numel(family)
                records(c)=cce_evaluate(spin_system,family(c),state,pulse_sequence,evaluation);
            end

            % Score all times using exact complete patches without auxiliary denominators
            if ~isempty(full)

                % Use the full patch record directly
                reduced=records(full);

            elseif isempty(sites)

                % Use the baseline for an empty patch
                reduced=baseline;

            else

                % Score unresolved trials as infinite errors before production
                local.cce.zero_policy='mask';
                reduced=cce_reduce(spin_system,{[baseline records]},family,local);

            end

            % Scale pointwise differences by the patch tolerance
            difference=abs(reduced.value-exact.value);
            tolerance=p.patch_atol+p.patch_rtol*abs(exact.value);
            ratio=difference./tolerance;
            ratio(tolerance==0&difference==0)=0;
            if any(~reduced.valid|~exact.valid|~isfinite(ratio),'all')
                objective=inf;
            else
                objective=max(objective,max(ratio,[],'all'));
            end

            % Retain the largest absolute discrepancy
            errors(end+1)=max(difference,[],'all'); %#ok<AGROW>

        end

    end

end

end

% Measure the exact retained bath Hilbert dimension
function value=dimension(sites,ids,dims)

% Look up the multiplicities of the requested sites
[~,index]=ismember(sites,ids);
value=prod(dims(index));

end

% Sum squared Euclidean distances from each physical group's centroid
function objective=spatial_objective(groups,ids,xyz)

% Accumulate squared distances within each group
objective=0;
for k=1:numel(groups)
    [~,index]=ismember(groups{k},ids);
    coordinates=xyz(index,:);
    objective=objective+sum((coordinates-mean(coordinates,1)).^2,'all');
end

end

% Recognise a finite scalar integer at or above the declared lower bound
function valid=integer(value,lower)

% Test integrality and the inclusive lower bound
valid=isnumeric(value)&&isreal(value)&&isscalar(value)&&isfinite(value)&&...
      value>=lower&&mod(value,1)==0;

end

% Recognise a finite nonnegative absolute or relative tolerance
function valid=tolerance(value)

% Test finiteness and nonnegativity
valid=isnumeric(value)&&isreal(value)&&isscalar(value)&&isfinite(value)&&value>=0;

end

% Validate declared group membership and partition bounds
function grumble(spin_system,graph,parameters,pulse_sequence)
if ~isstruct(spin_system)||~isscalar(spin_system)||~isfield(spin_system,'cce')||...
   ~isstruct(graph)||~isscalar(graph)||~all(isfield(graph,{'bath_ids','pair_norm'}))||...
   ~isa(pulse_sequence,'function_handle')||...
   ~isstruct(parameters)||~isscalar(parameters)||~isfield(parameters,'cce')||...
   ~isstruct(parameters.cce)||~isscalar(parameters.cce)||...
   ~all(isfield(parameters.cce,{'partition','order','expansion','approximation'}))||...
   ~isstruct(parameters.cce.partition)||~isscalar(parameters.cce.partition)
    error('Canonical spin_system, graph, and scalar partition parameters are required.');
end
parameters=parameters.cce;
p=parameters.partition;
ids=graph.bath_ids;
if ~all(isfield(p,{'mode','max_dimension'}))||~ischar(p.mode)||...
   ~ismember(p.mode,{'user','coupling','spatial','adaptive'})||~integer(p.max_dimension,1)
    error('A recognised partition mode and finite positive integer dimension are required.');
end
if isfield(p,'adaptive')&&(~islogical(p.adaptive)||~isscalar(p.adaptive))
    error('partition.adaptive must be a logical scalar.');
end
if ~isnumeric(ids)||~isreal(ids)||(~isempty(ids)&&~isrow(ids))||...
   any(~isfinite(ids)|ids<1|mod(ids,1)~=0)||numel(unique(ids))~=numel(ids)
    error('Bath IDs must be distinct positive integers in a row.');
end
[found,index]=ismember(ids,1:spin_system.comp.nspins);
if any(~found)||any(spin_system.comp.mults(index)>p.max_dimension)
    error('A bath spin is missing or exceeds the partition capacity.');
end
if ~isnumeric(graph.pair_norm)||~isreal(graph.pair_norm)||...
   ~isequal(size(graph.pair_norm),[numel(ids) numel(ids)])||...
   any(~isfinite(nonzeros(graph.pair_norm)))||any(graph.pair_norm<0,'all')
    error('Physical pair norms must be a finite nonnegative square array.');
end
if 3*(32*nnz(graph.pair_norm)+16*numel(ids))>spin_system.tols.cce_mem
    error('cce_partition:memory',...
          'Partition graph and candidate storage exceed sys.tols.cce_mem.');
end
if isfield(parameters,'groups')&&~isempty(parameters.groups)
    groups=parameters.groups;
    if ~iscell(groups)||~isrow(groups)||any(cellfun(@(g)~isnumeric(g)||...
       ~isreal(g)||~isrow(g)||isempty(g)||any(~isfinite(g)|g<1|mod(g,1)~=0),groups))||...
       ~isequal(sort([groups{:}]),sort(ids))||...
       any(cellfun(@(g)dimension(g,ids,spin_system.comp.mults(index)),groups)>p.max_dimension)
        error('Groups must partition physical bath IDs within capacity.');
    end
end
if strcmp(p.mode,'spatial')
    if ~all(isfield(p,{'group_count','max_rounds'}))||~integer(p.group_count,0)||...
       p.group_count>numel(ids)||(~isempty(ids)&&p.group_count<1)||...
       ~integer(p.max_rounds,1)||any(cellfun(@isempty,spin_system.inter.coordinates(index)))
        error('Spatial grouping requires finite coordinates, group count, and round ceiling.');
    end
end
if strcmp(p.mode,'adaptive')||(isfield(p,'adaptive')&&p.adaptive)
    if isfield(parameters,'interlaced')
        error('cce_partition:interlaced','Adaptive partitioning does not support interlaced sampling.');
    end
    needed={'patch_atol','patch_rtol','max_rounds','max_probes','patches',...
            'pilot_configs','heldout_configs'};
    if ~all(isfield(p,needed))||~tolerance(p.patch_atol)||~tolerance(p.patch_rtol)||...
       ~integer(p.max_rounds,1)||~integer(p.max_probes,1)||...
       ~iscell(p.patches)||isempty(p.patches)||~isstruct(p.pilot_configs)||...
       isempty(p.pilot_configs)||~isstruct(p.heldout_configs)||isempty(p.heldout_configs)
        error('Adaptive grouping requires finite bounds, patches, pilot, and held-out spin_configs.');
    end
    for k=1:numel(p.patches)
        sites=p.patches{k};
        if ~isnumeric(sites)||~isreal(sites)||~isrow(sites)||isempty(sites)||...
           numel(unique(sites))~=numel(sites)||any(~ismember(sites,ids))
            error('Invalid exact patch physical IDs.');
        end
    end
end
end

