% Generate or append a finite spin bath in native Spinach input units.
%
% Syntax:
%
%             [sys,inter,bath]=spin_bath(sys,inter,specification)
%
% Parameters:
%
%   sys           - native input structure; magnet is in tesla, isotopes
%                   is a cell row (or absent for an initially empty system)
%   inter         - native interaction structure; existing coordinates must
%                   be a cell row of Angstrom coordinate rows
%   specification - scalar structure: mode is explicit, lattice, or random;
%                   isotopes is a cell row; coordinates_A/cell_A/bounds_A
%                   are in Angstrom; tensors_Hz/pairs_Hz are in Hz. Geometry,
%                   occupancy, groups, frames, and random seed are explicit.
%                   magnetic is not accepted: sys.magnet owns the field.
%                   No material, polarisation, or quadrupole is inferred.
%
% Outputs:
%
%   sys,inter     - augmented native inputs, preserving existing properties
%   bath          - generated geometry and occupancy; ids/groups retain the
%                   candidate-site labels, spins/spin_groups are physical
%                   indices in the augmented sys. Seeded draws use a local
%                   stream and do not alter MATLAB's global random stream.
%
% Existing inter.r1_rates and inter.r2_rates are not extended.
% Before calling create, append one rate to each table per retained
% spin in bath.spins order. Use zero only for an absent relaxation
% contribution.
%
% Native pair tensors remain in Hz; create converts them to rad/s once.
% Local tensors_Hz are converted to native shielding/g-tensor units before
% create. The construction formulas retain the finite-bath conventions.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=spin_bath.m>

function [sys,inter,bath]=spin_bath(sys,inter,specification)

% Check native ownership and the finite-bath specification
grumble(sys,inter,specification);

% Generate the finite bath using the authoritative native magnetic field
s=specification;
s.magnetic=sys.magnet;
stream=[];
if isfield(s,'seed')
    stream=RandStream('mt19937ar','Seed',s.seed);
end

% Construct deterministic candidate positions
switch s.mode

    case 'explicit'

        % Use the supplied Cartesian sites
        xyz=s.coordinates_A;
        origin=1:size(xyz,1);

    case 'lattice'

        % Enumerate lattice translations
        [x,y,z]=ndgrid(0:s.repeats(1)-1,0:s.repeats(2)-1,0:s.repeats(3)-1);
        shifts=[x(:) y(:) z(:)];
        xyz=zeros(0,3);
        origin=[];

        % Replicate each fractional site in every translated cell
        for n=1:size(shifts,1)
            xyz=[xyz;(s.fractional+shifts(n,:))*s.cell_A]; %#ok<AGROW>
            origin=[origin 1:size(s.fractional,1)]; %#ok<AGROW>
        end

    case 'random'

        % Measure the active dimensions of the packing region
        span=diff(s.bounds_A,1,1);
        active=span>0;
        measure=prod(span(active)*1e-10);

        % Determine the requested number of sites
        if isfield(s,'count'), count=s.count;
        else
            count=round(s.density*measure);
        end

        % Allocate the packing array and initialise counters
        xyz=zeros(count,3);
        accepted=0;
        attempts=0;

        % Draw candidate positions until the bath is full or attempts run out
        while accepted<count&&attempts<s.max_attempts

            % Draw a trial position within the bounds
            candidate=s.bounds_A(1,:)+rand(stream,1,3).*span;
            attempts=attempts+1;

            % Reject candidates inside the exclusion distance
            if isfield(s,'exclusion_A')&&accepted>0&&...
               any(vecnorm(xyz(1:accepted,:)-candidate,2,2)<s.exclusion_A)
                continue;
            end

            % Store the accepted position
            accepted=accepted+1;
            xyz(accepted,:)=candidate;

        end

        % Require the requested number of sites
        if accepted<count
            error('spin_bath:packing','Random packing attempt ceiling reached.');
        end

        % Use a common origin index for random sites
        origin=ones(1,count);

    otherwise

        % Reject unsupported bath geometries
        error('Invalid bath specification.');

end

% Expand site properties and preserve pre-deletion identities
ids=1:size(xyz,1);
species=s.isotopes;
if isscalar(species), species=repmat(species,1,numel(ids));
elseif numel(species)~=numel(ids)
    species=species(origin);
end

% Expand occupancies to individual sites
prob=[];
if isfield(s,'occupancy')
    prob=s.occupancy;
    if size(prob,1)==1, prob=repmat(prob,numel(ids),1);
    elseif size(prob,1)~=numel(ids)
        prob=prob(origin,:);
    end
end

% Apply explicitly specified frame transformations
rotation=eye(3);
translation=zeros(1,3);
if isfield(s,'rotation')
    rotation=s.rotation;
end
if isfield(s,'translation_A')
    translation=s.translation_A;
end
xyz=xyz*rotation.'+translation;

% Delete sites and apply multi-centre shell union selection
keep=true(size(ids));
if isfield(s,'remove_ids')
    keep=~ismember(ids,s.remove_ids);
end
if isfield(s,'selection')

    % Include sites lying in at least one closed shell
    selected=false(size(ids));
    for n=1:size(s.selection.centres_A,1)
        distance=vecnorm(xyz-s.selection.centres_A(n,:),2,2).';
        selected=selected|((distance>=s.selection.inner_A)&(distance<=s.selection.outer_A));
    end

    % Honour explicit site deletions
    keep=keep&selected;

end

% Restrict site data to the selection
ids=ids(keep);
xyz=xyz(keep,:);
species=species(keep);
if ~isempty(prob)
    prob=prob(keep,:);
end

% Reject coincident retained sites
if size(unique(xyz,'rows'),1)~=size(xyz,1)
    error('spin_bath:duplicates','Duplicate positions.');
end

% Construct weighted isotopologues before choosing a physical realisation
configs=struct('ids',{},'isotopes',{},'weight',{},'multiplicities',{});
if isfield(s,'configurations')

    % Restrict each supplied configuration to the selected sites
    for n=1:numel(s.configurations)
        names=s.configurations(n).isotopes(keep);
        configs(n)=configuration(ids,names,s.configurations(n).weight);
    end

elseif isfield(s,'isotopologues')

    % Require probabilities for isotopologue construction
    if isempty(prob)
        error('Isotopologue enumeration requires occupancy.');
    end

    % Select the enumeration or sampling procedure
    options=s.isotopologues;
    if strcmp(options.mode,'enumerate')

        % Start with an empty configuration of unit weight
        states={cell(1,0)};
        weights=1;

        % Extend the configurations by one site at a time
        for n=1:numel(ids)

            % Select the isotope and vacancy choices with nonzero probability
            p=[prob(n,:) 1-sum(prob(n,:))];
            choices=find(p>0);

            % Enforce the configuration limit before extending the states
            if numel(states)*numel(choices)>options.max_configurations
                error('spin_bath:configurations','Enumeration ceiling reached.');
            end

            % Prepare to collect the extended configurations and their weights
            next={};
            next_weights=[];

            % Extend each configuration by every allowed choice and weight it
            for a=1:numel(states)
                for b=choices
                    labels=[s.species {''}];
                    next{end+1}=[states{a} labels(b)]; %#ok<AGROW>
                    next_weights(end+1)=weights(a)*p(b); %#ok<AGROW>
                end
            end

            % Advance to the extended configurations
            states=next;
            weights=next_weights;

        end

    else

        % Allocate equally weighted samples
        states=cell(1,options.count);
        weights=ones(1,options.count)/options.count;

        % Draw independent site occupations for each sample
        for n=1:options.count
            states{n}=draw(prob,s.species,stream);
        end

    end

    % Store the occupied sites and their multiplicities
    for n=1:numel(states)
        configs(n)=configuration(ids,states{n},weights(n));
    end

end

% Sample occupancy only for a requested single physical realisation
if ~isempty(prob)&&isempty(configs)
    species=draw(prob,s.species,stream);
end

% Select the physical species and occupied sites
if ~isempty(configs)
    chosen=configs(1);
    active=ismember(ids,chosen.ids);
    species=chosen.isotopes;
else
    active=~cellfun(@isempty,species);
    species=species(active);
end

% Preserve candidate identities before selecting occupied sites
candidate_ids=ids;
candidate_xyz=xyz;
ids=ids(active);
xyz=xyz(active,:);

% Translate the selected realisation to native Spinach inputs
added_inter.coordinates=mat2cell(xyz,ones(size(xyz,1),1),3).';
if isfield(s,'tensors_Hz')

    % Allocate native Zeeman tensors for the retained sites
    added_inter.zeeman.matrix=cell(1,numel(ids));

    % Convert each rotated tensor to native units
    for n=1:numel(ids)

        % Select the original site tensor and rotate it
        tensor=s.tensors_Hz(:,:,ids(n));
        tensor=rotation*tensor*rotation.';

        % Invert create's native Zeeman convention for the total Hz tensor
        frequency=-spin(species{n})*s.magnetic;

        % Choose the Zeeman tensor conversion by base frequency and spin type
        if frequency==0

            % Reject a nonzero tensor at zero base frequency, else store zero
            if any(tensor,'all')
                error('spin_bath:zero_field','Nonzero local Hz tensors require a nonzero magnetic field.');
            end
            added_inter.zeeman.matrix{n}=zeros(3);

        elseif species{n}(1)=='E'

            % Convert the electron tensor using the free-electron g factor
            constants=tolerances(struct('sys',struct('output','hush','enable',{{}})),struct());
            added_inter.zeeman.matrix{n}=2*pi*tensor*constants.tols.freeg/frequency;

        else

            % Convert the nuclear Zeeman tensor to a native shift tensor in ppm
            added_inter.zeeman.matrix{n}=1e6*(2*pi*tensor/frequency-eye(3));

        end

    end

    % Record Hz as the source unit in the generated Zeeman metadata
    added_inter.zeeman.units='Hz';

end

% Construct requested pair interactions
if isfield(s,'pairs_Hz')

    % Allocate the generated coupling table
    added_inter.coupling.matrix=cell(numel(ids),numel(ids));

    % Match specified pairs against the retained sites
    for n=1:numel(s.pairs_Hz)

        % Locate both members of the pair
        [present,index]=ismember(s.pairs_Hz(n).ids,ids);

        % Store a rotated tensor only for retained pairs
        if all(present)

            % Expand scalar couplings to isotropic tensors
            tensor=s.pairs_Hz(n).tensor;
            if isscalar(tensor)
                tensor=tensor*eye(3);
            end

            % Rotate into the specified frame
            added_inter.coupling.matrix{index(1),index(2)}=rotation*tensor*rotation.';

        end

    end

end

% Return explicit provenance, occupancy, and immutable physical group labels
bath.schema_version=1;
bath.ids=ids;
bath.coordinates_A=xyz;
bath.isotopes=species;
bath.configurations=configs;
bath.candidate_ids=candidate_ids;
bath.candidate_coordinates_A=candidate_xyz;
bath.rotation=rotation;
bath.translation_A=translation;
bath.configuration_selection=1;
if isempty(configs)
    bath.configuration_selection=[];
end

% Record the retained groups and native units
bath.groups=num2cell(ids);
bath.units=struct('coordinates','angstrom','couplings','Hz');
if isfield(s,'groups')

    % Intersect the specified groups with the retained IDs
    bath.groups=cellfun(@(g)intersect(g,ids,'stable'),s.groups(:).','UniformOutput',false);
    bath.groups=bath.groups(~cellfun(@isempty,bath.groups));

    % Require the clipped groups to partition the retained site IDs
    if ~isequal(sort([bath.groups{:}]),ids)
        error('Groups must partition retained IDs.');
    end

end

% Record the realised density for random baths
if strcmp(s.mode,'random')
    bath.measure_SI=measure;
    bath.dimension=s.dimension;
    bath.realized_density=numel(ids)/measure;
end

% Append physical sites without changing the existing input arrays
if ~isfield(sys,'isotopes')
    sys.isotopes=cell(1,0);
end

% Append isotope and label entries
count=numel(sys.isotopes);
sys.isotopes=[sys.isotopes species];
if isfield(sys,'labels')
    sys.labels=[sys.labels species];
end

% Append coordinates in native input units
if count==0
    inter.coordinates=cell(1,0);
end
inter.coordinates=[inter.coordinates added_inter.coordinates];

% Preserve create's electron fallback when introducing a Zeeman declaration
if count>0&&~isfield(inter,'zeeman')&&~isfield(inter,'suscept')&&isfield(added_inter,'zeeman')

    % Allocate Zeeman slots for the existing sites
    constants=tolerances(struct('sys',struct('output','hush','enable',{{}})),struct());
    inter.zeeman.matrix=cell(1,count);

    % Set free-electron tensors for existing electrons
    for k=1:count
        if sys.isotopes{k}(1)=='E'
            inter.zeeman.matrix{k}=constants.tols.freeg*eye(3);
        end
    end

end

% Preserve standalone electron frequencies when extending an existing declaration
if ~isfield(added_inter,'zeeman')&&(isfield(inter,'zeeman')||isfield(inter,'suscept'))&&...
   any(cellfun(@(isotope)isotope(1)=='E',species))

    % Allocate Zeeman slots for the appended sites
    constants=tolerances(struct('sys',struct('output','hush','enable',{{}})),struct());
    added_inter.zeeman.matrix=cell(1,numel(species));

    % Set free-electron tensors for appended electrons
    for k=1:numel(species)
        if species{k}(1)=='E'
            added_inter.zeeman.matrix{k}=constants.tols.freeg*eye(3);
        end
    end

end

% Extend native interaction tables and insert only the generated block
names={'zeeman','coupling'};
for n=1:numel(names)

    % Select the interaction table to extend
    name=names{n};
    if ~isfield(inter,name)&&~isfield(added_inter,name)
        continue;
    end

    % Create missing interaction structures
    if ~isfield(inter,name)
        inter.(name)=struct();
    end
    if ~isfield(added_inter,name)
        added_inter.(name)=struct();
    end

    % Collect all fields from both declarations
    fields=union(fieldnames(inter.(name)),fieldnames(added_inter.(name)));

    % Merge the declared fields
    for k=1:numel(fields)

        % Select the current field
        field=fields{k};

        % Handle non-cell metadata separately
        if isfield(added_inter.(name),field)&&~iscell(added_inter.(name).(field))

            % Reject conflicting native metadata
            if isfield(inter.(name),field)&&~isequal(inter.(name).(field),added_inter.(name).(field))
                error('spin_bath:ownership','Generated metadata conflicts with existing native input.');
            end

            % Copy generated metadata without resizing it
            inter.(name).(field)=added_inter.(name).(field);
            continue;

        end

        % Retrieve or initialise the existing site entries
        if isfield(inter.(name),field)
            old=inter.(name).(field);
        elseif strcmp(name,'zeeman')
            old=cell(1,count);
        else
            old=cell(count);
        end

        % Skip fields without site-indexed cells
        if ~iscell(old)
            continue;
        end

        % Build the extended one-site or pair table
        if strcmp(name,'zeeman')

            % Copy the original one-site entries
            table=cell(1,numel(sys.isotopes));
            table(1:count)=old;

            % Append the generated one-site entries
            if isfield(added_inter.(name),field)
                table(count+1:end)=added_inter.(name).(field);
            end

        else

            % Copy the original pair block
            table=cell(numel(sys.isotopes),numel(sys.isotopes));
            table(1:count,1:count)=old;

            % Insert the generated pair block
            if isfield(added_inter.(name),field)
                table(count+1:end,count+1:end)=added_inter.(name).(field);
            end

        end

        % Store the merged table
        inter.(name).(field)=table;

    end

end

% Leave new sites empty in native giant-spin coefficient and Euler tables
if ~isempty(species)&&isfield(inter,'giant')&&all(isfield(inter.giant,{'coeff','euler'}))

    % Extend both giant-spin tables
    for field={'coeff','euler'}

        % Read and reshape the existing entries if necessary
        table=inter.giant.(field{1});
        if ~isvector(table)
            table=table(:);
        end

        % Append empty slots for the generated sites
        table{end+numel(species)}=[];
        inter.giant.(field{1})=table;

    end

end

% Keep candidate labels and physical indices distinct after occupancy draws
bath.spins=count+(1:numel(species));
bath.spin_groups=cell(size(bath.groups));
for n=1:numel(bath.groups)
    [~,positions]=ismember(bath.groups{n},bath.ids);
    bath.spin_groups{n}=bath.spins(positions);
end

end

% Draw each categorical site independently, including explicit vacancies
function names=draw(prob,species,stream)

% Allocate the site labels and include the vacancy option
names=cell(1,size(prob,1));
labels=[species {''}];

% Sample one label per site
for k=1:size(prob,1)
    choice=find(rand(stream)<cumsum([prob(k,:) 1-sum(prob(k,:))]),1);
    names{k}=labels{choice};
end

end

% Preserve the actual Hilbert dimension of every occupied isotopic species
function item=configuration(ids,names,weight)

% Record occupied sites and the configuration weight
active=~cellfun(@isempty,names);
item.ids=ids(active);
item.isotopes=names(active);
item.weight=weight;

% Allocate and fill the spin multiplicities
item.multiplicities=zeros(size(item.ids));
for k=1:numel(item.ids)
    [~,item.multiplicities(k)]=spin(item.isotopes{k});
end

end

% Validate the native boundary without reinterpreting physical data
function grumble(sys,inter,s)
if ~isstruct(sys)||~isscalar(sys)||~isstruct(inter)||~isscalar(inter)||...
   ~isstruct(s)||~isscalar(s)
    error('spin_bath:inputs','Inputs must be scalar structures.');
end
if ~isfield(sys,'magnet')||~isnumeric(sys.magnet)||~isreal(sys.magnet)||...
   ~isscalar(sys.magnet)||~isfinite(sys.magnet)
    error('spin_bath:field','sys.magnet must specify the finite field in tesla.');
end
if isfield(s,'magnetic')
    error('spin_bath:ownership','The magnetic field belongs to sys.magnet.');
end
if ~isfield(s,'isotopes')||~iscell(s.isotopes)||~isrow(s.isotopes)
    error('spin_bath:isotopes','specification.isotopes must be a cell row.');
end
if isfield(sys,'isotopes')
    if ~iscell(sys.isotopes)||(~isrow(sys.isotopes)&&~isempty(sys.isotopes))
        error('spin_bath:isotopes','sys.isotopes must be a cell row.');
    end
    count=numel(sys.isotopes);
else
    count=0;
end
if count>0&&(~isfield(inter,'coordinates')||~iscell(inter.coordinates)||...
             ~isequal(size(inter.coordinates),[1 count]))
    error('spin_bath:coordinates','Existing sites require native coordinate rows.');
end
for k=1:count
    coordinate=inter.coordinates{k};
    if ~isnumeric(coordinate)||~isreal(coordinate)||~isequal(size(coordinate),[1 3])||...
       any(~isfinite(coordinate))
        error('spin_bath:coordinates','Existing coordinates must be finite 1-by-3 Angstrom rows.');
    end
end
if isfield(sys,'labels')&&(~iscell(sys.labels)||numel(sys.labels)~=count)
    error('spin_bath:labels','Existing labels must match the existing sites.');
end
for name={'zeeman','coupling'}
    if ~isfield(inter,name{1})
        continue;
    end
    fields=fieldnames(inter.(name{1}));
    for k=1:numel(fields)
        value=inter.(name{1}).(fields{k});
        if ~iscell(value)
            continue;
        end
        if strcmp(name{1},'zeeman')
            shape=[1 count];
        else
            shape=[count count];
        end
        if ~isequal(size(value),shape)&&~(count==0&&isempty(value))
            error('spin_bath:tables','Existing native interaction tables must match the sites.');
        end
    end
end
s.magnetic=sys.magnet;
if ~isstruct(s)||~isscalar(s)||~all(isfield(s,{'mode','isotopes','magnetic'}))||...
   ~ismember(s.mode,{'explicit','lattice','random'})||~iscellstr(s.isotopes)||...
   isempty(s.isotopes)||~isnumeric(s.magnetic)||~isscalar(s.magnetic)||...
   ~isreal(s.magnetic)||~isfinite(s.magnetic)||s.magnetic<0
    error('Invalid bath specification.');
end
for k=1:numel(s.isotopes)
    spin(s.isotopes{k});
end
if isfield(s,'seed')&&(~isnumeric(s.seed)||~isreal(s.seed)||~isscalar(s.seed)||...
   ~isfinite(s.seed)||s.seed<0||s.seed>2^32-1||s.seed~=fix(s.seed))
    error('Seed must be a nonnegative integer.');
end
allowed={'mode','isotopes','magnetic','coordinates_A','fractional','cell_A','repeats',...
         'bounds_A','count','density','dimension','seed','exclusion_A','max_attempts','occupancy',...
         'rotation','translation_A','species','configurations','remove_ids',...
         'selection','isotopologues','tensors_Hz','pairs_Hz','groups'};
unknown=setdiff(fieldnames(s),allowed);
if ~isempty(unknown)
    error('Unsupported bath specification.%s.',unknown{1});
end
mode_fields={'coordinates_A','explicit';'fractional','lattice';'cell_A','lattice';...
             'repeats','lattice';'bounds_A','random';'count','random';...
             'density','random';'dimension','random';'exclusion_A','random';'max_attempts','random'};
for k=1:size(mode_fields,1)
    if isfield(s,mode_fields{k,1})&&~strcmp(s.mode,mode_fields{k,2})
        error('Bath specification.%s requires mode=%s.',mode_fields{k,1},mode_fields{k,2});
    end
end
if isfield(s,'count')&&isfield(s,'density')
    error('Specify random bath count or density, not both.');
end
if isfield(s,'configurations')&&...
   (isfield(s,'species')||isfield(s,'occupancy')||isfield(s,'isotopologues'))
    error('Explicit configurations cannot be combined with independent isotope controls.');
end
if isfield(s,'isotopologues')&&~isfield(s,'occupancy')
    error('isotopologues requires occupancy.');
end
switch s.mode
    case 'explicit'
        if ~isfield(s,'coordinates_A')||~isnumeric(s.coordinates_A)||...
           size(s.coordinates_A,2)~=3||~isreal(s.coordinates_A)||any(~isfinite(s.coordinates_A),'all')
            error('Finite Cartesian Angstrom coordinates are required.');
        end
        n=size(s.coordinates_A,1);
    case 'lattice'
        if ~all(isfield(s,{'cell_A','fractional','repeats'}))||...
           ~isequal(size(s.cell_A),[3 3])||any(~isfinite(s.cell_A),'all')||...
           abs(det(s.cell_A))==0||size(s.fractional,2)~=3||...
           any(~isfinite(s.fractional),'all')||any(s.fractional<0|s.fractional>=1,'all')||...
           numel(s.repeats)~=3||any(s.repeats<1|s.repeats~=fix(s.repeats))
            error('Invalid nonorthogonal lattice specification.');
        end
        n=size(s.fractional,1);
    case 'random'
        if ~all(isfield(s,{'bounds_A','dimension','seed','max_attempts'}))||...
           ~isequal(size(s.bounds_A),[2 3])||any(~isfinite(s.bounds_A),'all')||...
           any(diff(s.bounds_A)<0)||sum(diff(s.bounds_A)>0)~=s.dimension||...
           ~ismember(s.dimension,1:3)||s.max_attempts<1||s.max_attempts~=fix(s.max_attempts)||...
           (isfield(s,'count')==isfield(s,'density'))
            error('Random baths need bounds, dimension, seed, attempt ceiling, and count OR density.');
        end
        if isfield(s,'count')&&(~isscalar(s.count)||s.count<0||s.count~=fix(s.count))
            error('Invalid count.');
        end
        if isfield(s,'density')&&(~isscalar(s.density)||~isfinite(s.density)||s.density<0)
            error('Invalid SI density.');
        end
        if isfield(s,'exclusion_A')&&(~isscalar(s.exclusion_A)||~isfinite(s.exclusion_A)||s.exclusion_A<0)
            error('Invalid exclusion.');
        end
        n=1;
    otherwise
        error('Invalid bath specification.');
end
site_count=n;
if strcmp(s.mode,'lattice')
    site_count=n*prod(s.repeats);
end
if strcmp(s.mode,'random')
    if isfield(s,'dimension')&&(~isnumeric(s.dimension)||~isscalar(s.dimension)||...
       s.dimension~=nnz(diff(s.bounds_A)))
        error('Random bath dimension must match the number of nonzero bounds.');
    end
    if isfield(s,'count')
        site_count=s.count;
    else
        widths=diff(s.bounds_A);
        site_count=round(s.density*prod(widths(widths>0)*1e-10));
    end
end
if strcmp(s.mode,'random')
    n=site_count;
end
if numel(s.isotopes)~=1&&numel(s.isotopes)~=n
    error('Species count mismatch.');
end
if isfield(s,'groups')
    if ~iscell(s.groups)||~isrow(s.groups)
        error('Groups must be a cell row.');
    end
    for k=1:numel(s.groups)
        g=s.groups{k};
        if ~isnumeric(g)||~isreal(g)||~isrow(g)||isempty(g)||...
           any(~isfinite(g))||any(g<1)||any(g>site_count)||any(g~=fix(g))
            error('Groups must contain valid candidate site IDs.');
        end
    end
    if numel(unique([s.groups{:}]))~=numel([s.groups{:}])
        error('Physical groups overlap.');
    end
end
if isfield(s,'pairs_Hz')
    if ~isstruct(s.pairs_Hz)||~all(isfield(s.pairs_Hz,{'ids','tensor'}))
        error('Pair tensors require ids and tensor fields.');
    end
    pair_ids=zeros(numel(s.pairs_Hz),2);
    for k=1:numel(s.pairs_Hz)
        ids=s.pairs_Hz(k).ids;
        tensor=s.pairs_Hz(k).tensor;
        if ~isnumeric(ids)||~isreal(ids)||~isrow(ids)||numel(ids)~=2||...
           any(~isfinite(ids))||any(ids<1)||any(ids>site_count)||any(ids~=fix(ids))
            error('Pair tensors require valid candidate site IDs.');
        end
        if ~isnumeric(tensor)||~isreal(tensor)||any(~isfinite(tensor),'all')||...
           ~(isscalar(tensor)||isequal(size(tensor),[3 3]))
            error('Pair tensors must be finite real scalars or 3-by-3 matrices.');
        end
        pair_ids(k,:)=sort(ids);
    end
    if size(unique(pair_ids,'rows'),1)~=size(pair_ids,1)
        error('Duplicate pair tensors are ambiguous.');
    end
end
if isfield(s,'selection')
    q=s.selection;
    unknown=setdiff(fieldnames(q),{'centres_A','inner_A','outer_A'});
    if ~isempty(unknown)
        error('Unsupported selection.%s.',unknown{1});
    end
    if ~isstruct(q)||~all(isfield(q,{'centres_A','inner_A','outer_A'}))||...
       isempty(q.centres_A)||size(q.centres_A,2)~=3||any(~isfinite(q.centres_A),'all')||...
       ~isscalar(q.inner_A)||~isscalar(q.outer_A)||q.inner_A<0||q.outer_A<q.inner_A||...
       isnan(q.inner_A)||isnan(q.outer_A)
        error('Invalid shell selection.');
    end
end
if isfield(s,'remove_ids')&&(~isnumeric(s.remove_ids)||~isreal(s.remove_ids)||...
   any(~isfinite(s.remove_ids))||any(s.remove_ids<1|s.remove_ids>site_count|...
   s.remove_ids~=fix(s.remove_ids)))
    error('Invalid deleted site IDs.');
end
if isfield(s,'pairs_Hz')
    unknown=setdiff(fieldnames(s.pairs_Hz),{'ids','tensor'});
    if ~isempty(unknown)
        error('Unsupported pairs_Hz.%s.',unknown{1});
    end
end
if isfield(s,'tensors_Hz')&&(~isnumeric(s.tensors_Hz)||~isreal(s.tensors_Hz)||...
   size(s.tensors_Hz,1)~=3||size(s.tensors_Hz,2)~=3||any(~isfinite(s.tensors_Hz),'all'))
    error('Local tensors must be finite real 3-by-3-by-site arrays in Hz.');
end
if isfield(s,'rotation')&&(~isnumeric(s.rotation)||~isreal(s.rotation)||~isequal(size(s.rotation),[3 3])||...
   any(~isfinite(s.rotation),'all')||norm(s.rotation.'*s.rotation-eye(3),'fro')>100*eps||...
   abs(det(s.rotation)-1)>100*eps)
    error('Rotation must be proper orthogonal.');
end
if isfield(s,'translation_A')&&(~isequal(size(s.translation_A),[1 3])||any(~isfinite(s.translation_A)))
    error('Invalid translation.');
end
if isfield(s,'occupancy')
    if ~isfield(s,'species')||~iscellstr(s.species)||size(s.occupancy,2)~=numel(s.species)||...
       ~ismember(size(s.occupancy,1),[1 n])||any(~isfinite(s.occupancy),'all')||...
       any(s.occupancy<0,'all')||any(sum(s.occupancy,2)>1)
        error('Invalid isotope probabilities.');
    end
    for k=1:numel(s.species)
        spin(s.species{k});
    end
    if ~isfield(s,'isotopologues')&&~isfield(s,'seed')
        error('Occupancy sampling requires a seed.');
    end
end
if isfield(s,'configurations')
    unknown=setdiff(fieldnames(s.configurations),{'isotopes','weight'});
    if ~isempty(unknown)
        error('Unsupported configurations.%s.',unknown{1});
    end
end
if isfield(s,'isotopologues')
    unknown=setdiff(fieldnames(s.isotopologues),{'mode','max_configurations','count'});
    if ~isempty(unknown)
        error('Unsupported isotopologues.%s.',unknown{1});
    end
    if strcmp(s.isotopologues.mode,'enumerate')&&isfield(s.isotopologues,'count')
        error('isotopologues.count requires sample mode.');
    end
    if strcmp(s.isotopologues.mode,'sample')&&isfield(s.isotopologues,'max_configurations')
        error('isotopologues.max_configurations requires enumerate mode.');
    end
end
if isfield(s,'configurations')
    weights=[s.configurations.weight];
    if isempty(weights)||any(~isfinite(weights)|weights<0)||abs(sum(weights)-1)>numel(weights)*eps
        error('Joint configuration weights must sum to one.');
    end
    for k=1:numel(weights)
        if numel(s.configurations(k).isotopes)~=site_count
            error('Joint configuration size mismatch.');
        end
    end
end
if isfield(s,'isotopologues')
    o=s.isotopologues;
    if ~isfield(o,'mode')||~ismember(o.mode,{'enumerate','sample'})
        error('Invalid isotopologue mode.');
    end
    if strcmp(o.mode,'enumerate')
        if ~isfield(o,'max_configurations')||o.max_configurations<1||o.max_configurations~=fix(o.max_configurations)
            error('Enumeration ceiling required.');
        end
    elseif ~isfield(s,'seed')||~isfield(o,'count')||o.count<1||o.count~=fix(o.count)
        error('Sampling count and seed required.');
    end
end
if isfield(s,'configurations')&&strcmp(s.mode,'lattice')&&prod(s.repeats)>1
    error('Joint isotopologues require explicit sites, not implicit lattice replication.');
end
end

