% Direct-sum chemical kinetics from explicit reaction records. Syntax:
%
%                  K=kinetics(spin_system)
%
% Parameters:
%
%    spin_system - Spinach object with chem.reactions and a compiled basis
%
% Outputs:
%
%    K           - sparse first-order superoperator, or @(t,eta) returning
%                  a sparse generator for mass action or time-dependent
%                  rates. eta is a space-times-spin column; the handle
%                  assembles chemistry independently in each voxel.
%                  In zeeman-hilb with reactions, K(t,rho) instead returns
%                  the block-diagonal matrix derivative; only first-order
%                  reactions are supported. This is not a step generator.
%
% In Liouville space, K enters as 1i*K: L=H+1i*R+1i*K. Nonlinear propagation
% uses step(spin_system,{@(t,eta)1i*K(t,eta),t,'RKMK4'},eta,dt).
% Reaction maps are compiled once per kinetics call. Additive closure
% carries the unit once and each reactant's internal orders; product
% closure also carries cross-reactant orders. No concentration division
% is used. Spinless reactants are dynamic pools, not fixed reservoirs.
% Named selectors implement Haberkorn or Jones-Hore loss and projected
% product arrival. User selector pairs are local left/right product super-
% operators, including in zeeman-hilb (Liouville block dimensions). Zeeman
% maps use the complete spherical-tensor compiler and explicit dense local
% basis transformations; this reference path is intended for small systems.
% Each time-rate callback is evaluated once per generator evaluation;
% the resulting rate is shared by all spatial voxels at that stage time.
%
% ilya.kuprov@weizmann.ac.il
% ledwards@cbs.mpg.de
% hannah.hogben@chem.ox.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=kinetics.m>

function K=kinetics(spin_system)

% Check consistency
grumble(spin_system);

% Leave chemistry-free systems available in every formalism
if isempty(spin_system.chem.reactions)
    K=mprealloc(spin_system,0); return
end

% Use the same reaction compiler in complete spherical-tensor coordinates
if ismember(spin_system.bas.formalism,{'zeeman-liouv','zeeman-hilb'})

    % Construct the complete basis and its Zeeman transformation
    bas.formalism='sphten-liouv';
    bas.approximation=repmat({'none'},1,spin_system.bas.nsubst);
    source=basis(spin_system,bas); P=sphten2zeeman(source);

    % Normalise each substance block by its Hilbert space dimension
    for n=1:source.bas.nsubst
        idx=(source.bas.offsets(n)+1):source.bas.offsets(n+1);
        dim=prod(source.comp.mults(source.chem.parts{n}));
        P(idx,:)=P(idx,:)/dim;
    end
    Q=P\speye(size(P));

    % Express caller-supplied Zeeman product superoperators in the compiler basis
    for n=1:numel(source.chem.reactions)

        % Transform matrix selectors only
        reaction=source.chem.reactions{n};
        if isfield(reaction,'selector')&&~ischar(reaction.selector{1})

            % Locate the reactant block and check the selector dimensions
            subst=reaction.reactants(1);
            idx=(source.bas.offsets(subst)+1):source.bas.offsets(subst+1);
            if ~isequal(size(reaction.selector{1}),[numel(idx) numel(idx)])
                error('Spinach:kinetics:selectorSize','selector matrices must have the reactant Liouville block dimensions.');
            end

            % Change basis in both selector matrices
            for k=1:2
                reaction.selector{k}=Q(idx,idx)*reaction.selector{k}*P(idx,idx);
            end
            source.chem.reactions{n}=reaction;

        end

    end

    % Transform fixed maps once and state-dependent maps at each stage state
    K=kinetics(source);
    if isnumeric(K)

        % Transform the fixed generator
        K=P*K*Q;

    else

        % Wrap the stage-dependent generator in Zeeman coordinates
        zeeman=spin_system; zeeman.bas.formalism='zeeman-liouv';
        zeeman.bas.nstates=source.bas.nstates; zeeman.bas.offsets=source.bas.offsets;
        K=@(t,eta)zeeman_gen(zeeman,K,P,Q,t,eta);

    end

    % Convert the generator action for Hilbert space inputs
    if strcmp(spin_system.bas.formalism,'zeeman-hilb')
        K=@(t,rho)hilb_action(spin_system,K,t,rho);
    end
    return

end

% Compile immutable maps and selector products outside the time-step loop
reactions=spin_system.chem.reactions; dim=spin_system.bas.offsets(end);
for n=1:numel(reactions)

    % Compile product maps and initialise reactant losses
    reaction=reactions{n};
    reaction.maps=react_gen(spin_system,reaction);
    reaction.drain=cell(size(reaction.reactants));

    % Drain each reactant block separately
    for k=1:numel(reaction.reactants)
        reactant=reaction.reactants(k);
        block=(spin_system.bas.offsets(reactant)+1):spin_system.bas.offsets(reactant+1);
        reaction.drain{k}=sparse(block,block,ones(size(block)),dim,dim);
    end
    if isfield(reaction,'selector')

        % Build substance-local singlet or triplet projector products
        reactant=reaction.reactants(1);
        block=(spin_system.bas.offsets(reactant)+1):spin_system.bas.offsets(reactant+1);
        unit=speye(numel(block)); selector=reaction.selector;
        if ischar(selector{1})

            % Half the singlet anticommutator in the retained basis
            electrons=num2cell(selector{2});
            P=operator(spin_system,{'Lz','Lz'},electrons,'acomm');
            P=P+0.5*operator(spin_system,{'L+','L-'},electrons,'acomm');
            P=P+0.5*operator(spin_system,{'L-','L+'},electrons,'acomm');
            drain=unit/4-P(block,block)/2;

            % Singlet tensor amplitudes in the normalised E,+,z,- basis
            [~,cols]=ismember(selector{2},spin_system.chem.parts{reactant});
            orders=spin_system.bas.basis{reactant};
            pair=full(orders(:,cols));
            weights=[1 0  0 0;...
                     0 0  0 1;...
                     0 0 -1 0;...
                     0 1  0 0]/2;
            amplitudes=weights(sub2ind([4 4],pair(:,1)+1,pair(:,2)+1));

            % Restrict the rank-one singlet sandwich for each spectator order
            orders(:,cols)=0;
            [~,~,group]=unique(orders,'rows');
            S=sparse(1:numel(block),group,amplitudes);
            arrival=S*S';

            % Expand the triplet sandwich using the singlet complement
            if endsWith(selector{1},'triplet')
                arrival=unit-2*drain+arrival;
                drain=unit-drain;
            end

            % Jones-Hore loss subtracts the complementary sandwich from unity
            if startsWith(selector{1},'jones-hore')
                drain=2*drain-arrival;
            end

        else

            % Apply the supplied projectors in their native reactant block
            if ~isequal(size(selector{1}),size(unit))
                error('Spinach:kinetics:selectorSize','selector matrices must have the reactant block dimensions.');
            end
            drain=(selector{1}+selector{2})/2;
            arrival=selector{1}*selector{2};

        end

        % Embed the selective loss in the direct sum
        [rows,cols,values]=find(drain); offset=spin_system.bas.offsets(reactant);
        reaction.drain{1}=sparse(rows+offset,cols+offset,values,dim,dim);

        % Compile projected arrival into the full direct sum once
        reaction.fill=cell(size(reaction.maps));
        for p=1:numel(reaction.maps)

            % Embed the projected product map at its reactant offset
            rows=reaction.maps{p};
            fill=sparse(rows(:,1),rows(:,2)-offset,ones(size(rows,1),1),dim,numel(block));
            [rows,cols,values]=find(fill*arrival);
            reaction.fill{p}=sparse(rows,cols+offset,values,dim,dim);

        end

    end
    reactions{n}=reaction;

end

% Numeric zero-rate records do not make first-order chemistry nonlinear
if all(cellfun(@(r)isnumeric(r.rate)&&(isscalar(r.reactants)||r.rate==0),reactions))
    K=assemble(spin_system,reactions,0,unit_state(spin_system));
else
    K=@(t,eta)assemble(spin_system,reactions,t,eta);
end

end

% Transform the shared reaction generator independently in every voxel
function K=zeeman_gen(spin_system,generator,P,Q,t,eta)

% Validate the physical state and determine its spatial multiplicity
concs=chem_concs(spin_system,eta); nvoxels=size(concs,1);
source=Q*reshape(eta,size(Q,1),nvoxels);

% Apply the direct-sum basis transformation on both sides of the map
K=generator(t,source(:));
K=kron(speye(nvoxels),P)*K*kron(speye(nvoxels),Q);

end

% Assemble polynomial drains and product-row fills at each stage state
function K=assemble(spin_system,reactions,t,eta)

% Read all local concentrations without normalising any state
concs=chem_concs(spin_system,eta);
dim=spin_system.bas.offsets(end);
eta=reshape(eta,dim,[]);
blocks=cell(size(concs,1),1);

% Evaluate each spatially uniform schedule once at the shared stage time
rates=zeros(size(reactions));
for n=1:numel(reactions)

    % Evaluate the rate and check its physical range
    rate=reactions{n}.rate;
    if isa(rate,'function_handle'), rate=rate(t); end
    if ~isnumeric(rate)||~isscalar(rate)||~isreal(rate)||~isfinite(rate)||rate<0
        error('Spinach:kinetics:rateValue','time-dependent rates must return a finite non-negative scalar.');
    end
    rates(n)=rate;

end

% Reuse the stage rates in every voxel
for v=1:size(concs,1)

    % Start a local reaction generator
    K=sparse(dim,dim);
    for n=1:numel(reactions)

        % Retrieve reactants and the current rate
        reaction=reactions{n}; reactants=reaction.reactants;
        rate=rates(n);

        % Each occurrence loses its own state times the other concentrations
        for k=1:numel(reactants)
            others=[1:k-1 k+1:numel(reactants)];
            coeff=rate*prod(concs(v,reactants(others)));
            K=K-coeff*reaction.drain{k};
        end

        % Locate the reactant unit states
        units=spin_system.bas.offsets(reactants)+1;
        for p=1:numel(reaction.maps)

            % Select the transfer rule for this product
            rows=reaction.maps{p};
            if isfield(reaction,'selector')

                % Trace the projected reactant into each product block
                K=K+rate*reaction.fill{p};

            elseif strcmp(reaction.closure,'product')

                % Gather all but the last factor into a state-dependent matrix
                coeff=rate*ones(size(rows,1),1);
                for k=1:numel(reactants)-1
                    coeff=coeff.*eta(rows(:,k+1),v);
                end
                K=K+sparse(rows(:,1),rows(:,end),coeff,dim,dim);

            else

                % Retain internal orders and share the unit among occurrences
                active=rows(:,2:end)~=units(:)';
                for k=1:numel(reactants)

                    % Keep rows with no active orders on the other reactants
                    others=[1:k-1 k+1:numel(reactants)];
                    present=~any(active(:,others),2);
                    coeff=rate*prod(concs(v,reactants(others)))*ones(nnz(present),1);

                    % Distribute the unit contribution over all reactant occurrences
                    coeff(~any(active(present,:),2))=coeff(~any(active(present,:),2))/numel(reactants);
                    K=K+sparse(rows(present,1),rows(present,k+1),coeff,dim,dim);

                end

            end

        end

    end
    blocks{v}=K;

end

% Spatial transport is separate from the block-diagonal local chemistry
K=blkdiag(blocks{:});

end

% Consistency enforcement
function grumble(spin_system)
for field={'rates','rp_theory','rp_rates','rp_electrons'}
    if isfield(spin_system.chem,field{1})
        error('Spinach:kinetics:retiredChemistry',...
              ['chem.' field{1} ' is retired; use chem.reactions records.']);
    end
end
if isfield(spin_system.bas,'basis')&&~iscell(spin_system.bas.basis)
    error('Spinach:basis:retiredGlobalBasis',...
          'the global bas.basis matrix is retired; use bas.basis{n} and bas.offsets from basis().');
end
if isfield(spin_system.bas,'irrep')
    error('Spinach:basis:retiredIrrep',...
          'bas.irrep is retired; use bas.sym_fact(n).irr_projectors and irr_dimensions.');
end
if ~isempty(spin_system.chem.reactions)&&strcmp(spin_system.bas.formalism,'zeeman-wavef')
    error('Spinach:kinetics:wavefunction',...
          'chemical reactions are not supported in zeeman-wavef formalism.');
end
for n=1:numel(spin_system.chem.reactions)
    reaction=spin_system.chem.reactions{n};
    if strcmp(spin_system.bas.formalism,'zeeman-hilb')&&numel(reaction.reactants)>1
        error('Spinach:kinetics:hilbertMassAction',...
              'mass-action chemistry is not supported in zeeman-hilb formalism.');
    end
    if isfield(reaction,'selector')&&ischar(reaction.selector{1})&&...
       any(spin_system.comp.mults(reaction.selector{2})~=2)
        error('Spinach:kinetics:selectorSpin','named singlet/triplet selectors require two spin-half electrons.');
    end
end
end

% The egoist is the absolute sense is not the man who sacrifices others. He
% is the man who stands above the need of using others in any manner. He do-
% es not function through them. He is not concerned with them in any primary
% matter. Not in his aim, not in his motive, not in his thinking, not in his
% desires, not in the source of his energy. He does not exist for any other 
% man - and he asks no other man to exist for him. This is the only form of
% brotherhood and mutual respect possible between men.
%
% Ayn Rand, "The Fountainhead"
%
% #NGRUM

