% Permutation symmetry treatment. Compiles character tables of 
% composite symmetry groups, builds the permutation table for
% each spin state in the basis, and builds bases for the
% irreducible symmetry sectors of the direct product symmetry
% group. Syntax:
%
%             spin_system=symmetry(spin_system,bas)
%
% Parameters:
%
%    spin_system  -  Spinach spin system description object
%                    produced as described in the spin system
%                    and basis specification sections, of the
%                    of the online manual.
%
%    bas          -  basis input structure described in the
%                    basis specification section of the manual
%
% Outputs:
%
%    spin_system.bas.sym_fact.irr_projectors - cell of matrices P
%                    embedding sector coordinates in the local
%                    basis; P' restricts and P*P' projects onto
%                    the sector
%
%    spin_system.bas.sym_fact.irr_dimensions - retained sector
%                    sizes including multiplicity
%
% Note: this is a service function of the Spinach kernel that
%       should not be called directly; basis.m calls it on one
%       substance with local spin indices and bas.basis{1}
%
% Note: non-Abelian groups and multi-dimensional irreps are sup-
%       ported - edit perm_group.m to add your own groups.
%
% ilya.kuprov@weizmann.ac.il
% hannah.hogben@chem.ox.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=symmetry.m>

function spin_system=symmetry(spin_system,bas)

% Check consistency
grumble(spin_system,bas);

% Initialise the local symmetry factorisation
spin_system.bas.sym_fact=struct('irr_dimensions',[],'irr_projectors',{{}});

% Check the disable switch
if ismember('symmetry',spin_system.sys.disable)

    % Issue a reminder to the user
    report(spin_system,'WARNING - symmetry factorization disabled by the user.');
    
    % Write empty cells
    spin_system.comp.sym_group={};
    spin_system.comp.sym_spins={};
    spin_system.comp.sym_a1g_only=true();
    
else

    % Symmetry group
    if isfield(bas,'sym_group')
        spin_system.comp.sym_group=bas.sym_group;
    else
        spin_system.comp.sym_group={};
    end
    
    % Symmetry-related spins
    if isfield(bas,'sym_spins')
        spin_system.comp.sym_spins=bas.sym_spins;
    else
        spin_system.comp.sym_spins={};
    end
    
    % Irreducible representation composition
    if isfield(bas,'sym_a1g_only')
        spin_system.comp.sym_a1g_only=bas.sym_a1g_only;
    elseif ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-wavef'})
        spin_system.comp.sym_a1g_only=false();
    else
        spin_system.comp.sym_a1g_only=true();
    end
    
    % Report back to the user
    if ~isempty(spin_system.comp.sym_group)
        summary_symmetry(spin_system,'permutation symmetry summary');
    end

    % Validate that the interactions respect the declared symmetry
    validate_sym(spin_system,bas);

    % Compute group direct product if necessary
    if numel(spin_system.comp.sym_group)>1

        % Lift constituent groups from the database
        ngroups=numel(spin_system.comp.sym_group); groups=cell(1,ngroups);
        for n=1:ngroups
            groups{n}=perm_group(spin_system.comp.sym_group{n});
        end
        
        % Compute direct product character table
        group.characters=1;
        for n=1:ngroups
            group.characters=kron(group.characters,groups{n}.characters);
        end
        group.irrep_dims=group.characters(:,1)';
        group.n_irreps=size(group.characters,1);
        report(spin_system,['' num2str(group.n_irreps) ' irreps in the group direct product.']);
        report(spin_system,['dimensions of the irreps ' num2str(group.irrep_dims)]);
        
        % Compute direct product element list
        group.elements=groups{1}.elements; group.order=groups{1}.order;
        for n=2:ngroups
            group.elements=[kron(group.elements,ones(groups{n}.order,1))...
                kron(ones(group.order,1),groups{n}.elements+size(group.elements,2))];
            group.order=group.order*groups{n}.order;
        end
        report(spin_system,['' num2str(size(group.elements,1)) ' symmetry operations in the group direct product.']);
        
        % Concatenate spin lists
        spins=horzcat(spin_system.comp.sym_spins{:});
        
    elseif isscalar(spin_system.comp.sym_group)

        % Lift the group from the database
        spins=spin_system.comp.sym_spins{1};
        group=perm_group(spin_system.comp.sym_group{1});
        report(spin_system,['' num2str(group.n_irreps) ' irreps in the symmetry group.']);
        report(spin_system,['dimensions of the irreps ' num2str(group.irrep_dims)]);
        
    else

        % Remind the user that symmetry is not operational
        report(spin_system,'no symmetry information available.');
        
    end
    
    % Run the SALC procedure
    if exist('group','var')

        % Preallocate the permutation table
        permutation_table=zeros(size(spin_system.bas.basis{1},1),group.order);
        
        % Locate the original tensor products in lexicographic order
        if strcmp(spin_system.bas.formalism,'sphten-liouv')
            basis_order=spsortrows(sparse(spin_system.bas.basis{1}));
        else
            basis_order=[];
        end

        % Compute the permutation table
        parfor n=1:group.order %#ok<*PFBNS>

            % Apply the group permutation to the selected spins
            group_element=1:spin_system.comp.nspins;
            group_element(spins)=group_element(spins(group.elements(n,:)));
            if strcmp(spin_system.bas.formalism,'zeeman-liouv')
                group_element=[group_element group_element+spin_system.comp.nspins];
            end
            permuted_basis=spin_system.bas.basis{1}(:,group_element);
            index=spsortrows(sparse(permuted_basis));

            % Match equal tensor products in the original row order
            if ~isempty(basis_order)

                % Reject an exchange that introduces an excluded state
                index(basis_order)=index;
                if ~isequal(permuted_basis(index,:),spin_system.bas.basis{1})
                    error('retained basis states are not closed under the requested permutation.');
                end

            end

            % Store the permutation in basis coordinates
            permutation_table(:,n)=index;

        end
        
        % Compute irreducible representations
        if spin_system.comp.sym_a1g_only

            % Inform the user
            report(spin_system,'Liouville space mode - fully symmetric irrep only.');
            
            % Prune the permutation table
            related_states=unique(sort(permutation_table,2,'ascend'),'rows');
            dimension=size(related_states,1);
            
            % Populate the coefficient matrix
            index=unique([kron(ones(group.order,1),(1:dimension)') related_states(:) ones(dimension*group.order,1)],'rows');
            coeff_matrix=sparse(index(:,1),index(:,2),index(:,3),dimension,size(spin_system.bas.basis{1},1));
            
            % Normalise the coefficient matrix
            norms=sqrt(sum(coeff_matrix.^2,2));
            coeff_matrix=spdiags(norms.^(-1),0,dimension,dimension)*coeff_matrix;
            
            % Report back to the user
            report(spin_system,['A1g irrep, ' num2str(dimension) ' states.']);
            
            % Return the projector and dimension
            spin_system.bas.sym_fact.irr_projectors{1}=coeff_matrix';
            spin_system.bas.sym_fact.irr_dimensions(1)=dimension;
            
        else

            % Inform the user
            report(spin_system,'full symmetry treatment - all irreps will be included.');
            report(spin_system,'processing irreducible representations...');
            
            % Determine the problem dimension
            basis_dim=size(spin_system.bas.basis{1},1);
            
            % Loop over irreducible representations
            for n=1:group.n_irreps

                % Build the transformation matrix, skipping zero characters
                rows=permutation_table(:);
                cols=repmat((1:basis_dim)',[group.order 1]);
                vals=repmat(group.characters(n,:),[basis_dim 1]); vals=vals(:);
                nonzero=(vals~=0);
                coeff_matrix=sparse(rows(nonzero),cols(nonzero),vals(nonzero),basis_dim,basis_dim);
                clear('rows','cols','vals','nonzero');

                % Remove sign ambiguity and clean up
                [~,first_nz]=max(spones(coeff_matrix),[],1);
                first_nz=sub2ind(size(coeff_matrix),first_nz,1:basis_dim);
                coeff_matrix=sign(coeff_matrix(first_nz)).*coeff_matrix;
                coeff_matrix=clean_up(spin_system,coeff_matrix,spin_system.tols.liouv_zero);
                
                % Remove zero columns
                hit_index=(sum(abs(coeff_matrix),1)==0); coeff_matrix(:,hit_index)=[];
                
                % Remove identical columns
                coeff_matrix=spunicols(sparse(coeff_matrix));
                
                % Decide how to proceed
                if size(coeff_matrix,2)==0

                    % Do nothing
                    
                elseif group.irrep_dims(n)>1

                    % Get the overlap matrix
                    overlap=(abs(coeff_matrix'*coeff_matrix)>spin_system.tols.liouv_zero);
                    
                    % Find non-orthogonal subspaces
                    member_states=scomponents(overlap); 
                    n_subspaces=max(member_states);
                    
                    % Pull subspaces
                    orth_coeff_matrix=cell(1,n_subspaces);
                    for k=1:n_subspaces
                        orth_coeff_matrix{k}=coeff_matrix(:,member_states==k);
                    end
                    
                    % Orthogonalise, keeping the sign of single-vector subspaces
                    parfor k=1:n_subspaces

                        % Choose the method by column count
                        if size(orth_coeff_matrix{k},2)==1

                            % Normalise the single vector
                            orth_coeff_matrix{k}=orth_coeff_matrix{k}/norm(orth_coeff_matrix{k},2);

                        else

                            % Orthonormalise and clean the coefficient columns
                            vectors=full(orth_coeff_matrix{k});
                            vectors=orth(vectors);
                            vectors=clean_up(spin_system,vectors,...
                                             spin_system.tols.liouv_zero);
                            orth_coeff_matrix{k}=sparse(vectors);

                        end

                    end
                    
                    % Build the coefficient matrix
                    coeff_matrix=cell2mat(orth_coeff_matrix);
                    
                else

                    % Just normalise the SALCs
                    coeff_matrix=coeff_matrix./sqrt(sum(coeff_matrix.^2,1));
                    
                end
                
                % Inform the user and write the irrep into the data structure
                report(spin_system,['irreducible representation #' num2str(n) ...
                                    ', ' num2str(group.irrep_dims(n)) '-dimensional, ' ...
                                         num2str(size(coeff_matrix,2)) ' states.']);
                spin_system.bas.sym_fact.irr_projectors{n}=coeff_matrix;
                spin_system.bas.sym_fact.irr_dimensions(n,1)=size(coeff_matrix,2);
                
            end
            
            % Remove zero-dimensional irreps
            kill_mask=(spin_system.bas.sym_fact.irr_dimensions==0);
            spin_system.bas.sym_fact.irr_dimensions(kill_mask)=[];
            spin_system.bas.sym_fact.irr_projectors(kill_mask)=[];
            if nnz(kill_mask)>0
                report(spin_system,'zero-dimensional irreps removed.');
            end
            
        end
        
    end
    
end

end

% Consistency enforcement
function grumble(spin_system,bas)
if isfield(bas,'sym_group')
    if (~iscell(bas.sym_group))||any(~cellfun(@ischar,bas.sym_group))
        error('bas.sym_group must be a cell array of strings.');
    end
    if ~isfield(bas,'sym_spins')
        error('bas.sym_spins must be specified alongside bas.sym_group.');
    end
    if (~iscell(bas.sym_spins))||any(~cellfun(@isnumeric,bas.sym_spins))
        error('bas.sym_spins must be a cell array of vectors.');
    end
    if numel(bas.sym_spins)~=numel(bas.sym_group)
        error('bas.sym_group and bas.sym_spins arrays must have the same number of elements.');
    end
    for m=1:length(bas.sym_spins)
        if any(bas.sym_spins{m}>spin_system.comp.nspins)||any(bas.sym_spins{m}<1)||...
           any(mod(bas.sym_spins{m},1)~=0)||(numel(bas.sym_spins{m})<2)
            error('incorrect spin labels in bas.sym_spins.');
        end
        for n=1:length(bas.sym_spins)
            if (n~=m)&&(~isempty(intersect(bas.sym_spins{m},bas.sym_spins{n})))
                error('same spin is listed in multiple symmetry groups in bas.sym_spins.');
            end
        end
        for n=1:numel(spin_system.chem.parts)
            n_common=numel(intersect(bas.sym_spins{m},spin_system.chem.parts{n}));
            if (n_common>0)&&(n_common<numel(bas.sym_spins{m}))
                error('a symmetry group in bas.sym_spins crosses chemical substance boundaries.');
            end
        end
    end
    for n=1:length(bas.sym_group)
        if ~ismember(bas.sym_group{n},{'S2','S3','S4','S4A','S5','S6','S6A','S8A'})
            error('the group requested in bas.sym_group is not available.');
        end
    end
    if isfield(bas,'sym_a1g_only')&&(~isnumeric(bas.sym_a1g_only))&&(~islogical(bas.sym_a1g_only))&&((bas.sym_a1g_only~=1)||(bas.sym_a1g_only~=0))
        error('the allowed values for bas.sym_a1g_only are 0 and 1.');
    end
else
    if isfield(bas,'sym_spins')
        error('bas.sym_group must be specified alongside bas.sym_spins.');
    end
    if isfield(bas,'sym_a1g_only')
        error('bas.sym_group must be specified alongside bas.sym_a1g_only.');
    end
end
end

% I am regularly asked what an average Internet user can
% do to ensure his security. My first answer is usually
% "nothing, you're screwed".
%
% Bruce Schneier

