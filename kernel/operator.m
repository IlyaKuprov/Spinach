% Generates Hilbert space operators or Liouville space superoperators from
% their human-readable descriptions. A single compiled summation term is
% constructed on the caller; multiple terms use parallel dispatch. Syntax:
%
%        A=operator(spin_system,operators,spins,operator_type,format)
%
% Parameters:
%
% 1. If operators is a string and spins is a string
%
%                      operators='Lz'; spins='13C';
%
% the function returns the sum of the corresponding single-spin operators 
% (Hilbert space) or superoperators (Liouville space) on all spins of that
% type. Valid labels for states in this type of call are 'E' (identity),
% 'Lz', 'Lx', 'Ly', 'L+', 'L-', 'Tl,m' (irreducible spherical tensor, l 
% and m are integers), 'CTx', 'CTy', 'CTz', 'CT+', 'CT-' (central transi-
% tion operators in the Zeeman basis). Valid labels for spins are standard 
% isotope names, as well as 'electrons', 'nuclei', and 'all'.
%
% 2. If operators is a string and spins is a vector
%
%                      operators='Lz'; spins=[1 2 4];
%
% the function returns the sum of all single-spin  operators (Hilbert space)
% or superoperators (Liouville space) for all spins with the specified num-
% bers. Valid labels for operators are the same as in Item 1 above.
%
% 3. If operators is a cell array of strings and spins is a cell array of
% numbers
%
%                     operators={'Lz','L+'}; spins={1,2};
%
% then a product operator (Hilbert space) or its superoperator (Liouville
% space) is produced. In the case above, Spinach will generate LzS+ in Hil-
% bert space or its specified superoperator in Liouville space. Valid la-
% bels for operators are the same as in Item 1 above.
%
% In Liouville space calculations, operator_type can be set to:
%
%            'left' - produces left side product superoperator
%
%           'right' - produces right side product superoperator
%
%            'comm' - produces commutation superoperator (default)
%
%           'acomm' - produces anticommutation superoperator
%
% In Hilbert space calculations operator_type parameter is ignored, and the
% operator itself is always returned.
%
% The format parameter refers to the format of the output: 'csc' returns a
% Matlab sparse matrix, 'xyz' returns a [rows, cols, vals] array.
%
% Outputs:
%
%    A   - a CSC sparse (default) or a [rows, cols, vals] repre-
%          sentation of a spin operator or superoperator.
%
% Notes: WARNING - a product of two commutation superoperators is NOT a com-
%        mutation superoperator of a product. In Liouville space, you cannot
%        generate single-spin superoperators and multiply them up.
%
% Note: operator caching is supported, add 'op_cache' to sys.enable array 
%       to enable; make sure your scratch storage is fast.
%
% ledwards@cbs.mpg.de
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=operator.m>

function A=operator(spin_system,operators,spins,operator_type,format)

% The default superoperator type is commutation
if ~exist('operator_type','var'), operator_type='comm'; end

% The default sparse matrix format is CSC
if ~exist('format','var'), format='csc'; end

% Check consistency
grumble(spin_system,operators,spins,operator_type,format); tic;

% Load the cache record if one exists
if ismember('op_cache',spin_system.sys.enable)

    % Combine specification, isotopes, and basis hash
    op_hash=md5_hash({operators,spins,operator_type,...
                      format,spin_system.comp.iso_hash,...
                      spin_system.bas.basis_hash});
    op_hash=[op_hash ':O']; % Mark as operator

    % Get ValueStore, unless the client has no parallel pool
    if ~isworkernode
        pool=gcp('nocreate');
        if isempty(pool)
            report(spin_system,'no parallel pool, operator cache skipped.');
            store=[];
        else
            store=pool.ValueStore;
        end
    else
        store=getCurrentValueStore(); 
    end

    % Try to retrieve the operator from the ValueStore
    if (~isempty(store))&&isKey(store,op_hash), A=store(op_hash); return; end
    
end

% Product specifications must belong to one substance
subst=[];
if iscell(spins), subst=which_subst(spin_system,cell2mat(spins)); end

% Retain spin selection before identity descriptors lose their labels
if spin_system.bas.nsubst>1

    % Resolve spin labels to global spin indices
    if ischar(spins)
        switch spins
            case 'all'
                spins=1:spin_system.comp.nspins;
            case 'electrons'
                spins=find(cellfun(@(x)strncmp(x,'E',1),spin_system.comp.isotopes));
            case 'nuclei'
                spins=find(~cellfun(@(x)strncmp(x,'E',1),spin_system.comp.isotopes));
            otherwise
                spins=find(strcmp(spins,spin_system.comp.isotopes));
        end
        if isempty(spins), error('no such spins in the system.'); end
    end
    if isnumeric(spins)

        % Collect the individual spin contributions as triplets
        A=cell(numel(spins),1);
        for n=1:numel(spins)
            A{n}=operator(spin_system,{operators},{spins(n)},operator_type,'xyz');
        end
        A=cell2mat(A);

        % Assemble the sparse matrix if requested
        if strcmp(format,'csc')
            matrix_dim=spin_system.bas.offsets(end);
            A=sparse(A(:,1),A(:,2),complex(A(:,3)),matrix_dim,matrix_dim);
        end
        return;

    end

end

% Parse the human specification into Spinach notation
[opspecs,coeffs]=human2opspec(spin_system,operators,spins);

% A single summation term has no independent work to distribute
nworkers=Inf; if isscalar(opspecs), nworkers=0; end

% Start a cell array
A=cell(numel(opspecs),1);

% Decide how to proceed
switch spin_system.bas.formalism
    
    case 'sphten-liouv'

        % Build summation terms in the spherical tensor basis
        parfor (n=1:numel(opspecs),nworkers)

            % Get the superoperator
            A{n}=superop(spin_system,opspecs{n},operator_type);

            % Confine identity terms to the explicitly selected substance
            if spin_system.bas.nsubst>1&&~any(opspecs{n})
                rows=A{n}(:,1);
                A{n}=A{n}((rows>spin_system.bas.offsets(subst))&...
                          (rows<=spin_system.bas.offsets(subst+1)),:);
            end

            % Apply the coefficient
            A{n}(:,3)=coeffs(n)*A{n}(:,3);

        end
                
    case {'zeeman-wavef',...
          'zeeman-hilb',...
          'zeeman-liouv'}

        % Restrict Zeeman tensor products to the hosting substance
        mults=spin_system.comp.mults; offset=0;
        if spin_system.bas.nsubst>1

            % Select local multiplicities, basis offset, and operator labels
            spins=spin_system.chem.parts{subst};
            mults=mults(spins); offset=spin_system.bas.offsets(subst);
            for n=1:numel(opspecs), opspecs{n}=opspecs{n}(spins); end

        end
        formalism=spin_system.bas.formalism;
        
        % Construct a singleton directly; distribute independent summation terms
        if isscalar(opspecs)
            A{1}=zeeman_term(opspecs{1},coeffs(1),mults,formalism,operator_type,offset);
        else
            parfor n=1:numel(opspecs)
                A{n}=zeeman_term(opspecs{n},coeffs(n),mults,formalism,operator_type,offset);
            end
        end
        
    otherwise
        
        % Complain and bomb out
        error('unknown formalism.');
        
end

% XYZ format sum
A=cell2mat(A);

% Convert to CSC format
if strcmp(format,'csc')

    % Use the compiled direct-sum dimension
    matrix_dim=spin_system.bas.offsets(end);

    % Make a sparse matrix, making sure it's complex for later
    A=sparse(A(:,1),A(:,2),complex(A(:,3)),matrix_dim,matrix_dim);

end

% Write the cache record
if ismember('op_cache',spin_system.sys.enable)

    % Update the ValueStore
    if (~isempty(store))&&(~isKey(store,op_hash))
        put(store,{op_hash},{A});
    end

end

end

% Construct one coefficient-weighted Zeeman product in XYZ indexing
function A=zeeman_term(opspec,coefficient,mults,formalism,operator_type,offset)

% Start the kron
B=sparse(coefficient);

% Over particles
for k=1:numel(opspec)

    % Get state indices
    [L,M]=lin2lm(opspec(k));

    % Get irreducible spherical tensors
    IST=irr_sph_ten(mults(k),L);

    % Update the kron
    B=kron(B,IST{L-M+1});

end

% Move to Liouville space if necessary
if strcmp(formalism,'zeeman-liouv')
    B=hilb2liouv(B,operator_type);
end

% Convert sparse array from CSC to XYZ indexing
[rows,cols,vals]=find(B); A=[rows+offset cols+offset vals];

end

% Input validation function
function grumble(spin_system,operators,spins,operator_type,format)
if ~isfield(spin_system,'bas')
    error('basis set information is missing, run basis() before calling this function.');
end
if (~(ischar(operators)&&ischar(spins)))&&...
   (~(iscell(operators)&&iscell(spins)))&&...
   (~(ischar(operators)&&isnumeric(spins)))
    error('invalid operator specification.');
end
if iscell(operators)&&iscell(spins)&&(numel(operators)~=numel(spins))
    error('spins and operators cell arrays should have the same number of elements.');
end
if iscell(operators)&&any(~cellfun(@ischar,operators))
    error('all elements of the operators cell array should be strings.');
end
if isnumeric(spins)
    if (~isreal(spins))||(~isrow(spins))||any(mod(spins,1)~=0)||any(spins<1)
        error('when numeric, spins must be a row of positive integers.');
    end
    if numel(spins)~=numel(unique(spins))
        error('spin list must not have any repetitions.');
    end
end
if iscell(spins)
    for n=1:numel(spins)
        if (~isreal(spins{n}))||(mod(spins{n},1)~=0)||(spins{n}<1)
            error('when a cell array, spins must contain positive integers.');
        end
    end
    spins=cell2mat(spins(:));
    if numel(spins)~=numel(unique(spins))
        error('spin list must not have any repetitions.');
    end
end
if isempty(spins), error('spin list cannot be empty.'); end
if ~ischar(operator_type)
    error('operator_type must be a character string.');
end
if ~ischar(format)
    error('format must be a character string.');
end
if ~ismember(format,{'csc','xyz'})
    error('format can be either ''csc'' or ''xyz''.');
end
end

% It is nice to know that the computer understands the 
% problem. But I would like to understand it too.
%
% Eugene Wigner

