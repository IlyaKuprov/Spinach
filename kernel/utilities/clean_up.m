% Array clean-up utility. Rounds real and imaginary parts separately
% to the nearest multiple of nonzero_tol, with ties away from zero,
% and selects sparse or full storage by non-zero density. Implicit
% identities and polyadic operators are returned unchanged. Syntax:
%
%                 A=clean_up(spin_system,A,nonzero_tol)
%
% Parameters:
%
%            A  - a numerical array, an operator, or a cell array thereof
%
%   nonzero_tol - rounding grid spacing
%
% Outputs:
%
%            A  - cleaned-up array
%
% ilya.kuprov@weizmann.ac.il
% alex_nevzorov@ncsu.edu
%
% <https://spindynamics.org/wiki/index.php?title=clean_up.m>

function A=clean_up(spin_system,A,nonzero_tol)

% Skip implicit identities
if isa(A,'opium'), return; end

% Skip if disabled
if (nonzero_tol==0)||isnan(nonzero_tol), return; end

% Process cells recursively
if iscell(A)
    for n=1:numel(A)
        A{n}=clean_up(spin_system,A{n},nonzero_tol);
    end
    return
end

% Check consistency
grumble(A,nonzero_tol);

% Reciprocal rescaling of polyadic factors leaves the operator unchanged
if isa(A,'polyadic'), return; end

% Check if clean-up is allowed
if ~ismember('clean-up',spin_system.sys.disable)

    % Use memory-hungry generic method
    A=nonzero_tol*round((1/nonzero_tol)*A);

    % A small non-zero matrix should always be full
    if issparse(A)&&(nnz(A)>0)&&...
       any(size(A)<spin_system.tols.small_matrix), A=full(A); end
    
    % A big sparse matrix with too many non-zeros should be full
    if issparse(A)&&(nnz(A)/numel(A)>spin_system.tols.dense_matrix), A=full(A); end
    
    % A big full matrix with too few non-zeros should be sparse
    if (~issparse(A))&&(nnz(A)/numel(A)<spin_system.tols.dense_matrix)&&...
                       (all(size(A)>spin_system.tols.small_matrix))
        A=sparse(A);
    end
    
end

end

% Consistency enforcement
function grumble(A,nonzero_tol)
if (~isnumeric(A))&&(~isa(A,'polyadic'))
    error('A must be numeric.');
end
if ~isnumeric(nonzero_tol)
    error('the tolerance parameter must be numeric.');
end
if (~isreal(nonzero_tol))||(numel(nonzero_tol)~=1)||(nonzero_tol<=0)
    error('nonzero_tol parameter must be a positive real number.');
end
end

% The most dangerous man to any government is the man who is able to think
% things out for himself, without regard to the prevailing superstitions
% and taboos.
%
% H.L. Mencken

