% Polyadic addition operation. Does not perform the actual additi-
% on, but instead stores the operands as a sum of unopened Kronec-
% ker products. Syntax:
%
%                            c=plus(a,b)
%
% Parameters:
%
%   a,b   - polyadic objects
%
% Outputs:
%
%   c     - polyadic object
%
% Note: use this operation sparingly - the additions are simply 
%       buffered, and all subsequent operations will be slower.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=polyadic/plus.m>

function c=plus(a,b)

% Check consistency
grumble(a,b);

% Run shortcuts
if nnz(a)==0, c=simplify(b); return, end
if nnz(b)==0, c=simplify(a); return, end

% Possible cases
if ~isa(a,'polyadic')
    
    % Matrix + polyadic
    if isempty(b.prefix)&&isempty(b.suffix)

        % Append the left matrix as a single core
        c=b; c.cores=[b.cores {{a}}];
        c.core_dims=[b.core_dims {{[]}}]; c.core_adj=[b.core_adj {{[]}}];

    else

        % Keep the prefixed or suffixed term intact
        c=polyadic({{a},{b}});

    end
        
elseif ~isa(b,'polyadic')
    
    % Polyadic + matrix
    if isempty(a.prefix)&&isempty(a.suffix)

        % Append the right matrix as a single core
        c=a; c.cores=[a.cores {{b}}];
        c.core_dims=[a.core_dims {{[]}}]; c.core_adj=[a.core_adj {{[]}}];

    else

        % Keep the prefixed or suffixed term intact
        c=polyadic({{a},{b}});

    end
    
else
    
    % Polyadic + polyadic 
    if isempty(a.prefix)&&isempty(a.suffix)&&...
       isempty(b.prefix)&&isempty(b.suffix)

        % Concatenate both core lists and their metadata
        c=a; c.cores=[a.cores b.cores];
        c.core_dims=[a.core_dims b.core_dims]; c.core_adj=[a.core_adj b.core_adj];

    else

        % Keep each term with its own prefixes and suffixes
        c=polyadic({{a},{b}});

    end
       
end

% Validate the combined buffer and simplify
validate(c); c=simplify(c);

end

% Consistency enforcement
function grumble(a,b)
[nrows_a,ncols_a]=size(a); 
[nrows_b,ncols_b]=size(b);
if (~isscalar(a))&&(~isscalar(b))
    if (nrows_a~=nrows_b)||(ncols_a~=ncols_b)
        error('operands must represent matrices of the same dimension.');
    end
end
end

% The best revenge is massive success.
%
% Frank Sinatra

