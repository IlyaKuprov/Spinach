% Single-spin irreducible spherical tensor operators T(k,m)  
% obeying the following commutation relation:
%
%                      [Lz,T_km]=m*T_km
% 
% Syntax:
%
%                    T=irr_sph_ten(mult,k)
%
% Parameters:
%
%     mult - multiplicity of the spin in question
%
%        k - irreducible spherical tensor rank (optional)
%
% Outputs:
%
%        T - a two-argument call returns a cell array of 
%            tensors of rank k in the order of decreasing
%            projection. A single argument call produces
%            tensors of all ranks and puts them into a 
%            cell array in the order of increasing rank,
%            and decreasing projection within each rank.
%
% Note: operator normalisation in spin dynamics is not a good
% idea. The only way to make the formalism independent of the
% spin quantum number is to impose identical commutation rela-
% tions rather than equal matrix norms.
%
% ilya.kuprov@weizmann.ac.il
% hannah.hogben@chem.ox.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=irr_sph_ten.m>

function T=irr_sph_ten(mult,k)

% Adapt to the input style
if nargin==1

    % Check consistency
    grumble(mult);
    
    % Generate tensors of all ranks and put them into a cell array
    T=cell(mult^2,1);
    
    % Fill in recursively
    for n=0:(mult-1)
        T((n^2+1):((n+1)^2))=irr_sph_ten(mult,n);
    end

elseif nargin==2

    % Check consistency
    grumble(mult,k);
    
    % Process zero-rank requests
    if k==0
        
        % Return a unit matrix
        T={speye(mult)};
        
    else
        
        % Get Pauli matrices
        L=pauli(mult);
        
        % Preallocate the cell array
        T=cell(2*k+1,1);
        
        % Get the top state
        T{1}=((-1)^k)*(2^(-k/2))*L.p^k;
        
        % Fix the common tensor norm from the highest projection
        scale=norm(T{1},'fro');
        dim=size(L.p,1);
        T{end}=(-1)^k*T{1}';

        % Squared ladder amplitudes including the two vanishing edges
        ladder=(0:dim).*(dim:-1:0);

        % Solve the adjoint Casimir equation on each superdiagonal
        for q=0:(k-1)

            % Start at the upper edge with the Condon-Shortley sign
            width=dim-q;
            vals=zeros(1,width);
            vals(1)=(-1)^q;
            prev=0;

            % Recur only to the centre to avoid the growing solution
            for n=1:floor((width-1)/2)

                % Advance the three-term recurrence by one row
                diag_val=ladder(n)+ladder(n+q+1)-(k-q)*(k+q+1);
                off_diag=sqrt(ladder(n+1)*ladder(n+q+1));
                vals(n+1)=(diag_val*vals(n)-prev)/off_diag;
                prev=off_diag*vals(n);

            end

            % Reflect by parity and restore the common rank norm
            vals(end:-1:width-floor(width/2)+1)=(-1)^(k-q)*vals(1:floor(width/2));
            if mod(width,2)&&mod(k-q,2)
                vals((width+1)/2)=0;
            end
            vals=vals*(scale/norm(vals,2));
            rows=1:width;
            T{k+1-q}=sparse(rows,rows+q,vals,dim,dim);
            if q>0
                T{k+1+q}=(-1)^q*T{k+1-q}';
            end

        end

    end

else

    % Catch incorrect calls
    error('the number of input arguments must be one or two.');

end

end

% Consistency enforcement
function grumble(mult,k)
if (~isnumeric(mult))||(~isscalar(mult))||(~isreal(mult))||...
   (~isfinite(mult))||(mult<1)||(mod(mult,1)~=0)
    error('mult must be a positive integer.');
end
if nargin==2
    if (~isnumeric(k))||(~isscalar(k))||(~isreal(k))||...
       (~isfinite(k))||(k<0)||(k>=mult)||(mod(k,1)~=0)
        error('k must be an integer between 0 and mult-1.');
    end
end
end

% I swear by my life and my love of it that I will never 
% live for the sake of another man, nor ask another man
% to live for mine.
%
% Ayn Rand, "Atlas Shrugged"

