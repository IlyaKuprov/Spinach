% Arnoldi procedure for the creation of an orthonormal Krylov basis
% from repeated action by an operator on a vector. The procedure is
% numerically unstable and must be used with caution. Syntax:
%
%                     [V,H]=arnoldi(Op,v0,niter)
%
% Parameters:
%
%    Op     - function handle taking in a column vector 
%             and returning another column vector
%
%    v0     - starting vector of the Arnoldi process
%
%    niter  - maximum number of iterations, giving at
%             most niter+1 basis vectors
%
% Outputs:
%
%    V - a matrix containing the orthonormal basis vec-
%        tors of the Krylov subspace in columns
%
%    H - extended Hessenberg matrix
%
% V and H are truncated at numerical Krylov breakdown. A residual
% no larger than numel(v0)*eps times the operator image norm is
% treated as projection roundoff.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=arnoldi.m>

function [V,H]=arnoldi(Op,v0,niter)

% Check consistency
grumble(Op,v0,niter);

% Preallocate outputs
V=zeros(numel(v0),niter+1,'like',1i);
H=zeros(niter+1,niter,'like',1i);

% First vector
V(:,1)=v0/norm(v0,2);

% Iteration loop
for n=1:niter
    
    % Scale the projection roundoff by the unprojected image norm
    V(:,n+1)=Op(V(:,n));
    image_norm=norm(V(:,n+1),2);
    
    % Gram-Schmidt loop
    for k=1:n
        
        % Get the scalar product
        H(k,n)=V(:,k)'*V(:,n+1);
        
        % Remove its contribution
        V(:,n+1)=V(:,n+1)-H(k,n)*V(:,k);
        
    end
    
    % Compute the norm
    H(n+1,n)=norm(V(:,n+1),2);

    % Stop before normalising projection roundoff
    if H(n+1,n)<=numel(v0)*eps*image_norm
        V=V(:,1:n);
        H=H(1:n,1:n);
        return;
    end

    % Divide out the norm
    V(:,n+1)=V(:,n+1)/H(n+1,n);
    
end

end

% Consistency enforcement
function grumble(Op,v0,niter)
if ~isa(Op,'function_handle')
    error('Op must be a function handle.');
end
if (~isnumeric(v0))||(~iscolumn(v0))
    error('v0 must be a column vector');
end
if (~isnumeric(niter))||(~isreal(niter))||...
   (~isscalar(niter))||(mod(niter,1)~=0)||niter<0
    error('niter must be a non-negative real integer');
end
end

% Life cannot just be about solving one sad problem after 
% another. There need to be things that inspire you, that
% make you glad to wake up in the morning and be part of 
% humanity. That is why we did it.
%
% Elon Musk, about launching his car 
% in the general direction of Mars.

