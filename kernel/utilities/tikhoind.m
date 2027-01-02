% Analytical Tikhonov regularised solution to K*x=y without any
% constraints (sign-indefinite output). Syntax:
%
%                [x,err,reg]=tikhoind(K,D,y,lam)
%
% Parameters:
%
%    K      - m-by-n kernel matrix, may be complex
%
%    D      - p-by-n regularisation matrix
%
%    y      - a column vector, may be complex
%
%    lam    - Tikhonov regularisation parameter
%
% Outputs:
%
%    x      - a possibly complex vector, a minimum of
%             norm(K*x-y,2)^2+lambda*norm(D*x,2)^2
%
%    err    - error signal norm(K*x-y,2)^2
%
%    reg    - regularisation signal norm(D*x,2)^2
%
% Note: for best numerical performance, scale K to have approxima-
%       tely unit 2-norm, and y to have approximately unit 1-norm.
%
% Note: see tikhonov.m for the positive-constraned solver.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=tikhoind.m>

function [x,err,reg]=tikhoind(K,D,y,lam)

% Check consistency
grumble(K,D,y,lam);

% Analytical solution
x=((K'*K)+lam*(D'*D))\(K'*y);

% Error and regularisation signals
if nargout>1, err=norm(K*x-y,2)^2; end
if nargout>2, reg=norm(D*x,2)^2; end

end

% Consistency enforcement
function grumble(K,D,y,lam)
if (~isnumeric(K))||(~isnumeric(D))||...
   (~isnumeric(y))||(~isnumeric(lam))
    error('all inputs must be numeric.');
end
if (~ismatrix(K))||(~ismatrix(D))||(size(K,2)~=size(D,2))
    error('K and D must be matrices with the same number of columns.');
end
if size(K,1)~=size(y,1)
    error('dimensions of K and y are not consistent.');
end
if (~isreal(lam))||(~isscalar(lam))||(lam<0)
    error('lam must be a positive real scalar.');
end
end

% It is easy to love a country that is famous for 
% chocolate and beer.
% 
% Barack Obama, about Belgium

