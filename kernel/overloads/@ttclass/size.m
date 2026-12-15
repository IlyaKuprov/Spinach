% Returns the size of the matrix represented by a tensor train.
% The output mimics Matlab's size function. Syntax:
%
%                      [m,n]=size(tt,dim)
%
% Parameters:
%
%    tt  - a tensor train representation of a matrix
%
%    dim - (optional) integer specifying dimension
%
% Outputs:
%
%    m,n - integers specifying the dimensions
%
% Note: for large tt matrices, m and n may be too large to fit
%       into the maximum integer permitted by Matlab.
%
% d.savostyanov@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=ttclass/size.m>

function varargout=size(tt,dim)

% Multiply up physical dimensions of all cores
m=prod(cellfun(@(x)size(x,2),tt.cores),1);
n=prod(cellfun(@(x)size(x,3),tt.cores),1);

% Compose the answer
if (nargin==1)&&(nargout<=1)
    varargout{1}=[m(1) n(1)];
elseif (nargin==1)&&(nargout==2)
    varargout{1}=m(1);
    varargout{2}=n(1);
elseif (nargin==2)&&(dim==1)
    varargout{1}=m(1);
elseif (nargin==2)&&(dim==2)
    varargout{1}=n(1);
else
    error('incorrect call syntax.');
end

% Check for dimensions exceeding intmax
if any(cellfun(@(x)any(x(:)>intmax),varargout))
    error('tensor train dimensions exceed Matlab''s intmax.');
end

end

% Will fluorine ever have practical applications? It is very
% difficult to answer this question. I may, however, say in
% all sincerity that I gave this subject little thought when
% I undertook my researches, and I believe that all the chem-
% ists whose attempts preceded mine gave it no more conside-
% ration. A scientific research is a search after truth, and
% it is only after discovery that the question of applicabi-
% lity can be usefully considered.
%
% Henri Moissan

