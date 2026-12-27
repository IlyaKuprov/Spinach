% Returns an exact zero tensor train with the supplied physical
% dimensions. Syntax:
%
%                      Z=zero_like(A)
%
% Parameters:
%
%    A - tensor train with arbitrary physical mode sizes
%
% Outputs:
%
%    Z - rank-one train with the same mode sizes, zero
%        coefficient, and zero tolerance
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=ttclass/zero_like.m>

function Z=zero_like(A)

% Check consistency
grumble(A);

% Preserve both physical dimensions at each site
dims=sizes(A);
cores=cell(size(dims,1),1);
for k=1:size(dims,1)
    cores{k}=eye(dims(k,:));
end

% Store the zero in the coefficient
Z=ttclass(0,cores,0);

end

% Consistency enforcement
function grumble(A)
if ~isa(A,'ttclass')
    error('a tensor train is required.');
end
end

