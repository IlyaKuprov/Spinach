% Euler angles of the inverse rotation in the ZYZ convention used by
% Spinach. The same operation converts between active and passive
% Euler angle conventions. Syntax:
%
%                        angles=euler_inv(angles)
%
% Parameters:
%
%    angles  - an array with three columns containing
%              alpha, beta, and gamma angles (radians)
%              of ZYZ rotations in its rows
%
% Outputs:
%
%    angles  - an array of the same size containing
%              ZYZ Euler angles (radians) of the in-
%              verse rotations in its rows
%
% Note: the inverse of euler2dcm(alpha,beta,gamma) rotation matrix
%       is euler2dcm(-gamma,-beta,-alpha).
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=euler_inv.m>

function angles=euler_inv(angles)

% Check consistency
grumble(angles);

% Reverse the order and change the signs
angles=-angles(:,[3 2 1]);

end

% Consistency enforcement
function grumble(angles)
if (~isnumeric(angles))||(~isreal(angles))||...
   (~ismatrix(angles))||(size(angles,2)~=3)||...
   any(~isfinite(angles),'all')
    error('angles must be a real array with three columns.');
end
end

