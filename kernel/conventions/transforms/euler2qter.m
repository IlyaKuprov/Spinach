% Converts Euler angles (ZYZ active convention) into a unit
% quaternion in the active convention, matching euler2dcm.m
% function. Syntax:
%
%                q=euler2qter(alpha,beta,gamma)
%
%                            OR
%
%                q=euler2qter([alpha beta gamma])
%
% Parameters:
%
%    alpha              - leftmost Z angle,
%                         radians, real scalar or column vector
%
%    beta               - Y rotation,
%                         radians, real scalar or column vector
%
%    gamma              - rightmost Z angle in the active ZYZ product,
%                         radians, real scalar or column vector
%
%    [alpha beta gamma] - real N-by-3 array in radians, one rotation
%                         per row, or a three-element column vector
%
% Separate angle columns must have equal lengths.
%
% Outputs:
%
%    q - structure with four fields q.u, q.i, q.j, q.k giving
%        the four components of the quaternion; each field is an
%        N-by-1 column for N rotations
%
% Note: the quaternion returned represents the same rotation
%       as euler2dcm(alpha,beta,gamma); it is converted into
%       that matrix by qter2dcm.m function.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=euler2qter.m>

function q=euler2qter(arg1,arg2,arg3)

% Adapt to the input style
if nargin==1

    % Validate the packed angles before indexing
    grumble(arg1);

    % Read one rotation per row or a single column triplet
    if iscolumn(arg1)
        alp=arg1(1);
        bet=arg1(2);
        gam=arg1(3);
    else
        alp=arg1(:,1);
        bet=arg1(:,2);
        gam=arg1(:,3);
    end

elseif nargin==3

    % Check separate Euler angles
    grumble(arg1,arg2,arg3);
    alp=arg1; bet=arg2; gam=arg3;

else

    % Bomb out in all other cases
    error('incorrect number of input arguments.');

end

% Compute the quaternion
q.u=cos(bet/2).*cos((alp+gam)/2);
q.i=sin(bet/2).*sin((gam-alp)/2);
q.j=sin(bet/2).*cos((gam-alp)/2);
q.k=cos(bet/2).*sin((alp+gam)/2);

end

% Consistency enforcement
function grumble(alp,bet,gam)
if nargin==1
    if (~isnumeric(alp))||(~isreal(alp))||...
       ~((ismatrix(alp)&&(size(alp,2)==3))||(iscolumn(alp)&&(numel(alp)==3)))
        error('expected a real three-element vector or an N-by-3 matrix.');
    end
    return
end
if (~isnumeric(alp))||(~isreal(alp))||(~iscolumn(alp))||...
   (~isnumeric(bet))||(~isreal(bet))||(~iscolumn(bet))||...
   (~isnumeric(gam))||(~isreal(gam))||(~iscolumn(gam))
    error('Euler angles must be real scalars or column vectors.');
end
if (numel(alp)~=numel(bet))||(numel(bet)~=numel(gam))
    error('alpha, beta, and gamma must have the same number of elements.');
end
end

