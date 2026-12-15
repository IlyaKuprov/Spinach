% Solid angle of a convex spherical polygon as described in
%  
%         https://doi.org/10.1109/TBME.1983.325207
%
% Syntax:
%
%              A=one_vcell_solidangle(v,centre)
%
% Parameters:
%
%     v      - (3 x n) matrix of unit vectors giving
%               the coordinates of each vertex
%
%     centre - centre vertex coordinates, optional
%
% Outputs:
%
%     S      - the solid angle, steradians
%
% brunoluong@yahoo.com
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=one_vcell_solidangle.m>

function S=one_vcell_solidangle(v,centre)

% Check consistency
if nargin<2
    grumble(v);
else
    grumble(v,centre);
end

% Straightforward math
if nargin<2

    % Use the first vertex as the triangle fan centre
    n=size(v,2);
    s=zeros(1,n-2);

    % Accumulate signed triangle contributions
    for k=2:n-1

        % Form a triangle with the first vertex
        T=v(:,[1 k k+1]);

        % Compute its signed half-angle contribution
        num=det(T);
        denom=1+sum(sum(T.*T(:,[2 3 1]),1),2);
        s(k-1)=atan2(num,denom);

    end

else

    % Close the vertex ring around the supplied centre
    v(:,end+1)=v(:,1);
    n=size(v,2);
    s=zeros(1,n-1);

    % Accumulate signed triangle contributions
    for k=1:n-1

        % Form a triangle with the supplied centre
        T=[centre, v(:,[k k+1])];

        % Compute its signed half-angle contribution
        num=det(T);
        denom=1+sum(sum(T.*T(:,[2 3 1]),1),2);
        s(k)=atan2(num,denom);

    end

end

% Sum the signed solid angles
S=2*sum(s);

end

% Consistency enforcement
function grumble(v,centre)
if (~isnumeric(v))||(~isreal(v))||(size(v,1)~=3)||any(~isfinite(v(:)))
    error('v must be a finite real 3 x n array.');
end
if any(abs(sum(v.^2,1)-1)>1e-6)
    error('v must contain unit vectors.');
end
if nargin>1
    if (~isnumeric(centre))||(~isreal(centre))||(~iscolumn(centre))||...
       (numel(centre)~=3)||any(~isfinite(centre(:)))
        error('centre must be a finite real three-element column vector.');
    end
    if abs(norm(centre,2)-1)>1e-6
        error('centre must be a unit vector.');
    end
end
end

% Being a mathematician is a bit like being a manic 
% depressive: you spend your life alternating between
% giddy elation and black despair.
%
% Steven G. Krantz

