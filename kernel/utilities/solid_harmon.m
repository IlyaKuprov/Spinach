% Regular solid harmonics in Cartesian coordinates. Syntax:
%
%                  R=solid_harmon(l,m,xyz)
%
% Parameters:
%
%     l    - non-negative integer degree
%
%     m    - integer order between -l and l
%
%     xyz  - real N-by-3 array of Cartesian coordinates
%
% Outputs:
%
%     R    - N-by-1 column of r^l Y_l^m in the convention of
%            spher_harmon, evaluated without polar angles
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=solid_harmon.m>

function R=solid_harmon(l,m,xyz)

% Check consistency
grumble(l,m,xyz);

% Use floating-point arithmetic for integer coordinates and indices
xyz=double(xyz);
l=double(l);
m=double(m);

% Start with the normalised constant harmonic
R=ones(size(xyz,1),1)/sqrt(4*pi);

% Build the sectoral harmonic including the Condon-Shortley phase
if m~=0
    xy=xyz(:,1)+1i*xyz(:,2);
    for k=1:abs(m)
        R=-sqrt((2*k+1)/(2*k))*xy.*R;
    end
end

% Raise the degree at fixed order by the normalised Legendre recurrence
if l>abs(m)
    z=xyz(:,3);
    prev=R;
    R=sqrt(2*abs(m)+3)*z.*R;
end

% Advance from the two lowest degrees without dividing by the radius
if l>abs(m)+1

    % Squared radii are common to all degrees
    r2=sum(xyz.^2,2);
    for k=(abs(m)+2):l

        % Combine the previous two homogeneous polynomials
        a=sqrt((4*k^2-1)/(k^2-m^2));
        b=sqrt((2*k+1)*((k-1)^2-m^2)/((2*k-3)*(k^2-m^2)));
        next=a*z.*R-b*r2.*prev;
        prev=R;
        R=next;

    end

end

% Recover negative orders by conjugation
if m<0
    R=(-1)^abs(m)*conj(R);
end

end

% Consistency enforcement
function grumble(l,m,xyz)
if (~isnumeric(l))||(~isreal(l))||(~isscalar(l))||(mod(l,1)~=0)||(l<0)
    error('l must be a non-negative integer.');
end
if (~isnumeric(m))||(~isreal(m))||(~isscalar(m))||(mod(m,1)~=0)||(abs(m)>l)
    error('m must be an integer between -l and l.');
end
if (~isnumeric(xyz))||(~isreal(xyz))||(~ismatrix(xyz))||(size(xyz,2)~=3)||any(~isfinite(xyz),'all')
    error('xyz must be a finite real N-by-3 array.');
end
end

