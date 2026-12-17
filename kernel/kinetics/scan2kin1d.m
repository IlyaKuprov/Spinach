% Estimate a three-site methyl jump generator from a periodic torsional
% scan using transition state theory. Syntax:
%
%                  K=scan2kin1d(angles,energies,temperature)
%
% Parameters:
%
%   angles      - vector of distinct dihedral angles in degrees covering
%                 one turn, without a repeated endpoint
%
%   energies    - vector of molar energies in J/mol at the corresponding
%                 angles, resolving three distinct wells
%
%   temperature - positive absolute temperature in kelvin
%
% Outputs:
%
%   K - 3-by-3 generator in inverse seconds, acting on a population
%       column. K(m,n) is the rate from n to m. Sites are ordered by
%       increasing minimum angle modulo 360 degrees. A flat minimum
%       is represented by its last sample before the rise.
%
% Note: each intervening sampled maximum supplies one shared barrier
%       top. The Eyring estimate assumes unit transmission and uses
%       the energy rise from each well as an activation free energy.
%       With equal barriers, the site residence time is 1/(2*k_jump).
%
% See also scan2kin2d, hartree2joule.
% https://goldbook.iupac.org/terms/view/T06470
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=scan2kin1d.m>

function K=scan2kin1d(angles,energies,temperature)

% Check consistency
grumble(angles,energies,temperature);

% Order the samples around the circle
[~,order]=sort(mod(angles(:),360));
profile=energies(:);
profile=profile(order);

% Locate falls followed by rises, skipping flat intervals
slope=circshift(profile,-1)-profile;
steps=find(slope~=0);
wells=steps((slope(steps)>0)&(circshift(slope(steps),1)<0));
if numel(wells)~=3
    error('the periodic scan must resolve three minima.');
end

% Traverse the three arcs, including the one crossing zero
tops=zeros(3);
for n=1:3

    % Find the highest sample on this arc
    m=mod(n,3)+1;
    span=mod(wells(m)-wells(n),numel(profile));
    arc=mod(wells(n)-1+(0:span),numel(profile))+1;
    tops(m,n)=max(profile(arc));
    tops(n,m)=tops(m,n);

end

% Subtract the departure well energy from each barrier top
tops(1:4:end)=Inf;
gas_const=6.02214076e23*1.380649e-23;
K=kelvin2hz(temperature)*exp(-(tops-profile(wells).')/(gas_const*temperature));

% Balance the outgoing flux in each column
K=K-diag(sum(K,1));

end

% Consistency enforcement
function grumble(angles,energies,temperature)
if ~isa(angles,'double')||~isreal(angles)||~isvector(angles)||...
   any(~isfinite(angles))||numel(unique(mod(angles,360)))~=numel(angles)
    error('angles must be a finite real double vector with distinct angles modulo 360.');
end
if ~isa(energies,'double')||~isreal(energies)||~isvector(energies)||...
   any(~isfinite(energies))||numel(energies)~=numel(angles)
    error('energies must contain one finite real double per angle.');
end
if ~isa(temperature,'double')||~isreal(temperature)||~isscalar(temperature)||...
   ~isfinite(temperature)||(temperature<=0)
    error('temperature must be a positive finite real double scalar.');
end
end

