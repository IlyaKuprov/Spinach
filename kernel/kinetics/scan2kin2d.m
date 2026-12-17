% Estimate a nine-site jump generator from a periodic two-dihedral
% energy surface using transition state theory. Syntax:
%
%            K=scan2kin2d(phi,psi,energies,temperature)
%
% Parameters:
%
%   phi         - vector of first dihedral angles in degrees, covering
%                 one turn without a repeated endpoint
%
%   psi         - corresponding grid for the second dihedral in degrees
%
%   energies    - real matrix in J/mol, with rows indexed by phi and
%                 columns by psi. Each lower envelope must resolve three
%                 wells, with one minimum per resulting surface sector.
%
%   temperature - positive absolute temperature in kelvin
%
% Outputs:
%
%   K - 9-by-9 generator in inverse seconds. K(m,n) is the rate from n
%       to m. Number the wells on each lower envelope by increasing
%       angle modulo 360 degrees. Site (a,b) has index a+3*(b-1),
%       with the phi index varying fastest.
%
% Note: maxima of the profiles minimised over the other angle divide
%       the torus into nine sectors. A flat extremum ends at the last
%       sample before the slope changes. Only jumps changing one sector
%       index are included, but both angles may relax along a path.
%
% Note: the barrier top is the lowest possible maximum sample energy
%       on a four-neighbour grid path inside the two sectors. Rates use
%       the Eyring equation with unit transmission. Potential energy
%       differences approximate activation free energies; neither
%       friction nor tunnelling is modelled.
%
% See also scan2kin1d, hartree2joule.
% https://goldbook.iupac.org/terms/view/T06470
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=scan2kin2d.m>

function K=scan2kin2d(phi,psi,energies,temperature)

% Check consistency
grumble(phi,psi,energies,temperature);

% Arrange both dihedrals on the periodic grid
[~,rows]=sort(mod(phi,360));
[~,cols]=sort(mod(psi,360));
surface=energies(rows,cols);
surface=surface-min(surface,[],'all');

% Partition the grid at the relaxed profile maxima
a=sectors(min(surface,[],2));
b=sectors(min(surface,[],1).');
sites=a+3*(b.'-1);

% Construct the periodic horizontal and vertical edges
nodes=reshape(1:numel(surface),size(surface));
from=[nodes(:); nodes(:)];
to=[reshape(circshift(nodes,1,1),[],1);...
    reshape(circshift(nodes,1,2),[],1)];
grid=graph(from,to,max(surface(from),surface(to)));

% Identify regional minima, including plateaux and diagonal neighbours
diag_nodes=[reshape(circshift(nodes,[1 1]),[],1);...
            reshape(circshift(nodes,[1 -1]),[],1)];
left=[from; from];
right=[to; diag_nodes];
level=(surface(left)==surface(right));
regions=conncomp(graph(left(level),right(level),[],numel(surface)));
uphill=[left(surface(left)>surface(right)); right(surface(right)>surface(left))];
bottom=~ismember(regions,regions(uphill));
min_ids=regions(bottom);
min_sites=sites(bottom);
if (numel(unique(min_ids))~=9)||(numel(unique(min_sites))~=9)||...
   (size(unique([min_ids(:) min_sites(:)],'rows'),1)~=9)
    error('the surface must have one resolved minimum in each of nine sectors.');
end

% Locate the lowest sample in each sector
wells=zeros(9,1);
for n=1:9

    % Check that the regional minimum is lowest within its sector
    members=(sites==n);
    wells(n)=find(members&reshape(bottom,size(sites)),1);
    if surface(wells(n))>min(surface(members))
        error('a sector minimum lies outside its resolved well.');
    end

end

% Connect neighbouring sectors along either dihedral
tops=inf(9);
pairs=reshape(1:9,3,3);
targets=[circshift(pairs,-1,1) circshift(pairs,-1,2)];
for k=1:numel(targets)

    % Restrict the path to the two participating sectors
    n=mod(k-1,9)+1;
    m=targets(k);
    keep=find((sites==n)|(sites==m));
    tree=minspantree(subgraph(grid,keep));

    % The unique tree path minimises the largest edge weight
    [~,ends]=ismember(wells([n m]),keep);
    path=shortestpath(tree,ends(1),ends(2));
    tops(m,n)=max(surface(keep(path)));
    tops(n,m)=tops(m,n);

end

% Apply the common barrier top in both directions
gas_const=6.02214076e23*1.380649e-23;
K=kelvin2hz(temperature)*exp(-(tops-surface(wells).')/(gas_const*temperature));
K=K-diag(sum(K,1));

end

% Label circular intervals between successive maxima by their minima
function labels=sectors(profile)

% Skip level steps before locating turning points
slope=circshift(profile,-1)-profile;
steps=find(slope~=0);
rising=slope(steps)>0;
peaks=steps(~rising&circshift(rising,1));
wells=steps(rising&~circshift(rising,1));
if numel(wells)~=3
    error('each relaxed angular profile must resolve three wells.');
end

% Assign each maximum to the preceding well
bins=mod(cumsum(ismember((0:numel(profile)-1).',peaks)),3)+1;
[~,labels]=ismember(bins,bins(wells));

end

% Consistency enforcement
function grumble(phi,psi,energies,temperature)
if ~isa(phi,'double')||~isreal(phi)||~isvector(phi)||any(~isfinite(phi))||...
   numel(unique(mod(phi,360)))~=numel(phi)
    error('phi must be a finite real double vector with distinct angles modulo 360.');
end
if ~isa(psi,'double')||~isreal(psi)||~isvector(psi)||any(~isfinite(psi))||...
   numel(unique(mod(psi,360)))~=numel(psi)
    error('psi must be a finite real double vector with distinct angles modulo 360.');
end
if ~isa(energies,'double')||~isreal(energies)||any(~isfinite(energies),'all')||...
   ~isequal(size(energies),[numel(phi) numel(psi)])
    error('energies must be a finite real double matrix with phi rows and psi columns.');
end
if ~isa(temperature,'double')||~isreal(temperature)||~isscalar(temperature)||...
   ~isfinite(temperature)||(temperature<=0)
    error('temperature must be a positive finite real double scalar.');
end
end

