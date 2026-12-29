% Computes multipole moments from a set of points with user-specified 
% spin populations. Syntax:
%
%                 Ilm=points2mult(xyz,mxyz,rho,L,method)
%
% The multipoles in question are described in Equation 32 of:
%
%                  http://dx.doi.org/10.1039/C6CP05437D
%
% Parameters: 
% 
%    xyz    - coordinates as [x y z] with multiple rows,
%             at which density rho is evaluated, in Angstroms.
% 
%    mxyz   - paramagnetic centre coordinates as [x y z], in 
%             Angstroms.
% 
%    L      - array of ranks of spherical harmonics of the 
%             probability density
% 
%    rho    - column of the densities at the points xyz
% 
%    method - 'points' or 'grid'. If the spin density is supplied 
%             as Mulliken spin populations at individual nuclei,
%             choose 'points'; if the spin density is supplied as
%             a probability on a uniform cubic grid obtained from
%             ndgrid() function and vectorised, use 'grid'.
%
% Output:
% 
%     Ilm  - multipole moments of the probability density 
%
% ilya.kuprov@weizmann.ac.il
% e.suturina@bath.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=points2mult.m>

function Ilm=points2mult(xyz,mxyz,rho,L,method)

% Check consistency
grumble(xyz,mxyz,rho,L);

% Put the metal at the origin
xyz=xyz-kron(mxyz,ones(size(xyz,1),1));

% At the centre only the constant harmonic survives
off_centre=any(xyz~=0,2);
r=zeros(size(xyz,1),1,'like',xyz);
theta=r;
phi=r;
[r(off_centre),theta(off_centre),phi(off_centre)]=...
    xyz2sph(xyz(off_centre,1),xyz(off_centre,2),xyz(off_centre,3));

% Compute the coefficients
for n=1:numel(L)
    ell=L(n);
    for m=0:ell
        if m==0
            Ilm{n}(ell+1)=sum(rho.*r.^ell.*spher_harmon(ell,0,theta,phi));           %#ok<AGROW>
        else
            Ilm{n}( m+ell+1)=+real(sum(rho.*r.^ell.*spher_harmon(ell,m,theta,phi))); %#ok<AGROW>
            Ilm{n}(-m+ell+1)=-imag(sum(rho.*r.^ell.*spher_harmon(ell,m,theta,phi))); %#ok<AGROW>
        end
    end
end

% Process the options
switch method
    
    case 'grid'
        
        % Compute the volume element
        x=unique(xyz(:,1)); dx=(max(x)-min(x))/(numel(x)-1);
        y=unique(xyz(:,2)); dy=(max(y)-min(y))/(numel(y)-1);
        z=unique(xyz(:,3)); dz=(max(z)-min(z))/(numel(z)-1);
        
        % Apply the volume element
        Ilm=Ilm*dx*dy*dz;
        
    case 'points'
        
        % No action necessary
        
end

end

% Consistency enforcement
function grumble(xyz,mxyz,rho,L)
if (~isnumeric(xyz))||(~isreal(xyz))||(size(xyz,2)~=3)
    error('xyz must be an Nx3 array of atomic coordinates.');
end
if (~isnumeric(rho))||(size(rho,2)~=1)||(~isreal(rho))
    error('rho parameter should be a real column vector.');
end
if size(xyz,1)~=size(rho,1)
    error('the number of rows in xyz and rho arguments must be the same.');
end
if (~isnumeric(mxyz))||(size(mxyz,2)~=3)||(size(mxyz,1)~=1)||(~isreal(mxyz))
    error('mxyz parameter should be a real row vector with three elements.');
end
if (~isnumeric(L))||(~isreal(L))
    error('L must be a real vector.');
end
end

% You can fall out with the master; that doesn't matter at all. The 
% three people in a college you must never fall out with are the head
% gardener, the head porter and the head chef.
%
% Rory Sutherland

