% Import a Jeschke solvent box for the secular local Carr-Purcell model.
% Reconstruct the tensor-axis convention of the archived mk_cluster()
% in doi:10.5281/zenodo.24462323, without an EasySpin dependency. Syntax:
%
%          [sys,inter]=lcce_solvent(box_file,bath_radius)
%
% Parameters:
%
%    box_file    - character row naming a CC1 file: atom count followed
%                  by element symbols and Cartesian coordinates in Angstrom
%
%    bath_radius - positive scalar electron-proton cutoff in Angstrom,
%                  inclusive
%
% Outputs:
%
%    sys, inter  - input structures for create(); pass the constructed
%                  spin system to lcce_compile()
%
% The electron sits at the arithmetic mean of all atom positions. Keep
% the actual proton coordinates for internuclear interactions. Only for
% constructing each hyperfine tensor use the archived polar/azimuthal
% angles; away from the equator its unoriented axis is (x,y,-abs(z)).
% All retained H sites are protons, independent of the solvent label.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=lcce_solvent.m>

function [sys,inter]=lcce_solvent(box_file,bath_radius)

% Check consistency
grumble(box_file,bath_radius);

% Read the declared atom count and Cartesian coordinates
fid=fopen(box_file,'rt');
if fid<0
    error('could not open the solvent box.');
end
closer=onCleanup(@()fclose(fid));
n_atoms=str2double(fgetl(fid));
atoms=textscan(fid,'%s%f%f%f','CollectOutput',true);
xyz=atoms{2};
if size(xyz,1)~=n_atoms||any(~isfinite(xyz),'all')
    error('incomplete or non-finite solvent box.');
end

% Centre the box on all atoms before selecting protons by distance
xyz=xyz-mean(xyz,1);
xyz=xyz(strcmp(atoms{1},'H')&(vecnorm(xyz,2,2)<=bath_radius),:);
radius=vecnorm(xyz,2,2);
if numel(radius)<2||any(radius==0)
    error('at least two protons are required, and none may coincide with the electron.');
end

% Reconstruct the principal axis of the archived axial hyperfine tensor
cth=xyz(:,3)./radius;
phi=atan2(xyz(:,2)./cth,xyz(:,1)./cth);
st=sqrt(1-cth.^2);
axes=radius.*[-st.*cos(phi) -st.*sin(phi) cth];
if any(~isfinite(axes),'all')
    error('the archived azimuth gives a non-finite hyperfine axis.');
end

% Supply hyperfine tensors explicitly and leave dipolar generation to local CCE
sys.magnet=1.241;
sys.isotopes=[{'E'} repmat({'1H'},1,size(xyz,1))];
sys.tols.prox_cutoff=0;
sys.tols.inter_cutoff=0;
inter.coordinates=[{[0 0 0]};num2cell(xyz,2)];
tensors=zeros(3,3,size(xyz,1));
for k=1:size(xyz,1)
    tensors(:,:,k)=xyz2hfc([0 0 0],axes(k,:),'1H');
end
tensors=1e6*gauss2mhz(tensors,2.00231930436092);
inter.coupling.matrix=cell(numel(sys.isotopes),numel(sys.isotopes));
for k=1:size(xyz,1)
    inter.coupling.matrix{1,k+1}=tensors(:,:,k);
end

end

% Consistency enforcement
function grumble(box_file,bath_radius)
if ~ischar(box_file)||~isrow(box_file)||~isfile(box_file)
    error('box_file must be a character row naming an existing file.');
end
if ~isnumeric(bath_radius)||~isreal(bath_radius)||~isscalar(bath_radius)||...
   ~isfinite(bath_radius)||bath_radius<=0
    error('bath_radius must be a finite positive distance in Angstrom.');
end
end

