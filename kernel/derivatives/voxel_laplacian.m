% Finite-volume Laplacian on a Cartesian mask. Syntax:
%
%              D=voxel_laplacian(mask,spacing,boundary)
%
% Parameters:
%
%   mask     - logical array of permeable voxels in [X Y Z] order
%   spacing  - 1-by-3 voxel edge lengths in metres
%   boundary - 'reflecting' or 'periodic' at the box faces;
%              internal mask boundaries always have zero flux
%
% Outputs:
%
%   D - sparse numel(mask)-square Laplacian in inverse square metres;
%       masked-out sites have zero rows and columns
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=voxel_laplacian.m>

function D=voxel_laplacian(mask,spacing,boundary)

% Check consistency
grumble(mask,spacing,boundary);

% Add each open positive face with its inverse squared spacing
nvox=numel(mask);
indices=reshape(1:nvox,size(mask));
D=sparse(nvox,nvox);
for n=1:3

    % A singleton axis has no flux
    if size(mask,n)==1
        continue
    end

    % Pair neighbouring cells across each face, including the periodic seam
    neighbours=circshift(indices,-1,n);
    open=mask&mask(neighbours);
    if strcmp(boundary,'reflecting')

        % Close the last outward face along this axis
        last={':',':',':'};
        last{n}=size(mask,n);
        open(last{:})=false;

    end

    % The same face carries opposite fluxes into its two cells
    tails=find(open(:));
    heads=neighbours(tails);
    faces=sparse(tails,heads(:),1/spacing(n)^2,nvox,nvox);
    D=D+faces+faces.';

end

% Subtract the outgoing flux at each cell
D=D-spdiags(sum(D,2),0,nvox,nvox);

end

% Consistency enforcement
function grumble(mask,spacing,boundary)
if ~islogical(mask)||isempty(mask)||(ndims(mask)>3)
    error('mask must be a non-empty logical Cartesian array.');
end
if (~isa(spacing,'double'))||(~isequal(size(spacing),[1 3]))||...
   (~isreal(spacing))||any(~isfinite(spacing))||any(spacing<=0)
    error('spacing must contain three finite positive voxel widths in metres.');
end
if ~ischar(boundary)||~ismember(boundary,{'reflecting','periodic'})
    error('boundary must be reflecting or periodic.');
end
end

