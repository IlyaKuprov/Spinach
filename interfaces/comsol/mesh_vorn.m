% Voronoi tessellation of a 2D COMSOL mesh. Syntax:
%
%                 mesh=mesh_vorn(mesh)
%
% Parameters:
%
%    mesh - Spinach mesh object with distinct coordinate pairs
%           across all vertices, including inactive ones
%
% Outputs:
%
%    mesh - updated mesh object
%
% ilya.kuprov@weizmann.ac.il
% a.acharya@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=mesh_vorn.m>

function mesh=mesh_vorn(mesh)

% Check consistency
grumble(mesh);

% Run Voronoi tessellation of the mesh
[V,C]=voronoin([mesh.x ...
                mesh.y]);
mesh.vor.vertices=V; 
mesh.vor.cells=C;

% Keep only active cells
mesh.vor.cells=mesh.vor.cells(mesh.idx.active);
mesh.vor.ncells=numel(mesh.vor.cells);

% Refuse unbounded active cells
unbounded=cellfun(@(x)any(x==1),mesh.vor.cells);
if any(unbounded)
    error(['vertices ' int2str(reshape(mesh.idx.active(unbounded),1,[])) ...
           ' have unbounded Voronoi cells and must be inactivated.']);
end

% Voronoi cell area calculation
vor_cell_areas=zeros(mesh.vor.ncells,1);
for n=1:mesh.vor.ncells
    vor_xcoords=mesh.vor.vertices(mesh.vor.cells{n},1);
    vor_ycoords=mesh.vor.vertices(mesh.vor.cells{n},2);
    vor_cell_areas(n)=polyarea(vor_xcoords,vor_ycoords);  
end 

% Add weights to mesh structure 
mesh.vor.weights=vor_cell_areas;

% Find the maximum number of vertices making up the cell
mesh.vor.max_cell_size=max(cellfun(@numel,mesh.vor.cells));

end

% Consistency enforcement
function grumble(mesh)
if (~isfield(mesh,'idx'))||(~isfield(mesh.idx,'active'))
    error('active vertex index is missing from mesh structure.');
end
if size(unique([mesh.x mesh.y],'rows'),1)<size(mesh.x,1)
    error('duplicate vertex coordinates in the mesh.');
end
end

% A man's rights rest in three boxes: the ballot box,
% the jury box, and the cartridge box.
%
% Frederick Douglass

