% Imports ASCII 2D flow velocity files produced by COMSOL. Syntax:
%
%               mesh=comsol_velo(mesh,file_name)
%
% Parameters:
%
%    mesh  - mesh object produced by comsol_mesh()
%
%    file_name    - character array naming the ASCII export with
%                   three metadata lines after % Nodes: N, then
%                   a header starting with x y and N vertex rows.
%                   Unique u and v labels may appear in either
%                   order alongside other uniquely named fields.
%
% Outputs:
%
%    the following fields are added to the mesh object
%
%       mesh.u, mesh.v      - column vectors with velocities
%                             at each vertex of the mesh
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=comsol_velo.m>

function mesh=comsol_velo(mesh,file_name)

% Check consistency
grumble(file_name);

% Identify the two components independently of expression order
[labels,data]=comsol_fields(file_name);
[found,cols]=ismember({'u','v'},labels);
if ~all(found), error('expected both u and v velocity fields.'); end
disp(['found ' num2str(size(data,1)) ' velocity readouts']);

% Check that vertex locations are the same
if (norm(mesh.x-data(:,1),1)>1e-6)||...
   (norm(mesh.y-data(:,2),1)>1e-6)
    error('vertex locations are different in the velocity file.');
end

% Store velocities
mesh.u=data(:,cols(1)); mesh.v=data(:,cols(2));

end

% Consistency enforcement
function grumble(file_name)
if ~ischar(file_name)
    error('file_name must be a character string.');
end
end

% Words have no power to impress the mind without
% the exquisite horror of their reality.
% 
% Edgar Allan Poe

