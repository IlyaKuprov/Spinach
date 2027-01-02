% Imports ASCII 2D concentration files produced by COMSOL. Syntax:
%
%      spin_system=comsol_conc(spin_system,file_name)
%
% Parameters:
%
%    spin_system  - Spinach spin system object
%
%    file_name    - character array naming the ASCII export with
%                   three metadata lines after % Nodes: N, then
%                   a header starting with x y and N vertex rows.
%                   All remaining fields except meshelement must
%                   be concentrations with unique labels.
%
% Outputs:
%
%    the following fields are added to spin_system object
%
%       mesh.c    - stack of column vectors with 
%                   concentrations (in rows) at
%                   each vertex of the mesh
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=comsol_conc.m>

function spin_system=comsol_conc(spin_system,file_name)

% Check consistency
grumble(spin_system,file_name);

% Keep all species in file order
[labels,data]=comsol_fields(file_name);
species=~ismember(labels,{'x','y','meshelement'});
if ~any(species), error('no concentration fields found.'); end
spin_system.mesh.c=data(:,species);
report(spin_system,[num2str(size(data,1)) ' concentration readouts']);
report(spin_system,['for ' num2str(nnz(species)) ' substances']);

% Check that vertex locations are the same
if (norm(spin_system.mesh.x-data(:,1),1)>1e-6)||...
   (norm(spin_system.mesh.y-data(:,2),1)>1e-6)
    error('vertex locations are different in the concentrations file.');
end

end

% Consistency enforcement
function grumble(spin_system,file_name)
if ~ischar(file_name)
    error('file_name must be a character string.');
end
if ~isfield(spin_system,'mesh')
    error('mesh information is missing from the spin_system structure.');
end
end

% Feed a captive wolf as much as you like - he would still
% leg it into the forest at the first opportunity.
%
% A Russian saying

