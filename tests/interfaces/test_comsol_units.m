% Test: interfaces/comsol_units | COMSOL coordinate units
% Checks the geometry and velocity of a single active Voronoi
% cell imported from a millimetre mesh. Syntax:
%
%                  result=test_comsol_units()
%
% Outputs:
%
%    result - regression checks for SI coordinates and fields
%
% talos@spindynamics.org

function result=test_comsol_units()

% Prepare a central vertex and four neighbours one millimetre away
result=new_test_result('interfaces/comsol_units','COMSOL coordinate units',...
                       'crop and tessellate in metres without rescaling velocities');
comsol.mesh_file=tempname();
comsol.velo_file=tempname();
comsol.crop={[-0.002 0.002],[-0.002 0.002]};
comsol.inactivate=2:5;
points=["0 0";"1 0";"0 1";"-1 0";"0 -1"];

% Surround the active vertex by four triangles
writelines(["5 # number of mesh points";"# Mesh point coordinates";points;...
            "edg # type name";"0 # number of elements";"# Elements";...
            "tri # type name";"4 # number of elements";"# Elements";...
            "0 1 2";"0 2 3";"0 3 4";"0 4 1";...
            "quad # type name";"0 # number of elements";"# Elements"],comsol.mesh_file);
mesh_cleanup=onCleanup(@()delete(comsol.mesh_file));

% Keep the velocity in metres per second
writelines(["% Nodes: 5";"% Expressions: 3";"% Description: flow";...
            "% Length unit: mm";"% x y meshelement u (m/s) v (m/s)";...
            points+" 1 2 -3"],comsol.velo_file);
velo_cleanup=onCleanup(@()delete(comsol.velo_file));
mesh=comsol_import(comsol);

% The four bisectors enclose a square of side one millimetre
result=test_true(result,'geometry',numel(mesh.x)==5&&mesh.x(2)==0.001&&mesh.y(5)==-0.001,...
                 'the crop bounds and returned coordinates are in metres');
result=test_close(result,'area',mesh.vor.weights,1e-6,1e-18,0,...
                  'Voronoi areas are in square metres');
result=test_true(result,'velocity',mesh.u(1)==2&&mesh.v(1)==-3,...
                 'the coordinate unit must not change the velocity field');

end

