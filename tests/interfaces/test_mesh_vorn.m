% Test: interfaces/mesh_vorn | COMSOL Voronoi weights
% Checks active cell areas and rejection of duplicate inactive
% vertices. Syntax:
%
%                    result=test_mesh_vorn()
%
% Outputs:
%
%    result - regression test outcomes and diagnostics
%
% talos@spindynamics.org

function result=test_mesh_vorn()

% Describe the mesh indexing contract
result=new_test_result('interfaces/mesh_vorn','COMSOL Voronoi weights',...
                       'active vertices retain their own Voronoi cells.');

% Select two interior cells of widths two and three and height two
[x,y]=ndgrid([0 2 4 8],[0 2 4]);
mesh.x=x(:);
mesh.y=y(:);
mesh.idx.active=[6 7];
cells=mesh_vorn(mesh);
result=test_true(result,'active areas',isequal(cells.vor.weights,[4;6]),...
                 'incorrect Voronoi weights or ordering.');

% Repeat the inactive origin before the first interior site
mesh.x=mesh.x([1 1:end]);
mesh.y=mesh.y([1 1:end]);
mesh.idx.active=7;
caught=false;
try
    mesh_vorn(mesh);
catch err
    caught=contains(err.message,'duplicate vertex coordinates');
end
result=test_true(result,'inactive duplicate',caught,...
                 'duplicate coordinates must be rejected.');

end

