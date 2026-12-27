% Test: interfaces/comsol_fields | COMSOL field labels
% Checks concentration and velocity imports at a single vertex with
% and without an auxiliary mesh element number. Syntax:
%
%                  result=test_comsol_fields()
%
% Outputs:
%
%    result - regression checks against the labelled samples
%
% talos@spindynamics.org

function result=test_comsol_fields()

% Set up a single vertex and a temporary export
result=new_test_result('interfaces/comsol_fields','COMSOL field labels',...
                       'field identity follows the header, not the column number.');
spin_system.sys.output='hush';
spin_system.mesh.x=0; spin_system.mesh.y=0;
file_name=tempname();
cleanup=onCleanup(@()delete(file_name));

% Compare plain and annotated exports of the same physical fields
header=["% Nodes: 1";"% Expressions: 3";"% Description:";"% Length unit: m"];
for k=1:2

    % Keep both species in export order
    labels=["% x y cA cB" "% x y meshelement cA cB"];
    samples=["0 0 2 7" "0 0 99 2 7"];
    writelines([header;labels(k);samples(k)],file_name);
    state=comsol_conc(spin_system,file_name);
    result=test_true(result,'species',isequal(state.mesh.c,[2 7]),...
                     'the mesh element number is not a concentration');

    % Distinguish the pressure from the in-plane velocities
    labels=["% x y u v p" "% x y meshelement @ q=4 v (m/s) @ q=4 u (m/s) @ q=4"];
    samples=["0 0 2 3 101" "0 0 99 3 2"];
    writelines([header;labels(k);samples(k)],file_name);
    mesh=comsol_velo(spin_system.mesh,file_name);
    result=test_true(result,'velocity',isequal([mesh.u mesh.v],[2 3]),...
                     'u and v are identified independently of column order');

end

% Refuse an ambiguous component even if the row width looks right
writelines([header;"% x y u u p";"0 0 2 3 101"],file_name);
rejected=false;
try
    comsol_velo(spin_system.mesh,file_name);
catch exception
    rejected=contains(exception.message,'duplicate field');
end
result=test_true(result,'ambiguous header',rejected,...
                 'two horizontal components cannot define a velocity vector');

end

