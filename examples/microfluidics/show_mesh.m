% Import, Voronoi tessellation, and plotting of the 
% hydrodynamic mesh and velocity field from COMSOL. 
%
% a.acharya@soton.ac.uk
% sylwia.ostrowska@kit.edu
% marcel.utz@kit.edu
% ilya.kuprov@weizmann.ac.il

function show_mesh()

% Import hydrodynamics information
comsol.mesh_file='chip_mesh.txt';
comsol.velo_file='chip_velo.txt';
comsol.crop={[0.2868 0.2875],[0.5760 0.5790]};
comsol.inactivate=[9 10 19 30 20 25 14 13   ...
                   3372 3373 3380 3381 3382 ...
                   3386 3169 3185 3201 3054 ...
                   3077 3055 3053 3078 3186 ...
                   3168 875 899 897 877 876 ...
                   860 858 885 859 883];
mesh=comsol_import(comsol);

% No spin system here
spin_system=bootstrap();
spin_system.mesh=mesh;

% Draw the mesh
kfigure(); mesh_plot(spin_system,2,0); 
xlim([0.28688  0.28742]); ylim([0.57807  0.57850]);
klegend({'triangles','rectangles',...
         'tessellation','velocities'},'Location','Best');

end

