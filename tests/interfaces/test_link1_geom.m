% Test: interfaces/link1_geom | Gaussian Link1 geometry and shielding
% Check the coordinate frame used for a hydrogen molecule across
% Gaussian job boundaries. Syntax:
%
%                   result=test_link1_geom()
%
% Outputs:
%
%    result - exact comparisons of Cartesian coordinates in Angstrom
%             and diagonal shielding tensors in ppm
%
% talos@spindynamics.org

function result=test_link1_geom()

% Start the test record
result=new_test_result('interfaces/link1_geom','Gaussian Link1 geometry and shielding',...
                       'the bond and the shielding tensors must use the same frame');

% Orient the first bond along z and the second along x
rule=" -------------------------------------------";
header=[rule;" Center Atomic Atomic Coordinates (Angstrom)";...
        " Number Number Type X Y Z";rule;" 1 1 0 0 0 0"];
route=[rule;" #p hf/sto-3g";rule];
done=" Normal termination of Gaussian 16";
first=[route;" Standard orientation:";header;" 2 1 0 0 0 0.74";rule;done];
second=[rule;" #p hf/sto-3g nmr nosymm";rule;" Input orientation:";header;" 2 1 0 0.74 0 0";rule];

% Give both protons the larger shielding along x
tensor=[" XX= 30 YX= 0 ZX= 0";" XY= 0 YY= 15 ZY= 0";...
        " XZ= 0 YZ= 0 ZZ= 15";" Eigenvalues: 15 15 30"];
shield=[" SCF GIAO Magnetic shielding tensor (ppm):";...
        " 1 H Isotropic = 20";tensor;" 2 H Isotropic = 20";tensor;done];

% Compare the NoSymm job alone and after a reoriented job
log_file=[tempname '.log'];
writelines([second;shield],log_file);
cleaner=onCleanup(@()delete(log_file));
single_job=gparse(log_file);
writelines([first;second;shield],log_file);
linked=gparse(log_file);
[~,inter]=g2spinach(linked,{'H'},0);
result=test_true(result,'NoSymm bond',isequal(inter.coordinates{2},single_job.std_geom(2,:),[0.74 0 0]),...
                 'the earlier standard orientation must not rotate the bond away from x');
result=test_true(result,'NoSymm shielding',isequal(linked.cst,single_job.cst)&&...
                 isequal(inter.zeeman.matrix{2},-diag([30 15 15])),...
                 'at zero reference the shift is the negative shielding');

% A standard table in the new job takes precedence over its input
writelines([first;route;second(4:end);" Standard orientation:";header;" 2 1 0 0 0.74 0";rule;done],log_file);
linked=gparse(log_file);
result=test_true(result,'standard frame',isequal(linked.std_geom(2,:),[0 0.74 0]),...
                 'the last standard bond points along y');

% A job without a coordinate table leaves the previous frame intact
writelines([first;route;done],log_file);
linked=gparse(log_file);
result=test_true(result,'no new geometry',isequal(linked.std_geom(2,:),[0 0 0.74]),...
                 'the only printed bond points along z');

end

