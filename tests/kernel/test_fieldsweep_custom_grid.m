% Test: kernel/fieldsweep_custom_grid | Custom-grid field spectra
% Tests named and explicit initial grids through adaptive fieldsweep and
% compares the field samples with the specified uniform window. Syntax:
%
%                    result=test_fieldsweep_custom_grid()
%
% Outputs:
%
%     result - regression checks for anisotropic spectra, field axes,
%              column orientation vectors, and adaptive subdivision
%
% ilya.kuprov@weizmann.ac.il

function result=test_fieldsweep_custom_grid()

% State the shared adaptive integration contract
result=new_test_result('kernel/fieldsweep_custom_grid',...
                       'Custom-grid adaptive field spectra',...
                       'An explicit initial grid must use the named-grid adaptive algorithm.');

% Build a rhombic electron whose transition fields vary across the sphere
sys.magnet=1; sys.isotopes={'E'};
inter.zeeman.eigs={[2 2.1 2.2]}; inter.zeeman.euler={[0.2 0.4 0.7]};
bas.formalism='zeeman-hilb'; bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
parameters.spins={'E'}; parameters.mw_freq=9.5e9;
parameters.window=[0.28 0.38]; parameters.fwhm=0.02;
parameters.npoints=31; parameters.tm_tol=1e-10;
parameters.rspt_order=Inf; parameters.int_tol=Inf;
grid_name='icos_2ang_12pts';
sph_grid=load(fullfile(spin_system.sys.root_dir,'kernel','grids',grid_name));

% Reject row and mixed orientation layouts at the experiment boundary
labels={'row grid rejection','row beta rejection','row gamma rejection'};
for n=1:3

    % Vary the shapes of the orientation arrays
    parameters.grid=sph_grid;
    if n~=3, parameters.grid.betas=sph_grid.betas.'; end
    if n~=2, parameters.grid.gammas=sph_grid.gammas.'; end
    if n==1
        parameters.grid.alphas=sph_grid.alphas.';
        parameters.grid.weights=sph_grid.weights.';
    end
    grid_check(parameters.grid); rejected=false;
    try
        fieldsweep(spin_system,parameters);
    catch err
        rejected=strcmp(err.message,...
                        'parameters.grid.betas and gammas must be column vectors.');
    end
    result=test_true(result,labels{n},rejected,...
                     'fieldsweep requires column beta and gamma vectors without reshaping them');

end

% Compare identical initial grids without recursive refinement
parameters.grid=grid_name;
[coarse_named,namedpar]=fieldsweep(spin_system,parameters);
parameters.grid=sph_grid;
[coarse_struct,structpar]=fieldsweep(spin_system,parameters);
result=test_close(result,'initial-grid spectrum',coarse_struct,coarse_named,...
                  1e-12,1e-12,'the same vertices enter the same triangular integration');
result=test_close(result,'initial-grid field axis',structpar.b_axis,namedpar.b_axis,...
                  0,0,'the grid representation does not change the field axis');

% Anchor the common axis to the requested window and sample count
field_axis=linspace(parameters.window(1),parameters.window(2),parameters.npoints);
result=test_close(result,'requested field axis',namedpar.b_axis,field_axis,...
                  0,0,'the field samples must run from the first window endpoint to the last');

% Require recursive refinement and compare both grid representations again
parameters.int_tol=1e-5; parameters.grid=grid_name;
[refined_named,namedpar]=fieldsweep(spin_system,parameters);
parameters.grid=sph_grid;
[refined_struct,structpar]=fieldsweep(spin_system,parameters);
result=test_close(result,'adaptive spectrum',refined_struct,refined_named,...
                  1e-12,1e-12,'explicit grids retain adaptive spherical-triangle subdivision');
result=test_close(result,'adaptive field axis',structpar.b_axis,namedpar.b_axis,...
                  0,0,'adaptive subdivision preserves the common field axis');
result=test_true(result,'nonzero anisotropic spectrum',norm(refined_named,2)>0,...
                 'the rhombic electron produces a nonzero field-swept signal');
result=test_true(result,'adaptive subdivision used',...
                 norm(refined_named-coarse_named,2)>sqrt(eps)*norm(refined_named,2),...
                 'tightening the recursion criterion changes the integrated spectrum beyond roundoff');

% Supply the thermal state as a user density for the same Hamiltonian
[Iz,Qz]=hamiltonian(assume(spin_system,'labframe','zeeman'));
beta=spin_system.tols.hbar/(spin_system.tols.kbol*spin_system.rlx.temperature);
unit_trace=@(rho)rho/trace(rho); user=parameters;
user.rho0=@(B,alp,bet,gam)unit_trace(expm(-beta*B*full(Iz+orientation(Qz,[alp bet gam]))));

% The user tolerance is twice the thermal one in a two-level system
user.int_tol=2*parameters.int_tol;
[user_spec,userpar]=fieldsweep(spin_system,user);
result=test_close(result,'user density tolerance',user_spec,refined_struct,...
                  1e-12,1e-9,'the reciprocal dimension of a density is accounted for internally');
result=test_close(result,'returned tolerance',userpar.int_tol,user.int_tol,...
                  0,0,'the returned parameters must be reusable without repeated scaling');

fprintf('FIELDSWEEP_ADAPTIVE_DELTA %.17g NAMED_STRUCT_ERROR %.17g\n',...
        norm(refined_named-coarse_named,2),norm(refined_struct-refined_named,2));

end

