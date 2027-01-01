% Test: kernel/powder_select | Static powder grid selection
% Tests trial grid selection against an analytic orientational average
% and a directly acquired anisotropic FID. Syntax:
%
%                    result=test_powder_select()
%
% Outputs:
%
%     result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_powder_select()

% State the selection rule
result=new_test_result('kernel/powder_select','Static powder grid selection',...
                       'The first grid meeting the reference signal tolerance must be returned.');

% Prepare an anisotropic proton
sys.magnet=14.1;
sys.isotopes={'1H'};
inter.zeeman.eigs={[-2 -2 4]};
inter.zeeman.euler={[0 0 0]};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
bas.projections={+1};
spin_system=test_spin_system(sys,inter,bas);

% The spherical mean of the cube of the second Legendre polynomial is 2/35
parameters.spins={'1H'};
parameters.serial=true;
parameters.grid='leb_2ang_rank_11';
pole=struct('alphas',0,'betas',0,'gammas',0,'weights',1);
equator=pole;
equator.betas=pi/2;
parameters.trial_grids={pole,equator,'leb_2ang_rank_17'};
parameters.grid_tol=[0 0.1];

% A peak of two makes the absolute limit 0.2, admitting only the second trial so far
[grid,deviations]=powder_select(spin_system,@angular_signal,parameters,'nmr');
result=test_true(result,'first match',isequal(grid,equator),...
                 'the equatorial signal is within 0.2 of the reference');
result=test_close(result,'complex deviations',deviations,[1-2/35 1/8+2/35],...
                  1e-13,0,'only the attempted grids contribute deviations');

% No trial should pass when the absolute allowance is too small
parameters.trial_grids={pole,equator};
parameters.grid_tol=[0.1 0];
[grid,deviations]=powder_select(spin_system,@angular_signal,parameters,'nmr');
result=test_true(result,'no match',isempty(grid)&&numel(deviations)==2,...
                 'the reference is not silently substituted for a failed trial');

% Compare a real acquisition with a direct call on each grid
parameters.rho0=state(spin_system,'L+','1H');
parameters.coil=coil_state(spin_system,'L+','1H');
parameters.sweep=2000;
parameters.npoints=4;
reference=powder(spin_system,@acquire,parameters,'nmr');
parameters.grid='single_crystal';
crystal=powder(spin_system,@acquire,parameters,'nmr');
parameters.grid='leb_2ang_rank_11';
parameters.trial_grids={'single_crystal',parameters.grid};
parameters.grid_tol=[0 0];
[grid,deviations]=powder_select(spin_system,@acquire,parameters,'nmr');
result=test_true(result,'named grid',isequal(grid,parameters.grid),...
                 'an identical reference signal passes at zero tolerance');
result=test_close(result,'FID deviations',deviations,[norm(crystal-reference,inf) 0],...
                  1e-13,0,'the full complex FID determines the maximum deviation');

% Reject requests for unaveraged orientation arrays
parameters.sum_up=false;
try

    % Individual crystallites cannot be compared across grids
    powder_select(spin_system,@acquire,parameters,'nmr');
    error('unaveraged acquisition was accepted.');

catch err

    % Require the specific input diagnostic
    result=test_true(result,'averaging required',strcmp(err.identifier,'Spinach:powder_select:sum'),...
                     'selection requires one averaged signal per grid');

end

end

% Put the orientation dependence entirely in the imaginary channel
function signal=angular_signal(~,parameters,~,~,~)

% Supply a fixed peak and a rank-six test function
beta=parameters.current_angles(2);
signal=[2 1i*((3*cos(beta)^2-1)/2)^3];

end

