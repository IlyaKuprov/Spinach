% Test: kernel/dynamic_remaining_parallel_suite | Remaining parallel and stochastic utilities
% Tests remaining parallel, stochastic, and diagnostic utilities. Syntax:
%
%                    result=test_dynamic_remaining_parallel_suite()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test checks distributed-array reconstruction, zero stochastic
% Redfield integration, and Fokker-Planck overwinding diagnostics against the centred DC spectrum of a uniform field.
%
% ilya.kuprov@weizmann.ac.il

function result=test_dynamic_remaining_parallel_suite()

% Keep test graphics invisible and preserve the caller's figures
cleaner=test_graphics(); %#ok<NASGU>

% Announce the test target
fprintf('TESTING: Remaining parallel and stochastic utilities\n');

% State the utility target of the test
result=new_test_result('kernel/dynamic_remaining_parallel_suite',...
                       'Remaining parallel and stochastic utilities',...
                       'Parallel and stochastic helper utilities must preserve compact reference cases.');

% Keep compact parallel smoke paths to one local worker on this host
local_ensure_pool();

% Check dimension-specific distributed array construction when the toolbox is present
if (exist('distributed','class')==8)&&(exist('codistributor1d','class')==8)
    dense_array=reshape(1:12,[3 4]);
    distributed_array=distrib_dim(dense_array,2);
    result=test_close(result,'distrib_dim reconstruction',gather(distributed_array),dense_array,...
                      1e-14,1e-14,...
                      'gathering a codistributed array must reproduce the original dense array');
else
    result=test_true(result,'distrib_dim toolbox unavailable',true,...
                     'distributed-array coverage is blocked because the Parallel Computing Toolbox is unavailable');
end

% Check numerical Redfield integration gives zero relaxation for zero stochastic Hamiltonians
spin_system=liouvillian_system(1);
H0=sparse(1,1,1e-3,1,1);
H1=repmat({sparse(1,1)},2001,1);
[R,dR]=ngce(spin_system,H0,H1,1,10,0);
result=test_close(result,'ngce zero stochastic Hamiltonian',R,sparse(1,1),1e-14,1e-14,...
                  'a zero stochastic Hamiltonian trajectory must integrate to a zero relaxation superoperator');
result=test_close(result,'ngce zero stochastic uncertainty',dR,sparse(1,1),1e-14,1e-14,...
                  'a zero stochastic Hamiltonian trajectory must have zero relaxation uncertainty');

% Tilt the dephasing axis so the commutator square has imaginary couplings
spin_system=liouvillian_system(4);
spin_system.bas.formalism='zeeman-liouv';
spin_system.comp.mults=2;
spin_system.tols.liouv_zero=eps;
spin_system.tols.prop_chop=eps;
A=[0 1-1i;1+1i 0]/(2*sqrt(2));
C=hilb2liouv(A,'comm');

% Pair opposite stripes at two amplitudes to give a known non-zero variance
decay=exp(-(0:49)'/10);
amps=1e-3*repmat([1 -1 2 -2],1,11);
H1=arrayfun(@(b)b*C,decay*amps,'UniformOutput',false);
[R,dR]=ngce(spin_system,0.01*C,H1,1,10,0);

% Commuting noise gives a double commutator scaled by each stripe integral
rates=trapz(decay)*amps.^2;
result=test_close(result,'ngce tilted axis',R,-mean(rates)*C^2,1e-10,1e-14,...
                  'dephasing must conserve magnetisation along the tilted noise axis');
result=test_close(result,'ngce tilted uncertainty',dR,...
                  std(rates)*abs(C^2)/sqrt(numel(rates)),1e-10,1e-14,...
                  'the standard error must include imaginary couplings');

% Check overwinding diagnostics complete and draw a spectrum for a safe one-dimensional grid
figures_before=numel(findall(0,'Type','figure'));
rho=ones(10,1);
overwound(rho,[10 1 1],1);
figures_after=numel(findall(0,'Type','figure'));
result=test_true(result,'overwound one-dimensional diagnostic',figures_after>=figures_before+1,...
                 'a resolved one-dimensional Fokker-Planck state should produce one diagnostic spectrum');

% A uniform spatial state puts all Fourier weight into the centred DC bin
lines=findobj(gcf,'Type','line');
[result,line_ok]=test_true(result,'overwound spectrum line',isscalar(lines),...
                           'the one-dimensional diagnostic should contain one spectrum');
if line_ok
    result=test_close(result,'overwound centred DC spectrum',lines.YData(:),...
                      [zeros(5,1);10;zeros(4,1)],1e-14,1e-14,...
                      'the uniform ten-point state has only the central Fourier component');
end

end

% Construct a Liouville-space fixture of the requested dimension
function spin_system=liouvillian_system(dim)

% Create a quiet spherical-tensor Liouville descriptor
spin_system.sys.output='hush';
spin_system.sys.enable={};
spin_system.sys.disable={};
spin_system.bas.formalism='sphten-liouv';
spin_system.bas.basis={zeros(dim,1)};
spin_system.bas.offsets=[0;dim]; spin_system.bas.nsubst=1;
spin_system.bas.nstates=dim; spin_system.chem.parts={1};
spin_system.chem.concs=1;
spin_system.tols.liouv_zero=1e-12;
spin_system.tols.prop_chop=1e-12;
spin_system.tols.dense_matrix=0.5;
spin_system.tols.small_matrix=10;

end

% Provide workers for the parallel calculations
function local_ensure_pool()

% Start a one-worker process pool for compact parallel utilities
current_pool=gcp('nocreate');
if isempty(current_pool)
    parpool('Processes',1);
end

end

