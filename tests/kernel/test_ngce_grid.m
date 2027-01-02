% Test: kernel/ngce_grid | Numerical Redfield grid refinement
% Checks the mean and uncertainty of triangular correlation integrals
% on two grids with the same rate clean-up tolerance. Syntax:
%
%                    result=test_ngce_grid()
%
% Outputs:
%
%     result - regression checks for the full relaxation matrices
%
% Opposite signs cancel the trajectory mean. The Lz commutator commutes
% with its propagator, so each stripe contributes minus the triangle
% area times the squared amplitude on both transverse orders.

function result=test_ngce_grid()

% Specify the analytic reference
result=new_test_result('kernel/ngce_grid','Numerical Redfield grid refinement',...
                       'Time step refinement must preserve integrated transverse rates.');

% Build the one-spin commutator
sys.magnet=1; sys.isotopes={'1H'};
inter.zeeman.scalar={0};
bas.formalism='sphten-liouv'; bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
Z=operator(spin_system,'Lz','all');

% Use 42 stripes with squared amplitudes of mean 1/2 and variance 1/8
amplitudes=repmat([1 -1 0.5 -0.5 0.5 -0.5],1,7);
tau=2^-10; spin_system.tols.liouv_zero=tau/62;
for m=[16 256]

    % Sample each triangle up to five correlation times
    profile=max(1-(0:5*m-1)/(2*m),0);
    H1=arrayfun(@(x)x*Z,kron(amplitudes,profile),'UniformOutput',false);
    [R,dR]=ngce(spin_system,Z,H1,tau/m,tau,0);

    % Check the mean and its standard error against exact trapezium integrals
    result=test_close(result,sprintf('mean at %d steps',m),R,-tau*Z^2/2,...
                      spin_system.tols.liouv_zero,0,'the mean rate is half the unit triangle area');
    result=test_close(result,sprintf('error at %d steps',m),dR,tau*Z^2/sqrt(8*41),...
                      sqrt(eps)*tau,0,'stripe statistics use unrounded integrals');

end

end

