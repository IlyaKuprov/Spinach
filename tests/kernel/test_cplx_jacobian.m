% Test: kernel/complex_jacobian | Complex finite differences
% Checks derivatives of complex observables along a real axis. Syntax:
%
%                   result=test_cplx_jacobian()
%
% Outputs:
%
%    result - regression result with explanatory messages
%
% A seventh power leaves a nonzero sixth-order residual after
% extrapolation, even though its derivative vanishes at zero.

function result=test_cplx_jacobian()

% Initialise the result
result=new_test_result('kernel/complex_jacobian','Complex finite differences',...
                       'Check the phase and error of a complex derivative.');

% Differentiate a 10 ms FID sample with respect to offset in Hz
[jac,err]=jacobianest(@(f)exp(-1i*2*pi*0.01*f),0);
result=test_close(result,'offset derivative',jac,-1i*2*pi*0.01,1e-12,0,...
                  'the FID phase must decrease with offset');
result=test_true(result,'FID error',isreal(err)&&(err>=0),...
                 'the error estimate must be real and non-negative');

% Rotate a nonzero residual by a quarter turn
[~,err]=jacobianest(@(x)[x^7;1i*x^7],0);
result=test_true(result,'seventh-power errors',isreal(err)&&all(err>0)&&...
                 (abs(err(1)-err(2))<=sqrt(eps)*err(1)),...
                 'a quarter turn must preserve the error estimate');

end

