% Test: kernel/complex_jacobian | Complex finite differences
% Checks derivatives of complex observables along a real axis. Syntax:
%
%                   result=test_complex_jacobian()
%
% Outputs:
%
%    result - regression result with explanatory messages
%
% A seventh power leaves a nonzero sixth-order residual after
% extrapolation, even though its derivative vanishes at zero.

function result=test_complex_jacobian()

% Initialise the result
result=new_test_result('kernel/complex_jacobian','Complex finite differences',...
                       'Check derivative phase and component error estimates.');

% Differentiate at a point where the function value is real
[jac,err]=jacobianest(@(x)[x;1i*x;x^7;1i*x^7;(1+1i)*x^7],0);
result=test_close(result,'linear derivatives',jac(1:2),[1;1i],1e-12,0,...
                  'differentiation must preserve the imaginary sign');
result=test_true(result,'seventh-power errors',...
                 isreal(err)&&(err(3)>0)&&(err(4)==err(3)),...
                 'a quarter turn must preserve the positive error estimate');

% Check two equal nonzero component errors
result=test_true(result,'combined error',err(5)==hypot(err(3),err(4)),...
                 'the component errors must combine in quadrature');

% Compare a complex signal with separate quadrature estimates
signal=jacobianest(@(x)exp(1i*x),1);
in_phase=jacobianest(@cos,1);
quadrature=jacobianest(@sin,1);
result=test_close(result,'complex derivative',signal,in_phase+1i*quadrature,...
                  1e-12,0,'the quadratures must differentiate independently');

end

