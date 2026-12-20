% Test: kernel/kpcs_grid | PCS field on a rectangular grid
% Checks the response to a mixed spatial mode at unit grid spacing.
% Syntax:
%
%                   result=test_kpcs_grid()
%
% Outputs:
%
%    result - regression test result with explanatory messages

function result=test_kpcs_grid()

% Identify the test
result=new_test_result('kernel/kpcs_grid','PCS field on a rectangular grid',...
                       'both solvers must use the spacing of the density samples.');

% A non-negative density with one mixed mode and a constant background
[x,~,z]=ndgrid(0:4,0:4,0:8);
rho=1+cos(2*pi*(x/5+z/9));
chi=diag([1 0 -1]);
ranges=[0 4 0 4 0 8];

% Fourier second derivatives scale with squared spatial frequencies
pcs=kpcs(rho,chi,ranges,[0 0 0],'fft');
result=test_close(result,'Fourier PCS',pcs/1e6,-28/159,1e-12,1e-12,...
                  'the wave numbers are in the ratio 9:5');

% Three-point second derivatives have squared sine symbols
a=sin(pi/5)^2;
b=sin(pi/9)^2;
pcs=kpcs(rho,chi,ranges,[0 0 0],'fdiff');
result=test_close(result,'finite-difference PCS',pcs/1e6,-(a-b)/(3*(a+b)),1e-10,1e-10,...
                  'both axes have unit spacing');

end

