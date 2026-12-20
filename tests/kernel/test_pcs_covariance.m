% Test: kernel/pcs_covariance | Traceless PCS tensor uncertainty
% Checks the diagonal uncertainties of both PCS fits. Syntax:
%
%                  result=test_pcs_covariance()
%
% Outputs:
%
%    result - regression result with explanatory messages
%
% At the twelve face diagonals the two diagonal Jacobian columns
% have Gram matrix [2 1; 1 2] times the squared PCS scale. Parity
% decouples them from the centre and off-diagonal components.
% A common offset is orthogonal to every column and gives a
% residual variance of 12/4 times the squared offset.

function result=test_pcs_covariance()

% Initialise the result
result=new_test_result('kernel/pcs_covariance','Traceless PCS tensor uncertainty',...
                       'Check covariance propagation through the trace constraint.');

% Place the known solution at the initial guess of both fits
sites=[1 1 0; 1 -1 0; 1 0 1; 1 0 -1; 0 1 1; 0 1 -1];
nxyz=10*[sites;-sites];
mxyz=[0 0 0];
offset=0.01;
pcs=ppcs(nxyz,mxyz,0.1*ones(1,5))+offset;

% Fit the point and monopole models
[~,~,~,~,point_sd]=ippcs(nxyz,mxyz,pcs);
[~,~,~,~,~,multi_sd]=ilpcs(nxyz,pcs,0,mxyz);

% Allow for numerical differentiation of the residuals
scale=1e6/(4*pi*norm(nxyz(1,:))^3);
expected=sqrt(2)*offset/scale;
result=test_close(result,'diagonal standard deviations',...
                  [diag(point_sd) diag(multi_sd)]/expected,ones(3,2),0,sqrt(eps),...
                  'cubic symmetry gives equal variances on all three axes');

end

