% Test: kernel/ddf_galerkin | Bounded Galerkin comparisons
% BlochDDFGalerkin midpoint-field comparisons.
% Reference: Bouchard, J. Chem. Phys. 164, 144121 (2026). Syntax:
%
%                     result=test_ddf_galerkin()
%
% Outputs:
%
%    result - regression checks against direct fields

function result=test_ddf_galerkin()

% Sample a trilinear magnetisation at the upstream centre quadrature points
result=new_test_result('kernel/ddf_galerkin','Bounded Galerkin comparisons',...
                       'Softened midpoint fields at a corner.');
spacing=[0.3 0.4 0.2];
npts=[3 2 4];
[x,y,z]=ndgrid(((1:3)-0.5)*spacing(1),((1:2)-0.5)*spacing(2),((1:4)-0.5)*spacing(3));
magn=[x(:)+y(:).*z(:) z(:)-x(:).*y(:) 1+x(:).*z(:)];

% Compare the corner vector with the upstream all-pairs evaluation
radii=[0.13 0.31];
terms={'omit','regularised'};
oracle=[ 0.2155816309073895   0.8175897386134489 -3.410611583222289;...
        -0.7129572857972075   0.4352501846762616  7.677235480956138;...
         0.03177422107908884  0.3620022140468250 -0.9763982913433374;...
        -0.03670283575015490  0.3338057788818423 -0.1587016715588386];
for n=1:2

    % Compare both prescriptions for the self field
    for k=1:2
        symbol=ddf_regularised(npts,spacing,radii(n),terms{k});
        field=ddf_cartesian(magn,npts,symbol)*(-4*pi/1.25663706127e-6);
        result=test_close(result,'bounded corner field',field(1,:),oracle(2*n-2+k,:),...
                          1e-12,0,'all three secular components match at the wall');
    end

end

end

