% Test: etc/r2csa2tauc | Mixed-precision transverse CSA inversion
% Tests the rank-two CSA inverse at unit reduced frequency. Syntax:
%
%                    result=test_r2csa2tauc()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_r2csa2tauc()

% Start a result record
result=new_test_result('etc/r2csa2tauc','Mixed-precision transverse CSA inversion',...
                       'the cubic must retain the physical correlation time');

% At omega*tau=1 the rank-two spectral factor is 4+3/2
omega=10*spin('1H');
del_sq=1e-10;
R2=5.5*del_sq*omega/45;

% Invert with a single-precision field
tauc=r2csa2tauc(R2,del_sq,single(10),'1H');
result=test_true(result,'finite roots',all(isfinite(tauc)),...
                 'all three algebraic solutions must be finite at 10 T');
result=test_close(result,'physical root',min(abs(omega*tauc-1)),0,1e-10,0,...
                  'one solution must recover unit reduced frequency');

end

