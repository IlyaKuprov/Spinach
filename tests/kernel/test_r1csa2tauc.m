% Test: kernel/r1csa2tauc | High-field CSA correlation times
% Checks both branches of the rank-two CSA inversion. Syntax:
%
%                    result=test_r1csa2tauc()
%
% Outputs:
%
%    result - regression checks and diagnostic messages
%
% talos@spindynamics.org

function result=test_r1csa2tauc()

% Identify the inverse problem
result=new_test_result('kernel/r1csa2tauc','High-field CSA correlation times',...
                       'Both correlation times reproduce the same longitudinal rate.');

% At four fifths of the peak rate, omega*tauc equals one half or two
omega=20*spin('1H');
rate=(4/5)*1e-10*omega/15;
tauc=r1csa2tauc(rate,1e-10,single(20),'1H');
result=test_close(result,'scaled times',omega*double(tauc),[0.5 2],0,1e-5,...
                  'both branches are resolved with a single-precision field');

end

