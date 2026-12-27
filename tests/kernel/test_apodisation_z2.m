% Test: kernel/apodisation_z2 | Zero Z2 shim strength
% Checks the unity limit of the Z2 shim window. Syntax:
%
%                    result=test_apodisation_z2()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_apodisation_z2()

% State the expected zero-shim behaviour
result=new_test_result('kernel/apodisation_z2','Zero Z2 shim strength',...
                       'a zero Z2 shim must leave only the optional first-point halving.');

% Use a complex FID with distinct samples
spin_system.sys.output='hush';
fid=[2;3+1i;4-1i];

% Check the unity window in isolation
observed=apodisation(spin_system,fid,{{'bad-z2',0}},false);
result=test_close(result,'unity window',observed,fid,0,0,...
                  'zero shim strength produces no dephasing');

% Check the independent Fourier convention
observed=apodisation(spin_system,fid,{{'bad-z2',0}});
result=test_close(result,'first-point half',observed,[1;fid(2:end)],0,0,...
                  'only the first point is halved by default');

end

