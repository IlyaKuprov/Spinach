% Test: kernel/fluxonium | Two-state fluxonium gap
% Checks the oscillator spacing at zero external flux. Syntax:
%
%                   result=test_fluxonium()
%
% Outputs:
%
%    result - regression test result
%
% In two states the phase eigenvalues are opposite, so the cosine
% shifts both levels equally. Allow for floating-point round-off.
%
% talos@spindynamics.org

function result=test_fluxonium()

% Specify the spectral invariant
result=new_test_result('kernel/fluxonium','Two-state fluxonium gap',...
                       'The highest retained oscillator state must have its full energy.');

% Convert the energy gap from radians per second to Hz
H=fluxonium(1e9,1,1e9,0,2);
gap=diff(sort(eig(H)))/(2*pi);

% Compare with the plasma frequency
result=test_close(result,'Oscillator spacing',gap,sqrt(8)*1e9,0,1e-12,...
                  'The Josephson term is scalar in this basis at zero flux.');

end

