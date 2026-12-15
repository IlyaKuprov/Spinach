% Test: kernel/diff_btensor | Diffusion encoding tensor of gradient waveforms
% Checks a refocused rectangular gradient pair, mixed-axis ramps, and the
% final dephasing of a nucleus with a negative magnetogyric ratio. Syntax:
%
%                         result=test_diff_btensor()
%
% Outputs:
%
%     result - regression checks against analytic integrals, including
%              mixed-axis terms, and rejection of an invalid interval
%
% talos@spindynamics.org
%
% Regression test, not a public library function. #NWIKI

function result=test_diff_btensor()

% State the physical reference for the tests
result=new_test_result('kernel/diff_btensor','Diffusion encoding tensor',...
                       'Gradient histories must reproduce their analytic dephasing integrals.');

% Supply the effective signs of an oblique Stejskal-Tanner pair
amp=0.032;
delta=0.008;
spacing=0.035;
grad=amp*[2 -1 2]/3;
lobes=[grad;zeros(1,3);-grad];
[b_tensor,q_end]=diff_btensor('1H',[delta;spacing-delta;delta],lobes,lobes);

% Check the complete encoding tensor and echo closure
ref=(spin('1H')*delta)^2*(spacing-delta/3)*(grad.'*grad);
result=test_close(result,'oblique spin echo',b_tensor,ref,0,32*eps,...
                  'rectangular lobes give the Stejskal-Tanner tensor');
result=test_close(result,'echo closure',q_end,zeros(3,1),0,0,...
                  'equal and opposite lobe areas balance exactly');

% Split a linear ramp with constant X, rising Y, and falling Z gradients
duration=0.014;
frac=0.25;
first=amp*[1 0 1];
last=amp*[1 1 0];
middle=first+frac*(last-first);
[b_tensor,q_end]=diff_btensor('15N',duration*[frac;1-frac],[first;middle],[middle;last]);

% Integrate the products of u, u^2/2, and u-u^2/2 from zero to one
scale=spin('15N')*amp*duration;
ref=duration*scale^2*[1/3  1/8  5/24;...
                      1/8  1/20 3/40;...
                      5/24 3/40 2/15];
result=test_close(result,'coupled gradient axes',b_tensor,ref,0,32*eps,...
                  'linear ramps have a quartic tensor integrand');
result=test_close(result,'signed residual dephasing',q_end,scale*[1;1/2;1/2],0,32*eps,...
                  'each component retains its signed gradient area');

% Require a diagnostic for a non-positive interval
try

    % Supply a zero interval between valid gradient endpoints
    diff_btensor('1H',0,first,last);
    rejected=false;

catch err

    % Verify the rejection is for the interval length
    rejected=contains(err.message,'durations must');

end
result=test_true(result,'invalid duration',rejected,'zero duration is not a valid interval');

end

