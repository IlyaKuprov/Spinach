% Test: kernel/nutation_dist | Weak nutation band
% Checks that fast nutation does not mask a slow population. Syntax:
%
%                    result=test_nutation_dist()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_nutation_dist()

% State the support requirement
result=new_test_result('kernel/nutation_dist','Weak nutation band',...
                       'The receiver must not lose a resolved minority band.');

% Same-coil detection weights the 1:9 population ratio by 25:54 kHz
dt=2e-6;
t=(0:127)'*dt;
curve=sin(2*pi*54000*t)+(25/486)*sin(2*pi*25000*t);

% Check that the fit includes both frequencies
[freq,distr]=nutation_dist(curve,dt,0);
result=test_true(result,'support',(freq(1)<=2*pi*25000)&&(freq(end)>=2*pi*54000),...
                 'the grid must contain both nutation frequencies');

% Integrate the density below the midpoint between the two bands
mass=trapz(freq,distr.*(freq<2*pi*39500));
result=test_close(result,'slow population',mass,0.1,0.03,0,...
                  'the 25 kHz band contains ten percent of the spins');

end

