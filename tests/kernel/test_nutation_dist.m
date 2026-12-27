% Test: kernel/nutation_dist | Resolved nutation populations
% Checks that fast nutation does not mask a slow population. Syntax:
%
%                    result=test_nutation_dist()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_nutation_dist()

% State the support and resolution requirements
result=new_test_result('kernel/nutation_dist','Resolved nutation populations',...
                       'both equal populations must be resolved within one Fourier bin.');

% Equal populations give receiver amplitudes proportional to frequency
bin=2*pi/128;
time=0:127;
curve=sin(48*bin*time)+sin(2*bin*time)/24;

% Recover the distribution without regularisation
[freq,distr]=nutation_dist(curve,1,0);

% Identify the two strongest local maxima
indices=find(islocalmax(distr));
[~,order]=maxk(distr(indices),2);
peaks=freq(indices(order));

% Check the grid and both resolved maxima
result=test_true(result,'support',(freq(1)<=2*bin)&&(freq(end)>=48*bin),...
                 'the grid must contain both input frequencies');
result=test_true(result,'slow peak',any(abs(peaks-2*bin)<=bin),...
                 'the slow population is weak only in the receiver');
result=test_true(result,'fast peak',any(abs(peaks-48*bin)<=bin),...
                 'the fast population must remain resolved');

end

