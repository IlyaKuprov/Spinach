% Test: kernel/cce_analysis | CCE decay diagnostics
% Declared-window envelope fitting and invalid-data diagnostics. Syntax:
%
%                    result=test_cce_analysis()
%
% Outputs:
%
%     result - scalar Spinach regression-test result structure
%
% The fitted times must match the requested interval, and each pair of
% confidence bounds must bracket its fitted parameter.
%
% ilya.kuprov@weizmann.ac.il

function result=test_cce_analysis()

% Fit a complex signal through its explicitly selected magnitude envelope
result=new_test_result('kernel/cce_analysis','CCE decay diagnostics',...
                       'Synthetic windows, fit assumptions and invalid/oscillatory refusal.');
t=linspace(0,2,101)';
envelope=0.8*exp(-(t/0.7).^1.6);
r=struct('times',t,'value',envelope.*exp(4i*t),'valid',true(size(t)));
p.analysis=struct('fit',true,'observable',1,'envelope','magnitude',...
                  'model','stretched_exponential','interval',[0.1 1.8],...
                  'weights',ones(size(t)),'confidence','linearized','confidence_level',0.95);
a=cce_analyse(r,p);
result=test_true(result,'C7 contract check',strcmp(a.status,'fitted'),'Declared envelope fits successfully.');
result=test_close(result,'C7 numerical check',[a.fit.amplitude a.fit.time_constant a.fit.beta],[0.8 0.7 1.6],...
                  1e-7,1e-7,'Synthetic stretched exponential parameters.');
result=test_true(result,'C7 contract check',isequal(a.value,r.value)&&isequal(a.valid,r.valid),'Raw curve and masks retained.');
result=test_true(result,'C7 contract check',isequal(size(a.fit.confidence_interval),[3 2]),'Declared confidence procedure recorded.');

% Check the time window independently of the synthetic curve
window=(t>=p.analysis.interval(1))&(t<=p.analysis.interval(2));
result=test_true(result,'declared fitting window',isequal(a.fit.times,t(window)),...
                 'only requested samples contribute to the fit');

% Check that the reported bounds bracket each estimated parameter
estimates=[a.fit.amplitude;a.fit.time_constant;a.fit.beta];
bounds=a.fit.confidence_interval;
result=test_true(result,'ordered confidence bounds',...
                 all(bounds(:,1)<=estimates)&all(estimates<=bounds(:,2)),...
                 'lower and upper confidence limits bracket the fitted values');

% Halve the observation errors without changing the decay curve
data=struct('times',(0:3)','value',[1;0.62;0.36;0.23],'valid',true(4,1));
opts.analysis=struct('fit',true,'observable',1,'envelope','real',...
                     'model','exponential','interval',[0 3],...
                     'weights',100*ones(4,1),'confidence','linearized','confidence_level',0.95);
first=cce_analyse(data,opts);
opts.analysis.weights=4*opts.analysis.weights;
second=cce_analyse(data,opts);
result=test_close(result,'common weight scale',...
                  [first.fit.amplitude first.fit.time_constant],...
                  [second.fit.amplitude second.fit.time_constant],0,0,...
                  'A common factor in the weights preserves the optimum.');

% Compare widths in the logarithmic coordinates of the fit
width=diff(log(first.fit.confidence_interval),1,2);
narrow=diff(log(second.fit.confidence_interval),1,2);
result=test_true(result,'absolute inverse variances',...
                 all(width>0)&&all(abs(2*narrow-width)<=sqrt(eps)*width),...
                 'Halving the observation errors halves both log widths.');

% Confirm fit-off default and refusal to hide an invalid sample
idle=cce_analyse(r,struct());
result=test_true(result,'C7 contract check',strcmp(idle.status,'not_requested'),'Fitting is opt-in.');
r.valid(20)=false;
invalid=cce_analyse(r,p);
result=test_true(result,'C7 contract check',strcmp(invalid.status,'invalid_window')&&~isempty(invalid.warnings),...
                 'Invalid samples are not silently removed from the fitting window.');

% Refuse an oscillatory real curve rather than inventing a relaxation time
r.valid(:)=true;
r.value=exp(-t).*(1+0.3*cos(20*t));
p.analysis.envelope='real';
oscillatory=cce_analyse(r,p);
result=test_true(result,'C7 contract check',strcmp(oscillatory.status,'not_decay')&&~isempty(oscillatory.warnings),...
                 'Oscillatory windows require an explicit valid envelope.');

% Native algorithm fields are unrelated to explicit post-processing
native=p;
native.analysis.envelope='magnitude';
native.cce=struct('order',1,'approximation','generalized');
native.observed=1;
native.times=t;
native.analysis.weights=ones(size(t));
native_data=struct('times',t,'value',envelope.*exp(4i*t),'valid',true(size(t)));
actual=cce_analyse(native_data,native);
result=test_close(result,'Native parameters preserve fitted values',...
                  [actual.fit.amplitude actual.fit.time_constant actual.fit.beta],...
                  [a.fit.amplitude a.fit.time_constant a.fit.beta],0,0,...
                  'Algorithm policy does not alter standalone decay analysis.');

% Reject misspelled analysis options without a driver-level validator
invalid=p;
invalid.analysis.weigths=ones(size(r.times));
rejected=false;
try
    cce_analyse(r,invalid);
catch exception
    rejected=strcmp(exception.identifier,'cce_analyse:analysis');
end
result=test_true(result,'Local analysis contract rejects unknown fields',rejected,...
                 'Standalone analysis retains strict fitting validation.');

% Report the fitted parameters and weighted residual
fprintf('Fit A %.10g T %.10g beta %.10g; weighted RMS %.3g\n',...
        a.fit.amplitude,a.fit.time_constant,a.fit.beta,a.fit.weighted_rms);

end

