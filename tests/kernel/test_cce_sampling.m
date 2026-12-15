% Test: kernel/cce_sampling | CCE sampling
% Exhaustive product-state sampling and clock-transition regression tests.
% Compare both averaging orders to explicit products of two singleton traces.
% Syntax:
%
%                    result=test_cce_sampling()
%
% Outputs:
%
%     result - regression result with recorded checks and failures
%
% ilya.kuprov@weizmann.ac.il

function result=test_cce_sampling()

% Build an observed avoided crossing with two longitudinal bath fields
result=new_test_result('kernel/cce_sampling','CCE product-state sampling',...
                       'Compare weighted samples, exact mixtures and clock-transition exterior fields.');
sys.isotopes={'1H','1H','1H'};
sys.magnet=0;
sys.disable={'hygiene'};
sys.parallel={'processes',1};
sys.tols.cce_atol=1e-9;
sys.tols.cce_rtol=1e-9;
sys.tols.cce_mem=2^26;
sys.output='hush';
inter.coupling.matrix=cell(3);
inter.coupling.matrix{1,2}=diag([0 0 3])/(2*pi);
inter.coupling.matrix{1,3}=diag([0 0 4])/(2*pi);
spin_system=create(sys,inter);
spin_system.inter.zeeman.matrix{1}=[0 0 5;0 0 0;5 0 0];
p.observed=1;
p.cce.bath_spins=[2 3];
p.cce.expansion='standard';
p.output='density';
p.times=[0 0.2 0.4];
p.cce.order=2;
p.rho0=diag([1 0]);
p.orientation=[0 0 0];
p.cce.interaction_cutoff=Inf;
p.cce.meanfield='none';
p.bath_samples=1;
p.bath_seed=17;
p.bath_probs={[0.7 0.3],[0.2 0.8]};
[~,diagnostics]=clexpn(spin_system,@free_evolution,p,'labframe');
p=diagnostics.parameters;
model_p=cce_options(spin_system,p,@cce_compile,'labframe');
model=cce_compile(spin_system,model_p,'labframe');
ensemble=diagnostics.ensemble;
schedule=@free_evolution;
weights=[0.14 0.56 0.06 0.24];
sampled=zeros(2,2,numel(p.times));
for a=1:2

    % Enumerate both states of the second bath spin
    for b=1:2

        % Construct the product configuration for this pair
        k=2*(a-1)+b;
        spin_config=ensemble.spin_config(1);
        assignment=[a b];
        for j=1:2

            % Assign the pure state projector to each bath spin
            state=zeros(2);
            state(assignment(j),assignment(j))=1;
            spin_config.bath_rho{j}=state;
            spin_config.expectations(j,:)=[0 0 1.5-assignment(j)];

        end
        raw=cce_evaluate(model,struct('id',1,'sites',[2 3]),spin_config,schedule,p);
        sampled=sampled+weights(k)*reshape(raw.value.',2,2,[]);

    end

end
p=rmfield(p,{'bath_samples','bath_seed','bath_probs'});
p.bath_state={diag([0.7 0.3]),diag([0.2 0.8])};
[exact,diagnostics]=clexpn(spin_system,@free_evolution,p,'labframe');
ensemble=diagnostics.ensemble;
exact=reshape(exact.',2,2,[]);
mixture_error=norm(sampled(:)-exact(:),2);
result=test_close(result,'Exhaustive weighted samples equal exact product mixture',sampled,exact,1e-12,0,...
                  'Exhaustive weighted samples equal exact product mixture');

% Estimate the sampled full-bath mean uncertainty under internal averaging
sampled=rmfield(p,'bath_state');
sampled.bath_samples=16;
sampled.bath_seed=17;
sampled.cce.averaging='internal_then_expansion';
[~,averaged]=clexpn(spin_system,@free_evolution,sampled,'labframe');
values=cellfun(@(raw)raw(end).value,averaged.raw,'UniformOutput',false);
values=cat(3,values{:});
expected_error=sqrt(sum(abs(values-mean(values,3)).^2,3)/(16*15));
result=test_close(result,'Internal full-bath sampling uncertainty',...
                  averaged.reduction.sampling_standard_error,expected_error,1e-12,1e-12,...
                  'Internal full-bath averaging is a sample mean with directly measurable dispersion.');
result=test_true(result,'Internal full-bath nonzero dispersion',any(expected_error>1e-5,'all'),...
                 'The regression must sample physically different bath eigenstates.');

% Mark unavailable nonlinear truncated and single-draw estimates explicitly
sampled.cce.order=1;
[~,truncated]=clexpn(spin_system,@free_evolution,sampled,'labframe');
result=test_true(result,'Internal truncated uncertainty unavailable',...
                 all(isnan(truncated.reduction.sampling_standard_error),'all'),...
                 'A nonlinear product-of-means estimate must not claim zero Monte Carlo uncertainty.');
sampled.cce.order=2;
sampled.bath_samples=1;
[~,single]=clexpn(spin_system,@free_evolution,sampled,'labframe');
result=test_true(result,'Single sample uncertainty unavailable',...
                 all(isnan(single.reduction.sampling_standard_error),'all'),...
                 'One random draw cannot estimate its own sampling variance.');
sampled.cce.averaging='after_expansion';
[~,single]=clexpn(spin_system,@free_evolution,sampled,'labframe');
result=test_true(result,'Single external sample uncertainty unavailable',...
                 all(isnan(single.reduction.sampling_standard_error),'all'),...
                 'Unavailable uncertainty must have the same meaning in both averaging manifolds.');

% Show that reducing samples and then averaging is not the reversed estimator
sample_products=[2 1/2].*[3 1/3];
average_products=mean(sample_products);
product_averages=mean([2 1/2])*mean([3 1/3]);
result=test_true(result,'Average of products differs from product of averages',...
                 abs(average_products-product_averages)>0.9,...
                 'Average of products differs from product of averages');

% Apply both estimators to the same two draws and singleton clusters
draws=truncated.raw(1:2);
traces=[1 2 3;1 1/2 1/3];
for n=1:2
    draws{n}(1).weight=1/2;
    for k=1:3
        draws{n}(k).value=traces(n,k);
        draws{n}(k).valid=true;
        draws{n}(k).abs_error_bound=0;
    end
end

% Compare the production reductions with the two analytic values
options=truncated.parameters;
internal=cce_reduce(model,draws,truncated.clusters,options);
options.cce.averaging='after_expansion';
external=cce_reduce(model,draws,truncated.clusters,options);
result=test_close(result,'Internal and external sample averages',...
                  [internal.value external.value],[product_averages average_products],1e-12,0,...
                  'the averaging order selects a product of means or a mean of products');

% Compare static exterior fields to exact quantum dynamics at an avoided crossing
spin_config=ensemble.spin_config(1);
spin_config.bath_rho{2}=diag([1 0]);
full=cce_evaluate(model,struct('id',1,'sites',[2 3]),spin_config,schedule,p);
p.cce.meanfield='static';
model_p=cce_options(spin_system,p,@cce_compile,'labframe');
model=cce_compile(spin_system,model_p,'labframe');
sampled_field=cce_evaluate(model,struct('id',1,'sites',2),spin_config,schedule,p);
p.cce.meanfield='none';
model_p=cce_options(spin_system,p,@cce_compile,'labframe');
model=cce_compile(spin_system,model_p,'labframe');
absent_field=cce_evaluate(model,struct('id',1,'sites',2),spin_config,schedule,p);
field_error=norm(sampled_field.value(:)-full.value(:),2);
field_effect=norm(absent_field.value(:)-full.value(:),2);
result=test_close(result,'Clock-transition static eigenstate exterior matches exact retained bath',...
                  sampled_field.value,full.value,1e-12,0,...
                  'Clock-transition static eigenstate exterior matches exact retained bath');
result=test_true(result,'Omitting sampled exterior field changes clock-transition dynamics',field_effect>0.01,...
                 'Omitting sampled exterior field changes clock-transition dynamics');

% Check the avoided-crossing energy is stationary to first order in longitudinal field
spin=pauli(2);
x=spin.x;
z=spin.z;
delta=1e-4;
gap=@(b) diff(sort(eig(5*x+b*z)));
derivative=(gap(delta)-gap(-delta))/(2*delta);
result=test_close(result,'Observed-spin gap has zero first-order longitudinal sensitivity',derivative,0,1e-12,...
                  0,'Observed-spin gap has zero first-order longitudinal sensitivity');
fprintf('sampling mixture error %.3g; estimator difference %.6g; clock field error %.3g; omitted-field effect %.6g\n',...
        mixture_error,average_products-product_averages,field_error,field_effect);

end

