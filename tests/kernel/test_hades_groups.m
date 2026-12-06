% Test: optimcon/hades_groups | Correlated budgeted training groups
% Checks post-budget catalogue maps, balanced group ownership, and drift identity by propagation. Syntax:
%
%    result=test_hades_groups()
%
% Outputs:
%
%    result - registered test result with numerical checks

function result=test_hades_groups()

% Preserve the caller's random stream
saved=rng;
restore=onCleanup(@()rng(saved));

% Register the regression
result=new_test_result('optimcon/hades_groups',...
                       'Correlated budgeted training groups',...
                       'Checks post-budget catalogue maps, balanced group ownership, and drift identity by propagation.');

% Construct the uncompiled control problem
[spin_system,control]=hades_fixture();

% Check the default group with idle workers, one case per worker, and larger blocks
for n=[1 2 5]
    control.pwr_levels=1:n;
    system=optimcon(spin_system,control);
    owners=system.control.worker_cases;
    counts=cellfun(@numel,owners);
    result=test_true(result,'default group',numel(owners)>=2&&max(counts)-min(counts)<=1&&...
                     isequal(sort([owners{:}]),1:n),'balanced assignments on a multi-worker pool');
    [~,fidelity]=grape_xy(0.1,system);
    result=test_close(result,'default group transfer',fidelity(1),mean(sin(0.1*(1:n))),...
                      1e-12,0,'mean of independent one-spin rotations');
end

% Correlate eight distinct drifts and powers before taking a six-case budget
control.pwr_levels=1:8;
control.drifts=cell(1,8);
for n=1:8
    control.drifts{n}={n*control.operators{1}/20};
end
control.ens_corrs={'power_drift'};
control.budget=6;
control.ens_weights=@(c)c(:,3);
control.hades_groups=@(c)1+mod(c(:,2),2);
control.hades_check=@(c)c(:,2)<=4;
system=optimcon(spin_system,control);
rng(71,'twister');
c=system.control.catalog;
result=test_true(result,'catalogue',isequal(size(c),[6 6])&&all(c(:,2)==c(:,3))&&...
                 numel(unique(c(:,2)))==6,'six different correlated rows');
result=test_close(result,'weights',system.control.ens_weights,c(:,3),0,0,'post-budget powers');
result=test_close(result,'labels',system.control.hades_groups,1+mod(c(:,2),2),0,0,'post-budget drift parity');
result=test_close(result,'check mask',system.control.hades_check,c(:,2)<=4,0,0,'post-budget check support');

% Compare worker ownership and actual spin transfer for each group
owners=system.control.worker_cases;
result=test_close(result,'partition',sort([owners{:}]),1:6,0,0,'every row is owned once');
for k=1:2
    live=(system.control.hades_groups==k);
    counts=cellfun(@(rows)nnz(live(rows)),owners);
    result=test_true(result,'balance',max(counts)-min(counts)<=1,'stratified worker load');
    system.control.ens_weights=c(:,3).*live;
    [~,f]=grape_xy(0.1,system);
    ref=sum(c(live,3).*sin(0.1*c(live,3)+c(live,2)/20))/sum(c(live,3));
    result=test_close(result,'group overlap',f(1),ref,1e-12,0,'correct drifts and powers');
end
result=test_close(result,'immutable catalogue',system.control.catalog,c,0,0,'masking does not reorder cases');

end


