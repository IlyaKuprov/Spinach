% Test: kernel/step_sparse_gpu | Small Hilbert sparse GPU propagation
% Tests small-Hilbert sparse GPU propagation against spin rotation identities.
% Syntax:
%
%                     result=test_step_sparse_gpu()
%
% Outputs:
%
%     result - CPU controls and GPU sparse/full propagation comparisons
%
% Actual E8/E8 operators reproduce the ideal hard-pulse fixture. Real and
% complex Hermitian generators, promoted and existing GPU input, and matrix
% and cell states are exercised. GPU checks explicitly skip if unavailable.
%
% talos@spindynamics.org

function result=test_step_sparse_gpu()

% Describe the production representation contract
result=new_test_result('kernel/step_sparse_gpu',...
                       'Small Hilbert sparse GPU propagation',...
                       'Sparse GPU storage must not prevent small Hilbert spin rotations.');

% Build the actual two-electron Hilbert basis without interaction assumptions
sys.magnet=0; sys.isotopes={'E8','E8'};
inter.zeeman.scalar={2.002319,2.002319};
bas.formalism='zeeman-hilb'; bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);
H=operator(spin_system,'Lx','electrons');
K=operator(spin_system,'Ly','electrons');
Z=operator(spin_system,'Lz','electrons');
rho=state(spin_system,'Lz','E8');
assert(issparse(H)&&size(H,1)<spin_system.tols.small_matrix);

% Report unavailable GPU coverage without suppressing production failures
gpu_ok=(exist('canUseGPU','file')~=0)&&canUseGPU();
if ~gpu_ok
    result.messages{end+1}='SKIP: sparse GPU step checks require a usable GPU and Parallel Computing Toolbox.';
end

% Compare both Hermitian generators with independent angular-momentum rotations
for n=1:2

    % Select the generator and its analytic rotation
    if n==1

        % Apply a quarter turn about a single axis
        L=H; angle=pi/2; reference=-full(K);

    else

        % Rotate about a tilted axis at its effective angular frequency
        L=H+0.7*K; angle=0.37; omega=sqrt(1+0.7^2);
        reference=cos(omega*angle)*full(Z)+...
                  (sin(omega*angle)/omega)*full(0.7*H-K);

    end

    % The prepared state carries the inverse dimension of the electron pair
    reference=reference/size(L,1);
    P=expm(-1i*full(L)*angle);
    result=test_close(result,sprintf('CPU analytic fixture=%d',n),...
                      P*full(rho)*P',reference,1e-11,1e-11,...
                      'independent spin rotations fix the sign and magnitude');

    % Check the small-matrix bypass with a sparse generator already on device
    if gpu_ok
        device_prop=propagator(spin_system,gpuArray(L),angle);
        result=test_true(result,'GPU propagator location',isa(device_prop,'gpuArray'),...
                         'the propagator must stay on the device');
        result=test_close(result,'sparse GPU exponential',gather(device_prop),P,1e-11,1e-11,...
                          'small real and complex generators must match the CPU exponential');
    end

    for k=1:(2+4*double(gpu_ok))

        % Select the execution device and generator storage
        spin_system.sys.enable={};
        if k==3||k==4, spin_system.sys.enable={'gpu'}; end
        if mod(k,2)==1, generator=L; else, generator=full(L); end
        initial=rho;
        if k>=5
            generator=gpuArray(generator); initial=gpuArray(initial);
        end
        for cell_state=0:1

            % Prepare a single state or a cell array of scaled states
            if cell_state
                state_in={initial,2*initial}; refs={reference,2*reference};
            else
                state_in=initial; refs={reference};
            end
            observed=step(spin_system,generator,state_in,angle);
            label=sprintf('fixture=%d route=%d cell=%d',n,k,cell_state);
            result=test_true(result,[label ' output shape'],...
                             isequal(size(observed),size(state_in))&&(iscell(observed)==iscell(state_in)),...
                             'propagation must return one state for every input in the same container');
            if ~iscell(observed), observed={observed}; end
            for m=1:min(numel(observed),numel(refs))
                result=test_close(result,[label ' state ' num2str(m)],...
                                  gather(observed{m}),refs{m},1e-11,1e-11,...
                                  'all storage routes retain the same two-sided spin rotation');
            end

        end

        % Preserve input values, storage, and device at zero duration
        zero=step(spin_system,generator,initial,0);
        result=test_true(result,sprintf('fixture=%d route=%d zero',n,k),...
                         isequaln(zero,initial)&&issparse(zero)==issparse(initial)&&...
                         isa(zero,'gpuArray')==isa(initial,'gpuArray'),...
                         'zero-time propagation returns before GPU or storage conversion');

    end

end

end

