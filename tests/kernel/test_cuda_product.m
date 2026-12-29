% Test: kernel/cuda_product | CUDA sparse matrix product
% Compares the CUDA sparse-product MEX with independent CPU products.
% Unverified builds exercise the native wrapper after direct rejection.
% Tests three shapes and all four real/complex operand combinations.
% The tolerance bounds roundoff in both CPU and GPU complex dot products.
% GPU coverage requires MATLAB R2026b or later and a loadable gateway.
% Syntax:
%
%                  result=test_cuda_product()
%
% Outputs:
%
%     result  - regression result with per-case messages and failures
%
% talos@spindynamics.org

function result=test_cuda_product() % #NGRUM

% State the independent reference and report missing GPU prerequisites
result=new_test_result('kernel/cuda_product','CUDA sparse matrix product',...
                       'CUDA sparse products must agree with independent CPU products.');
if isMATLABReleaseOlderThan('R2026b')
    result.messages{end+1}='SKIP: CUDA sparse products require MATLAB R2026b or later.';
    return;
end
if (exist('canUseGPU','file')==0)||(~canUseGPU())
    result.messages{end+1}='SKIP: CUDA sparse products require a usable GPU.';
    return;
end
if str2double(gpuDevice().ComputeCapability)<7.5
    result.messages{end+1}='SKIP: shipped CUDA gateway requires compute capability 7.5 or later.';
    return;
end
if exist('cuda_sparse_by_sparse_mex','file')~=3
    result.messages{end+1}='SKIP: CUDA sparse products require the compiled gateway.';
    return;
end

% Preserve the caller's random stream and select reproducible inputs
rand_state=rng(); restore_rng=onCleanup(@() rng(rand_state));
rng(19);

% Exercise square, rectangular, and wider sparse products
shapes=[32 32 32;47 61 29;96 80 112];
update_four=strcmp(version,'26.2.0.3491903 (R2026b) Update 4');
for n=1:size(shapes,1)

    % Exercise all four real and complex operand combinations
    for k=0:3

        % Generate independent real and imaginary components
        host_a=sprandn(shapes(n,1),shapes(n,2),0.1);
        host_b=sprandn(shapes(n,2),shapes(n,3),0.1);
        if bitget(k,1)
            host_a=host_a+1i*sprandn(shapes(n,1),shapes(n,2),0.1);
        end
        if bitget(k,2)
            host_b=host_b+1i*sprandn(shapes(n,2),shapes(n,3),0.1);
        end

        % Call the gateway directly and form the independent CPU reference
        gpu_a=gpuArray(host_a); gpu_b=gpuArray(host_b);
        native=false;
        try
            gpu_c=cuda_sparse_by_sparse_mex(gpu_a,gpu_b,0);
        catch exception
            if strcmp(exception.identifier,'MATLAB:mex:ErrInvalidMEXFile')
                result.messages{end+1}='SKIP: CUDA sparse-product gateway cannot be loaded.';
                return;
            elseif (~update_four)&&strcmp(exception.identifier,'Spinach:cuda_sparse_by_sparse_mex:unsupportedBuild')
                native=true;
                gpu_c=cuda_sparse_by_sparse(gpu_a,gpu_b,0);
            else
                rethrow(exception);
            end
        end
        reference=gather(gpu_a)*gather(gpu_b);
        observed=gather(gpu_c);

        % Bound roundoff by eight real operations per complex dot-product term
        roundoff=8*shapes(n,2)*eps;
        gamma=2*roundoff/(1-roundoff);
        tolerance=gamma*norm(abs(host_a)*abs(host_b),'fro');
        label=sprintf('shape %d, complexity %d',n,k);
        result=test_true(result,[label ' dispatch'],...
                         native~=update_four,'only Update 4 uses private GPU storage');
        result=test_close(result,label,observed,reference,tolerance,0,...
                          'independent sparse CPU and CUDA dot products agree within roundoff');
        result=test_true(result,[label ' storage'],...
                         isa(gpu_c,'gpuArray')&&issparse(gpu_c),...
                         'the product is a sparse gpuArray without a CPU fallback');

    end

end

% Distinguish verified gateway coverage from the native fallback
if ~update_four
    result.messages{end+1}='Unverified GPU library: direct call rejected, native wrapper tested.';
end

% Stored zeros must not expand the next symbolic product
if update_four

    % Exercise both the narrow and wide output paths
    for width=[32 8192]

        % Leave one imaginary or real survivor among rounded zeros
        for phase=[1 1i]

            % Do not inspect the rounded operand before the gateway reads it
            seed=sparse([1 1 2],[1 2 3],phase*[1 0.25 0.25],width,width);
            A=round(gpuArray(seed));
            I=gpuArray.speye(width);
            left=cuda_sparse_by_sparse_mex(A,I,0);
            right=cuda_sparse_by_sparse_mex(I,A,0);
            result=test_true(result,'rounded CSR support',nzmax(left)==1&&nzmax(right)==1,...
                             'neither operand may contribute stored zeros to the output pattern');
            result=test_true(result,'rounded CSR values',isequal(gather(left),round(seed))&&...
                             isequal(gather(right),round(seed)),'retain both real and imaginary survivors');

            % All stored entries round to zero
            Z=round(gpuArray(seed/4));
            empty_product=cuda_sparse_by_sparse_mex(Z,I,0);
            result=test_true(result,'empty CSR product',nnz(empty_product)==0,...
                             'zero numerical support must give an empty product');

        end

    end

end

% Strict dropping preserves the threshold boundary and removes cancellations
for kind=1:2

    % Construct products with exact cancellation
    A=sparse([1 1 1;1 -1 0]);
    B=sparse([0.25 0.5 1;0.25 -0.5 0;0 0 0]);
    if kind==2
        A=1i*A;
    end
    tol=0.5; C_ref=A*B;
    C_ref(abs(C_ref)<tol)=0; %#ok<SPRIX> small CPU reference
    [rows,cols,values]=find(C_ref);
    C_ref=sparse(rows,cols,values,size(A,1),size(B,2));
    C=gather(cuda_sparse_by_sparse(gpuArray(A),gpuArray(B),tol));
    label=sprintf('strict dropping, complex=%d',kind==2);
    result=test_true(result,[label ' pattern'],...
                     nnz(C)==nnz(C_ref)&&isequal(spones(C),spones(C_ref)),...
                     'only entries strictly below the threshold are removed');
    result=test_true(result,[label ' values'],norm(C-C_ref,1)<1e-14,...
                     'surviving values agree with the independent CPU product');

end

end

