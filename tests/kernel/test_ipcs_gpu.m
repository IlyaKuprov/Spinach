% Test: kernel/ipcs_gpu | GPU array lifetime during PCS reconstruction
% Check that an inverse PCS fit preserves an unrelated GPU array.
% Syntax:
%
%                     result=test_ipcs_gpu()
%
% Outputs:
%
%    result - regression test result with explanatory messages

function result=test_ipcs_gpu()

% Identify the test
result=new_test_result('kernel/ipcs_gpu','GPU array lifetime during PCS reconstruction',...
                       'The caller must retain access to arrays allocated before the fit.');

% Require an available GPU
if gpuDeviceCount('available')==0

    % Report missing coverage
    result.messages{end+1}='SKIP: GPU reconstruction requires a usable GPU.';
    return

end

% Fit a compact source between two nuclei
parameters.equation='kuprov';
parameters.xyz=[-3 0 0; 0 0 3];
parameters.xyz_all=parameters.xyz;
parameters.expt_pcs=[1; -1];
parameters.chi=diag([1 0 -1])*1e-3;
parameters.box_cent=[0 0 0];
parameters.box_size=[3 3 3];
parameters.margins=[5 8 8 8 8 5];
parameters.confine=[1 5];
parameters.sharpen=0;
parameters.plot={};
parameters.gpu=true;

% Read back an independent allocation after reconstruction
sentinel=gpuArray([3 5]);
ipcs(parameters,16,0.34);
result=test_close(result,'caller array',gather(sentinel),[3 5],0,0,...
                  'reconstruction must not reset the current GPU');

end

