% Test: kernel/kernel_87rb | XiX reference and 87Rb probe kernel
% Checks the reference used to fit the measured 87Rb trace. Syntax:
%
%                    result=test_kernel_87rb()
%
% Outputs:
%
%    result - edge timing, DC gain, and saved kernel checks
%
% talos@spindynamics.org

function result=test_kernel_87rb()

% Isolate the example output from the distributed kernel
result=new_test_result('kernel/kernel_87rb','XiX reference and 87Rb probe kernel',...
                       'each 5 us half-block must occupy exactly 50 samples.');
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
folder=fullfile(root,'examples','optimal_control','distortions','kernel_estimation');
scratch=tempname();
mkdir(scratch);
old_path=path();
old_dir=pwd();
cleanup=onCleanup(@()restore_folder(old_dir,old_path,scratch));
addpath(folder);
cd(scratch);
kernel_from_87rb();

% Construct the eight full blocks independently of edge times
block=[ones(1,50) -ones(1,50)];
reference=[repmat(block,1,8) zeros(1,41)];
trace=findobj(gcf,'Type','line','YData',reference);
result=test_true(result,'XiX edges',~isempty(trace),...
                 'the positive and negative halves must end before the silent tail at 80 us');

% Compare the normalised fit with the distributed kernel
fit=load(fullfile(scratch,'kernel_87rb.mat'));
saved=load(fullfile(folder,'kernel_87rb.mat'));
result=test_true(result,'sample interval',fit.dt_kernel==1e-7&&saved.dt_kernel==1e-7,...
                 'both kernels must use the 100 ns grid');
result=test_close(result,'DC gain',sum(fit.h),1,1e-12,0,...
                  'a constant input must retain unit gain');
result=test_close(result,'saved taps',fit.h,saved.h,1e-12,0,...
                  'the supplied kernel must reproduce the fit to roundoff');

end

% Restore the working directory and search path before removing the output
function restore_folder(old_dir,old_path,scratch)

cd(old_dir);
path(old_path);
rmdir(scratch,'s');

end

