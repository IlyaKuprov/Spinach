% Gives Matlab a good smack every time MDCS gets its kni-
% ckers in a twist. Syntax:
%
%                        smack()
% 
% Run from the command line to shut down the current pool,
% close files, clear the workspace, and reset the GPUs.
%
% Note: to remove an orphaned job, use its original cluster
%       profile and job storage directory. Verify the job's
%       identity and failure before deleting it.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=smack.m>

function smack()

% Kill the parallel pool
delete(gcp('nocreate'));

% Close all handles
fclose('all');

% Clear the workspace
clear('all'); %#ok<CLALL>

% Reset all GPUs
for n=1:gpuDeviceCount
    gpuDevice(n).reset;
end

end

% The best alibi is to be the victim.

