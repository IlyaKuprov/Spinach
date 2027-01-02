% Cache management heuristics. Looks after the scratch folder and
% prevents it from filling up the disk. Do not call directly.
%
% The function inspects the scratch folder and attempts to delete files and
% directories matching spinach_* that are older than the threshold specified
% in the spin_system.tols.cache_mem field (default is 365 days). It skips the
% current parallel pool directory and all spinach_job_* directories.
%
% Syntax:
%
%                   cacheman(spin_system)
%
% Parameters:
%
%    spin_system - Spinach data structure with the scratch directory
%                  and cache retention time in days
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cacheman.m>

function cacheman(spin_system)

% Check consistency
grumble(spin_system);

% Get parallel pool directory
current_pool=gcp('nocreate');
if ~isempty(current_pool)
    pool_dir=current_pool.Cluster.JobStorageLocation;
else
    pool_dir='';
end

% Calculate the time horizon
time_horizon=now-spin_system.tols.cache_mem; %#ok<TNOW1> 

% Enforce the ability to write into the scratch directory
try

    % Write and remove a temporary MAT file
    test=1; test_file=[tempname(spin_system.sys.scratch) '.mat'];
    save(test_file,'test'); drawnow; delete(test_file);

catch

    % Report the inaccessible scratch directory
    error(['Unable to write into ' spin_system.sys.scratch]);

end

% Exclude job storage belonging to this or other MATLAB sessions
dir_cont=dir([spin_system.sys.scratch filesep 'spinach_*']);
dir_cont([dir_cont.isdir]&startsWith({dir_cont.name},'spinach_job_'))=[];
if any([dir_cont.datenum]<time_horizon)
    report(spin_system,'cleaning up disk cache, this can take a few seconds...');
end

% Delete anything that is out of date
n_files_gone=0; n_dirs_gone=0;
parfor n=1:numel(dir_cont) % rawrrrrrrr
    if dir_cont(n).datenum<time_horizon
        if dir_cont(n).isdir
            try %#ok<TRYNC> - fail quietly
                dir_name=[dir_cont(n).folder filesep dir_cont(n).name];
                if ~strcmp(dir_name,pool_dir)
                    rmdir(dir_name,'s'); n_dirs_gone=n_dirs_gone+1;
                end
            end
        else
            try %#ok<TRYNC> - fail quietly
                delete([dir_cont(n).folder filesep dir_cont(n).name]);
                n_files_gone=n_files_gone+1;
            end
        end
    end
end

% Report to the user
if n_files_gone>0
    report(spin_system,[num2str(n_files_gone) ' out-of-date cache files deleted']);
end
if n_dirs_gone>0
    report(spin_system,[num2str(n_dirs_gone)  ' out-of-date cache directories deleted']);
end

end

% Consistency enforcement
function grumble(spin_system)
if (~isfield(spin_system,'sys'))||(~isfield(spin_system.sys,'scratch'))
    error('the spin_system object does not specify scratch location.');
end
if (~ischar(spin_system.sys.scratch))||isempty(spin_system.sys.scratch)
    error('scratch location must be a character string.');
end
if (~isfield(spin_system,'tols'))||(~isfield(spin_system.tols,'cache_mem'))||...
   (~isnumeric(spin_system.tols.cache_mem))||(~isreal(spin_system.tols.cache_mem))||...
   (~isscalar(spin_system.tols.cache_mem))||(~isfinite(spin_system.tols.cache_mem))||...
   (spin_system.tols.cache_mem<0)
    error('spin_system.tols.cache_mem must be a finite non-negative real scalar.');
end
if ~exist(spin_system.sys.scratch,'dir')
    report(spin_system,'expected scratch directory location:');
    report(spin_system,spin_system.sys.scratch);
    error('the scratch directory does not appear to exist.');
end
end

% This model was suggested to Ising by his thesis adviser, Lenz. Ising
% solved the one-dimensional model [...] and on the basis of the fact
% that the one-dimensional model had no phase transition, he asserted
% that there was no phase transition in any dimension. As we shall see,
% this is false. It is ironic that on the basis of an elementary cal-
% culation and erroneous conclusion, Ising's name has become among the
% most commonly mentioned in the theoretical physics literature. But
% history has had its revenge. Ising's name, which is correctly prono-
% unced "Eee-sing", is almost universally mispronounced "Eye-sing".
%
% Barry Simon

