% Requests immediate cache cleanup. Syntax:
%
%                   wipe_cache()
%                   wipe_cache(spin_system)
%
% Parameters:
%
%     spin_system - Spinach object specifying the scratch directory
%                   in spin_system.sys.scratch; defaults to the
%                   object returned by bootstrap('hush')
%
% Note: keep results outside top-level spinach_* entries in scratch.
%       Entries modified before the current time are targeted for
%       deletion, including all contents of matching directories.
%       Only an exact directory path match to the current pool's
%       JobStorageLocation is exempt. A failed scratch write test
%       raises an error; individual deletion failures are silent.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=wipe_cache.m>

function wipe_cache(spin_system)

% Defaults for command line calls
if ~exist('spin_system','var')
    spin_system=bootstrap('hush');
end

% Check consistency
grumble(spin_system);

% Inform the user
report(spin_system,'cache wipe requested by the user...');

% Set cache memory horizon to zero
spin_system.tols.cache_mem=0;

% Call cache management
cacheman(spin_system);

end

% Consistency enforcement
function grumble(spin_system)
if (~isfield(spin_system,'sys'))||...
   (~isfield(spin_system.sys,'scratch'))
    error('scratch folder location information is missing.');
end
if ~exist(spin_system.sys.scratch,'dir')
    error('the specified scratch folder does not exist.');
end
end

% I can't lie to you about your chances, but... you
% have my sympathies.
%
% Bishop the Android,
% in the Alien film

