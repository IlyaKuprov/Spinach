% Test: kernel/cache_temp_scratch | Temporary scratch cache management
% Tests cache management in a temporary scratch directory. Syntax:
%
%                    result=test_cache_temp_scratch()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test checks cacheman() and wipe_cache() against a temporary scratch
% directory, loads shipped small cache tables, exercises the on-demand
% SLE operator cache, and checks for an all-clear or named file in the sniff() report.
%
% ilya.kuprov@weizmann.ac.il

function result=test_cache_temp_scratch()

% Announce the test target
fprintf('TESTING: Temporary scratch cache management\n');

% State the cache-management target of the test
result=new_test_result('kernel/cache_temp_scratch',...
                       'Temporary scratch cache management',...
                       'cacheman() and wipe_cache() must only affect Spinach cache records in the configured scratch directory.');

% Create an isolated scratch directory and arrange cleanup
scratch=tempname(tempdir);
mkdir(scratch);
cleanup_obj=onCleanup(@()local_remove_dir(scratch));

% Build a minimal Spinach object pointing at the temporary scratch directory
spin_system.sys.output='hush';
spin_system.sys.scratch=scratch;
spin_system.sys.enable={};
spin_system.sys.disable={};
spin_system.tols.cache_mem=365;

% Exercise pool reuse only when the test can own the pool
if isempty(gcp('nocreate'))

    % Start a single worker in the isolated scratch directory
    sys.scratch=scratch;
    sys.parallel={'processes',1};
    sys.output='hush';
    sys.disable={'hygiene'};
    sys.isotopes={'1H'};
    sys.magnet=9.4;
    create(sys);
    pool=gcp('nocreate');

    % Repeated construction must not allocate unused job directories
    create(sys);
    reused=create(sys);
    jobs=dir(fullfile(scratch,'spinach_job_*'));
    result=test_true(result,'pool storage reuse',isequal(pool,gcp('nocreate'))&&...
                     strcmp(reused.sys.job_dir,pool.Cluster.JobStorageLocation)&&isscalar(jobs),...
                     'reusing a pool must retain its storage without creating extra job directories');

end

% Create Spinach and non-Spinach scratch files
payload=1;
spinach_file=fullfile(scratch,'spinach_fresh.mat');
ordinary_file=fullfile(scratch,'ordinary_file.mat');
save(spinach_file,'payload');
save(ordinary_file,'payload');

% Check that a fresh Spinach cache file is kept by a long retention horizon
cacheman(spin_system);
result=test_true(result,'cacheman keeps fresh cache file',exist(spinach_file,'file')==2,...
                 'fresh Spinach cache files must survive a long cache_mem horizon');
result=test_true(result,'cacheman ignores ordinary file',exist(ordinary_file,'file')==2,...
                 'files not matching the spinach_* cache pattern must be ignored');

% Model another session's job storage alongside an ordinary cache directory
job_dir=fullfile(scratch,'spinach_job_0123456789abcdef0123456789abcdef');
job_file=fullfile(job_dir,'Job1','payload.mat');
spinach_dir=fullfile(scratch,'spinach_old_dir');
mkdir(fileparts(job_file));
save(job_file,'payload');
mkdir(spinach_dir);
save(fullfile(spinach_dir,'payload.mat'),'payload');

% Check that wipe_cache() deletes Spinach cache files but not unrelated files
wipe_cache(spin_system);
result=test_true(result,'wipe_cache removes Spinach file',exist(spinach_file,'file')==0,...
                 'wipe_cache() must remove matching Spinach cache files in scratch');
result=test_true(result,'wipe_cache keeps ordinary file',exist(ordinary_file,'file')==2,...
                 'wipe_cache() must not remove unrelated scratch files');
result=test_true(result,'wipe_cache keeps other pool storage',isfile(job_file),...
                 'wipe_cache() must preserve another pool''s job files');
result=test_true(result,'wipe_cache removes Spinach directory',~isfolder(spinach_dir),...
                 'wipe_cache() must remove expired cache directories');

% Restore the fixtures for an independent zero-horizon check
if ~isfolder(fileparts(job_file)), mkdir(fileparts(job_file)); end
save(job_file,'payload');
mkdir(spinach_dir);
save(fullfile(spinach_dir,'payload.mat'),'payload');

% Check that immediate eviction protects job storage but not cache directories
spin_system.tols.cache_mem=0;
cacheman(spin_system);
result=test_true(result,'cacheman keeps other pool storage',isfile(job_file),...
                 'cacheman() must preserve another pool''s job files');
result=test_true(result,'cacheman removes Spinach directory',exist(spinach_dir,'dir')==0,...
                 'cacheman() must remove matching out-of-date Spinach cache directories');

% Locate the shipped kernel cache directory
cache_root=fileparts(which('cacheman'));

% Verify that small shipped cache records exist before loading them
result=test_true(result,'st_product_table shipped cache',exist(fullfile(cache_root,'st_product_table_2.mat'),'file')==2,...
                 'the shipped two-level ST product table cache should be available');
result=test_true(result,'bos_product_table shipped cache',exist(fullfile(cache_root,'bos_product_table_2.mat'),'file')==2,...
                 'the shipped two-level bosonic product table cache should be available');

% Load small cache-table records and check their dimensions
[st_left,st_right]=st_product_table(2);
result=test_true(result,'st_product_table shape',isequal(size(st_left),[4 4 4])&&isequal(size(st_right),[4 4 4]),...
                 'two-level single-transition product tables must have 4x4x4 dimensions');
[ist_left,ist_right]=ist_product_table(2);
result=test_true(result,'ist_product_table shape',isequal(size(ist_left),[16 4])&&isequal(size(ist_right),[16 4]),...
                 'spin-half IST product tables must contain 16 nonzero coordinate records');
[bos_left,bos_right]=bos_product_table(2);
result=test_true(result,'bos_product_table shape',isequal(size(bos_left),[4 4 4])&&isequal(size(bos_right),[4 4 4]),...
                 'two-level bosonic product tables must have 4x4x4 dimensions');

% Generate SLE operators on demand and drop a cache record made by this test
sle_cache=fullfile(cache_root,'sle_operators_rank_1_int_2.mat');
sle_cached=exist(sle_cache,'file')==2;
[Lx,Ly,Lz,D,space_basis]=sle_operators(1,2);
if ~sle_cached&&exist(sle_cache,'file')==2, delete(sle_cache); end
result=test_true(result,'sle_operators dimensions',isequal(size(Lx),[10 10])&&isequal(size(Ly),[10 10])&&...
                 isequal(size(Lz),[10 10])&&iscell(D)&&isequal(size(D),[1 2])&&...
                 isempty(D{1})&&isequal(size(D{2}),[5 5])&&isequal(size(space_basis),[10 3]),...
                 'rank-one SLE operators must match the ten-function Wigner basis');

% Smoke-test the read-only integrity sniffer without requiring a pristine tree
old_dir=pwd;
cd_cleanup=onCleanup(@()cd(old_dir));
cd(fileparts(which('sniff')));
sniff_text=evalc('sniff(''none'');');
fishy_files=regexp(sniff_text,'(?m)^smells fishy: ([^\r\n]+)$','tokens');
all_clear=contains(sniff_text,'sniff: everything smells fine.');
result=test_true(result,'sniff read-only smoke',all_clear||~isempty(fishy_files),...
                 'sniff(''none'') should complete and print either an all-clear or fishy-file report');

end

% Clean up the disposable scratch directory
function local_remove_dir(path_name)

% Close only the pool using this temporary directory before removing its storage
pool=gcp('nocreate');
if ~isempty(pool)&&strcmp(fileparts(pool.Cluster.JobStorageLocation),path_name)
    delete(pool);
end

% Remove a temporary directory if it still exists
if exist(path_name,'dir')
    rmdir(path_name,'s');
end

end

