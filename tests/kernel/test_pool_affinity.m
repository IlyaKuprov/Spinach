% Test: manual
% Measures aggregate worker CPU time before a sparse product, then after
% each of two successive sparse products on the same Windows process pool.
% Run from a fresh Matlab session on an idle multi-group Windows R2026b
% host. One processor group contains at most 64 logical processors. Syntax:
%
%                  cores=test_pool_affinity(nworkers,use_affix)
%
% Parameters:
%
%    nworkers  - number of local processes to start, greater than 64
%
%    use_affix - logical scalar: false for the control, true for the fix
%
% Outputs:
%
%    cores    - three aggregate CPU/wall time ratios, one per stage
%
% A large drop towards one group's capacity after the first product is
% the regression signature. Run both settings on the same machine;
% background activity can affect these readings.
%
% Manual regression test, not a public library function. #NWIKI
% talos@spindynamics.org

function cores=test_pool_affinity(nworkers,use_affix)

% Check the requested pool size
grumble(nworkers,use_affix);

% Do not destroy or reuse somebody else's pool
if ~isempty(gcp('nocreate'))
    error('run this benchmark in a fresh Matlab session without a pool.');
end

% Create the pool through the public Spinach entry point
sys.magnet=9.4;
sys.isotopes={'1H'};
sys.parallel={'processes',nworkers};
if use_affix, sys.enable={'affix'}; end
create(sys,struct());
pool=gcp('nocreate');
pool_guard=onCleanup(@()delete(pool));

% Confirm that there are enough workers to distinguish processor groups
if pool.NumWorkers~=nworkers
    error('the process profile did not supply the requested worker count.');
end

% Repeat the same interpreter load before and after sparse multiplication
cores=zeros(1,3);
for n=1:numel(cores)

    % Measure every worker in the pool
    spmd

        % Trigger sparse multiplication on the second and third passes
        if n>1
            A=sprandn(256,256,0.05)+speye(256);
            assert(nnz(A*A)>0);
        end

        % Synchronise the load window after the product on every worker
        spmdBarrier();
        acc=0;
        cpu_start=cputime;
        wall_start=tic();
        while toc(wall_start)<10
            for k=1:100000
                acc=acc+sqrt(k);
            end
        end

        % Compute the CPU share and require that the loop ran
        cpu_share=(cputime-cpu_start)/toc(wall_start);
        assert(acc>0);

    end

    % Sum the worker CPU shares for the current load window
    for k=1:nworkers
        cores(n)=cores(n)+cpu_share{k};
    end

end

end

% Input validation
function grumble(nworkers,use_affix)
if ~ispc||~strcmp(version('-release'),'2026b')
    error('this benchmark requires Windows and Matlab R2026b.');
end
if ~isnumeric(nworkers)||~isreal(nworkers)||~isscalar(nworkers)||...
   ~isfinite(nworkers)||nworkers~=fix(nworkers)||nworkers<=64
    error('nworkers must be an integer greater than 64.');
end
if ~islogical(use_affix)||~isscalar(use_affix)
    error('use_affix must be a logical scalar.');
end
end

