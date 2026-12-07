% Test: kernel/dynamic_metadata_partition_suite | Metadata and partition utilities
% Tests deterministic metadata, hashing, and partition helpers. Syntax:
%
%                    result=test_dynamic_metadata_partition_suite()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test checks hashing stability, duplicate-row removal, parallel-state
% metadata against the current pool, transfer matrices, graph components,
% safe partition exits, and the unit and populated ZTE coordinates.
%
% ilya.kuprov@weizmann.ac.il

function result=test_dynamic_metadata_partition_suite()

% Announce the test target
fprintf('TESTING: Metadata and partition utilities\n');

% State the metadata and partition target of the test
result=new_test_result('kernel/dynamic_metadata_partition_suite',...
                       'Metadata, hashing, and partition utilities',...
                       'small metadata and partition helpers must preserve stable identity and exact graph or algebraic behaviour.');

% Check parallel-state metadata on the MATLAB client
pool_count=poolsize();
result=test_true(result,'poolsize client scalar',...
                 isnumeric(pool_count)&&isscalar(pool_count)&&(pool_count>=0)&&...
                 (mod(pool_count,1)==0),...
                 'poolsize must return a non-negative integer worker count on the client');

% Compare with the actual worker count without opening a pool
pool=gcp('nocreate');
if isempty(pool)
    workers=0;
else
    workers=pool.NumWorkers;
end
result=test_close(result,'poolsize client workers',pool_count,workers,0,0,...
                  'count only workers belonging to the current pool');
result=test_true(result,'isworkernode client',~isworkernode(),...
                 'the validation driver runs on the MATLAB client rather than a parallel worker');

% Check MD5 hash stability and object-type sensitivity
hash_a=md5_hash({[1 2 3],'abc'});
hash_b=md5_hash({[1 2 3],'abc'});
hash_c=md5_hash({[1 2 4],'abc'});
result=test_true(result,'md5_hash stable hex',strcmp(hash_a,hash_b)&&numel(hash_a)==32&&all(isstrprop(hash_a,'xdigit')),...
                 'identical MATLAB objects must produce identical 32-character hexadecimal MD5 hashes');
result=test_true(result,'md5_hash data sensitivity',~strcmp(hash_a,hash_c),...
                 'changing the serialised object contents must change the MD5 hash');
result=test_true(result,'md5_hash storage sensitivity',~strcmp(md5_hash(eye(2)),md5_hash(speye(2))),...
                 'full and sparse matrices are distinct MATLAB objects and must hash differently');

% Check stable duplicate-row removal through hash-table identity
A=sparse([1 0 2;1 0 2;0 3 0;1 0 2;4 0 0]);
result=test_close(result,'hash_unique stable rows',hash_unique(A),sparse([1 0 2;0 3 0;4 0 0]),1e-15,1e-15,...
                  'hash_unique must keep the first occurrence of each unique sparse row in stable order');

% Check least-squares transfer matrix recovery from overdetermined samples
T_ref=[2 1;0 -1];
amp_inps=[1 0 1;0 1 1];
amp_outs=T_ref*amp_inps;
result=test_close(result,'transfermat exact recovery',transfermat(amp_inps,amp_outs),T_ref,1e-14,1e-14,...
                  'linearly complete input-output samples must recover the exact linear transfer matrix');

% Check strongly connected components on a two-component directed graph
G=logical([1 1 0;1 1 0;0 0 1]);
sci=scomponents(G);
result=test_true(result,'scomponents component partition',sci(1)==sci(2)&&sci(3)~=sci(1)&&numel(unique(sci))==2,...
                 'nodes one and two are mutually reachable, and node three is a separate component');

% Check path tracing disabled exit without graph partition work
spin_system.sys.output='hush';
spin_system.sys.disable={'pt'};
projectors=path_trace(spin_system,speye(3),[]);
result=test_true(result,'path_trace disabled projector',iscell(projectors)&&isscalar(projectors)&&isequal(projectors{1},1),...
                 'disabled path tracing must return a unit projector placeholder');

% Check zero-track elimination default exit without Krylov propagation
spin_system.bas.formalism='sphten-liouv';
spin_system.sys.enable={};
projector=zte(spin_system,speye(3),[1;0;0]);
result=test_true(result,'zte default projector',isequal(projector,1),...
                 'zero-track elimination must be opt-in and return a unit projector placeholder by default');

% Check explicit zero-track elimination on an invariant coordinate subspace
spin_system.sys.enable={'zte'}; spin_system.bas.offsets=[0;4];
[spin_system,~]=tolerances(spin_system,struct());
projector=zte(spin_system,spdiags((1:4)',0,4,4),sparse([0;1;0;0]));
result=test_true(result,'zte enabled reduction',isequal(size(projector),[4 2])&&...
                 isequal(projector*projector'*[0;1;0;0],[0;1;0;0]),...
                 'enabled zero-track elimination must retain the populated coordinate and the unit, removing two empty tracks');

% Check that the unpopulated substance unit is the other retained direction
result=test_close(result,'zte retained unit',projector*projector'*[1;0;0;0],[1;0;0;0],0,0,...
                  'the substance unit must remain in the orthogonal projection');

% Check that paranoia overrides an explicit zero-track elimination request
spin_system.sys.enable={'zte','paranoia'};
[spin_system,~]=tolerances(spin_system,struct());
projector=zte(spin_system,speye(3),[1;0;0]);
result=test_true(result,'zte paranoia override',isequal(projector,1)&&...
                 ~ismember('zte',spin_system.sys.enable),...
                 'paranoid tolerances must leave zero-track elimination disabled');

end


