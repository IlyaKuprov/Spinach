% Test: kernel/lcce_echo | Secular local Carr-Purcell expansion
% Compare nearest-neighbour clusters, shared correlations, one missing
% short pair, and uncorrected radial factors with independent native
% projected CPMG calculations. Echoes are compared in the vector 2-norm,
% with absolute and relative tolerances of 5e-13 and a unit floor on the
% reference norm. Syntax:
%
%                      result=test_lcce_echo()
%
% Outputs:
%
%    result - standard regression result structure
%
% talos@spindynamics.org

function result=test_lcce_echo()

% Register the comparison with the independent projected CPMG experiment
result=new_test_result('kernel/lcce_echo','Secular local Carr-Purcell expansion',...
                       'Check the local product and its raw centre attribution against native CPMG.');

% Five collinear protons produce the overlapping triples 123, 234, and 345
sys.magnet=0;
sys.isotopes=[{'E'} repmat({'1H'},1,5)];
sys.parallel={'processes',1};
sys.output='hush';
sys.tols.prox_cutoff=0;
sys.tols.inter_cutoff=0;
positions=[1;2;3.1;5;5.5];
inter.coordinates=[{[0 0 0]};num2cell([positions zeros(5,2)],2)];
inter.coupling.matrix=cell(6);
for k=1:5
    inter.coupling.matrix{1,k+1}=diag([0 0 40000/k^2]);
end

% Check which proton first generated each distinct triple
system=create(sys,inter);
system=lcce_compile(system,3,3.5);
result=test_close(result,'Unique centre attribution',system.lcce.centres,[1;3;4],0,0,...
                  'Duplicate neighbourhoods belong to their first file-order generators.');

% Periodic images are absent from the coordinate differences
periodic=inter;
periodic.pbc={[6 0 0]};
periodic_system=create(sys,periodic);
rejected=false;
try
    lcce_compile(periodic_system,3,3.5);
catch exception
    rejected=strcmp(exception.identifier,'lcce_compile:periodic');
end
result=test_true(result,'Periodic bath rejected',rejected,...
                 'Periodic images must not be silently omitted.');

% Build the independent stock laboratory-frame model with explicit secular tensors
dd=1e30*system.tols.mu0*system.tols.hbar*spin('1H')^2/(4*pi);
for k=1:5
    for j=k+1:5
        coupling=dd/abs(positions(k)-positions(j))^3;
        inter.coupling.matrix{k+1,j+1}=coupling*diag([-1/2 -1/2 1])/(2*pi);
    end
end

% Prepare native laboratory-frame generators for the same pulse train
native=create(sys,inter);
p.times=[0 1e-6 3e-6 8e-6];
p.orientation=[0 0 0];
p.nloops=1;
p.observed=1;
p.transition=struct('spins',1,'alpha',[1;0],'beta',[0;1]);
p.cce.approximation='projected';
p=cce_options(native,p,@cpmg_echo,'labframe');
native=cce_compile(native,p,'labframe');

% Evaluate the actual full cluster responses with the untouched native experiment
clusters={[1 2 3],[2 3 4],[3 4 5],[2 3],[3 4],[2 5]};
reference=zeros(numel(clusters),numel(p.times),5);
for k=1:numel(clusters)

    % Use projected generators without a magnetisation-sector decomposition
    [part,~]=cce_subsystem(native,p,1+clusters{k},struct(),[]);
    [H,R,K,part]=cce_generators(part,p,[]);
    for n=1:5
        p.nloops=n;
        reference(k,:,n)=cpmg_echo(part,p,H,R,K).';
    end

end

% Follow first-occurrence overlap removal and test the inclusive 3.5-Angstrom pair
request=struct('orientation',p.orientation,'times',p.times,'nloops',1);
for n=1:5

    % Shared pairs 23 and 34 divide out; the otherwise missing pair 25 multiplies in
    request.nloops=n;
    [actual,local]=lcce_echo(system,request);
    raw=reference(:,:,n);
    expected=prod(raw(1:3,:),1).*raw(6,:)./(raw(4,:).*raw(5,:));
    result=test_close(result,sprintf('Local CP-%d',n),actual,expected,5e-13,5e-13,...
                      'Stock conditional propagators independently reproduce the overlap-corrected echo.');

    % Check that duplicate generators contribute unity, not a reweighted correction
    expected=ones(size(local));
    expected([1 3 4],:)=raw(1:3,:);
    result=test_close(result,sprintf('Radial CP-%d',n),local,expected,5e-13,5e-13,...
                      'The radial observable includes only raw distinct nearest clusters.');

end

% Verify rejection of the wrong physical regime without deleting supplied couplings
rejected=false;
try
    lcce_compile(native,3,3.5);
catch err
    rejected=contains(err.message,'no other couplings');
end
result=test_true(result,'Reject imposed bath couplings',rejected,...
                 'The point-dipole local model must not silently discard other bath tensors.');

end

% #NWIKI

