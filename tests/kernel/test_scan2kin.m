% Test: kernel/scan2kin | Periodic torsional jump generators
% Check methyl residence times, detailed balance, and independent rotors.
% Syntax:
%
%                    result=test_scan2kin()
%
% Outputs:
%
%   result - Spinach regression result
%
% talos@spindynamics.org

function result=test_scan2kin()

% Use three equal forward and reverse barriers
result=new_test_result('kernel/scan2kin','Periodic torsional jump generators',...
                       'Methyl, unequal wells, and the separable two-rotor limit.');
angles=0:60:300;
profile=[0 12000 0 12000 0 12000];
temp=300;
thermal=8.31446261815324*temp;
prefactor=1.380649e-23*temp/6.62607015e-34;
rate=prefactor*exp(-12000/thermal);
expected=rate*[-2 1 1; 1 -2 1; 1 1 -2];
K=scan2kin1d(angles,profile,temp);
result=test_close(result,'Methyl generator',K,expected,0,32*eps,...
                  'Three equivalent sites have two escape channels each.');

% Check asymmetric barriers and the seam from site three to site one
energy=[0 8000 1000 11000 2000 12000];
rates=prefactor*exp(-[Inf 7000 10000; 8000 Inf 9000; 12000 10000 Inf]/thermal);
reference=rates-diag(sum(rates,1));
K=scan2kin1d(fliplr(angles),fliplr(energy),temp);
result=test_close(result,'Directed barriers',K,reference,0,32*eps,...
                  'The barrier is measured from the source column.');

% Use a rectangular grid and allow the second rotor to straddle zero
psi=-180:30:150;
second=[9000 4500 0 4500 9000 4500 0 4500 9000 4500 0 4500];
other=scan2kin1d(psi,second,temp);
joint=scan2kin2d(angles,psi,energy.'+second,temp);
result=test_close(result,'Independent rotors',joint,...
                  kron(eye(3),reference)+kron(other,eye(3)),0,64*eps,...
                  'Independent torsions give a Kronecker sum.');

% Check thermal equilibrium independently of absolute rates
weights=kron(ones(3,1),exp(-[0; 1000; 2000]/thermal));
flux=joint*diag(weights);
result=test_close(result,'Detailed balance',flux,flux.',0,64*eps,...
                  'Boltzmann-weighted one-way fluxes must agree.');

% Solve at physical Eyring rates without changing time units
for generator={joint,sparse(joint)}
    population=equilibrate(generator{1},[1; zeros(8,1)]);
    result=test_close(result,'Eyring equilibrium',population,weights/sum(weights),0,64*eps,...
                      'Conservative generators must return the canonical well populations.');
end

% Detect a leaking slow column even in the presence of a fast column
rejected=false;
try
    equilibrate([-1 2e-16; 1 -1e-16],[1; 0]);
catch err
    rejected=contains(err.message,'conservation of matter');
end
result=test_true(result,'Slow leak',rejected,...
                 'Round-off in a column must be judged on its own rate scale.');

% Lower a pass off the fixed-angle line between the first two wells
coupled=energy.'+second;
coupled(2,7)=14000;
coupled(2,8)=6000;
joint=scan2kin2d(angles,psi,coupled,temp);
result=test_close(result,'Relaxed path',joint(2,1),...
                  prefactor*exp(-6000/thermal),0,64*eps,...
                  'The path via 30 degrees costs 6 rather than 14 kJ/mol.');

% Check a change of energy origin and a permutation of both grids
permuted=scan2kin2d(fliplr(angles),fliplr(psi),rot90(coupled,2)-30000,temp);
result=test_close(result,'Periodic ordering',permuted,joint,0,64*eps,...
                  'Sample order and energy origin must not affect rates.');

end

