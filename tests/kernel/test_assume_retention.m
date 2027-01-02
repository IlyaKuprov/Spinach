% Test: kernel/assume_retention | Interaction retention in assume
% Checks retention filters on a single electron. Syntax:
%
%                 result=test_assume_retention()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_assume_retention()

% Describe the regression target
result=new_test_result('kernel/assume_retention','Interaction retention in assume',...
                       'A misspelt filter must not silently retain all interactions.');

% Build an electron with only a Zeeman interaction
sys.magnet=1;
sys.isotopes={'E'};
inter.zeeman.matrix={2.0023*eye(3)};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Compare both filters with the full laboratory-frame Hamiltonian
H=hamiltonian(assume(spin_system,'labframe'));
Z=hamiltonian(assume(spin_system,'labframe','zeeman'));
C=hamiltonian(assume(spin_system,'labframe','couplings'));
result=test_true(result,'Zeeman term',nnz(H)>0&&isequal(H,Z),...
                 'The Zeeman interaction is the entire Hamiltonian.');
result=test_true(result,'Coupling terms',nnz(C)==0,...
                 'An isolated electron has no pair couplings.');

% Reject a misspelt retention option
rejected=false;
try
    assume(spin_system,'labframe','coupling');
catch err
    rejected=contains(err.message,'retention');
end
result=test_true(result,'Unknown filter',rejected,...
                 'An unknown filter must raise a retention error.');

end

