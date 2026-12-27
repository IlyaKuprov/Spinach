% Test: kernel/rydmr_exp | Concentration-independent singlet yield
% Checks the normalised Hilbert yield of a stationary radical pair.
% Syntax:
%
%                    result=test_rydmr_exp()
%
% Outputs:
%
%    result - yield checks at two positive initial concentrations
%
% Without mixing or relaxation the singlet overlap stays at unity.
% Integrating the exponential loss over ten lifetimes gives 1-exp(-10).
% Allow square-root machine precision for numerical propagation.

function result=test_rydmr_exp()

% Specify the exact reference
result=new_test_result('kernel/rydmr_exp','Stationary singlet',...
                       'Normalisation removes the initial concentration.');

% Specify a pair of electrons
sys.magnet=1;
sys.isotopes={'E','E'};
inter.chem.parts={[1 2]};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Switch off spin evolution
A=sparse(4,4);
parameters.fields=0;
parameters.rates=1;
parameters.electrons=[1 2];
parameters.needs={'zeeman_op'};
parameters.hzeeman=A;

% Compare each concentration with the finite-time yield
for c=[1 2]

    % Prepare the singlet experiment
    inter.chem.concs=c;
    spin_system=test_spin_system(sys,inter,bas);

    % Check the integrated recombination probability
    yield=rydmr_exp(spin_system,parameters,A,A,A);
    result=test_close(result,sprintf('concentration %g',c),yield,...
                      1-exp(-10),sqrt(eps),0,'No mixing over ten lifetimes.');

end

end

