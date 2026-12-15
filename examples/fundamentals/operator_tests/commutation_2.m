% Commutators of simple operators and superoperators. The test
% calculation is performed three times in the three formalisms
% supported by Spinach.
%
% ilya.kuprov@weizmann.ac.il

function commutation_2()

% System specification
sys.magnet=0;
sys.isotopes={'235U'};
inter.zeeman.scalar={0};

% Preallocate the answer
answer=zeros(3,3,'like',1i);

% Run the tests
formalisms={'zeeman-hilb','zeeman-liouv','sphten-liouv'};
for n=1:numel(formalisms)

    % Basis set
    bas.formalism=formalisms{n};
    bas.approximation={'none'};

    % Spinach housekeeping
    spin_system=create(sys,inter);
    spin_system=basis(spin_system,bas);

    % Spin operators
    Lp=operator(spin_system,'L+','235U');
    Lm=operator(spin_system,'L-','235U');
    Lx=operator(spin_system,'Lx','235U');
    Ly=operator(spin_system,'Ly','235U');
    Lz=operator(spin_system,'Lz','235U');

    % Residuals of the commutation relations
    answer(1,n)=norm(Lz*Lp-Lp*Lz-Lp,'fro');
    answer(2,n)=norm(Lz*Lm-Lm*Lz+Lm,'fro');
    answer(3,n)=norm(Lx*Ly-Ly*Lx-1i*Lz,'fro');

end

% Report the outcome
if norm(answer,'fro')<1e-6
    disp('Cross-formalism commutation test PASSED.');
else
    error('Cross-formalism commutation test FAILED.');
end

end

