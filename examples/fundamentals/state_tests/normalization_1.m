% Internal consistency test for the state vectors and matrices
% in each of the three formalisms supported by Spinach.
%
% ilya.kuprov@weizmann.ac.il

function normalization_1()

% System specification
sys.magnet=14.1;
sys.isotopes={'1H','235U'};
inter.zeeman.scalar={2.5 1.0};
inter.coupling.scalar{1,2}=10;
inter.coupling.scalar{2,1}=10;
spin_system=create(sys,inter);

% Preallocate the answer
norm_diffs=zeros(6,3,'like',1i);

% Compute norm differences
formalisms={'zeeman-hilb','zeeman-liouv','sphten-liouv'};
for n=1:numel(formalisms)

    % Build the basis for this formalism
    bas.formalism=formalisms{n};
    bas.approximation={'none'};
    spin_system=basis(spin_system,bas);

    % Cartesian states for uranium and hydrogen
    Ux=state(spin_system,'Lx','235U');
    Uy=state(spin_system,'Ly','235U');
    Uz=state(spin_system,'Lz','235U');
    Hx=state(spin_system,'Lx','1H');
    Hy=state(spin_system,'Ly','1H');
    Hz=state(spin_system,'Lz','1H');

    % Compare Cartesian 2-norms within each isotope
    norm_diffs(1,n)=norm(full(Ux),2)-norm(full(Uy),2);
    norm_diffs(2,n)=norm(full(Uy),2)-norm(full(Uz),2);
    norm_diffs(3,n)=norm(full(Uz),2)-norm(full(Ux),2);
    norm_diffs(4,n)=norm(full(Hx),2)-norm(full(Hy),2);
    norm_diffs(5,n)=norm(full(Hy),2)-norm(full(Hz),2);
    norm_diffs(6,n)=norm(full(Hz),2)-norm(full(Hx),2);

    % Scale to the amplitude of the unit state
    norm_diffs(:,n)=norm_diffs(:,n)/max(abs(unit_state(spin_system)),[],'all');

end

% Display the answers
if any(abs(norm_diffs)>1e-6,'all')
    error('Internal norm consistency test FAILED.');
else
    disp('Internal norm consistency test PASSED.');
end

end

