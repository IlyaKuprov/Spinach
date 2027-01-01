% Collective normal-mode splitting in the Tavis-Cummings model
% for one to four identical electron spins coupled to a common
% microwave cavity mode. The bright-state splitting follows the
% square-root scaling of Tavis and Cummings, Phys. Rev. 170,
% 379 (1968).
%
% Calculation time: seconds
%
% ilya.kuprov@weizmann.ac.il

function tavis_cummings_splitting()

% Coupling strength
coupling=3e6;

% Preallocate the splitting array
spin_counts=1:4;
splitting=zeros(size(spin_counts));

% Loop over ensemble sizes
for n=spin_counts

    % Magnet field
    sys.magnet=0;

    % Particle specification
    sys.isotopes=[repmat({'E'},1,n) {'C3'}];

    % Resonant cavity coupled to every spin
    clear('inter');
    inter.modes.frqs=[repmat({[]},1,n) {0}];
    inter.modes.exchange=cell(n+1,n+1);
    for k=1:n
        inter.modes.exchange{k,n+1}=coupling;
    end

    % Formalism and basis
    bas.formalism='zeeman-hilb';
    bas.approximation={'none'};

    % Spinach housekeeping
    spin_system=create(sys,inter);
    spin_system=basis(spin_system,bas);

    % Tavis-Cummings Hamiltonian from the declared couplings
    spin_system=assume(spin_system,'cavity');
    H=hamiltonian(spin_system);
    H=(H+H')/2;

    % Locate the one-excitation manifold
    one_quant=speye(size(H,1));
    subspace=zeros(n+1,1);
    for k=1:n

        % Locate the basis state with only spin k excited
        spin_state=repmat({'ZL1'},1,n);
        spin_state{k}='ZL2';
        projector=operator(spin_system,[spin_state {'BL1'}],num2cell(1:(n+1)));
        subspace(k)=find(diag(projector)>0.5);

    end

    % Complete the manifold with the one-photon state
    projector=operator(spin_system,[repmat({'ZL1'},1,n) {'BL2'}],num2cell(1:(n+1)));
    subspace(n+1)=find(diag(projector)>0.5);
    one_quant=one_quant(:,subspace);

    % Extract the bright-mode splitting
    energies=sort(real(eig(full(one_quant'*H*one_quant))));
    splitting(n)=max(energies)-min(energies);

end

% Compute the analytical splitting
analytical=2*sqrt(spin_counts)*2*pi*coupling;

% Validate the square-root scaling
if max(abs(splitting-analytical)./analytical)>1e-10
    error('Tavis-Cummings splitting does not follow square-root scaling.');
end

% Plot numerical and analytical splittings
kfigure(); plot(spin_counts,splitting/(2*pi*1e6),'ko','MarkerFaceColor','k');
hold on; plot(spin_counts,analytical/(2*pi*1e6),'r-','LineWidth',1.5);
hold off; axis tight; kgrid; kxlabel('number of spins');
kylabel('bright-mode splitting, MHz');
ktitle('Tavis-Cummings square-root scaling');
klegend({'numerical','analytical'},'Location','Best');

end

