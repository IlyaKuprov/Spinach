% Test: kernel/state_scale | Absolute signals across spin formalisms
% Tests concentrations and magnetic signals before and during transfer
% from a proton to a proton-deuteron pair. Syntax:
%
%                         result=test_state_scale()
%
% Outputs:
%
%    result - concentration, reaction rate, and longitudinal signal checks
%
% For spin I in a state proportional to 1+sum(Lz)/2, the signal is
% c*I*(I+1)/6 because the mean of m^2 is I*(I+1)/3. The arriving
% proton retains its magnetisation and the new deuteron is unpolarised.

function result=test_state_scale()

% Include equal and unequal dimensions, a vacant site, and a spin-free pool
result=new_test_result('kernel/state_scale','Absolute signals across spin formalisms',...
                       'A spectator must not change the signal per mole.');
sys.magnet=0;
sys.isotopes={'1H','1H','2H','1H','1H'};
inter.temperature=298;
inter.chem.parts={1,2:3,4,5,[]};
inter.chem.concs=[1 3 2 0 2]/8;
inter.chem.reactions={struct('reactants',1,'products',2,'matching',[1 2],'rate',3)};
bas.approximation={'none','none','none','none','none'};

% Predict concentrations and spin signals independently of the representation
c=inter.chem.concs;
rates=3*c(1)*[-1 1 0 0 0];
expected=[    c(1)/8     c(2)/8 c(2)/3 c(3)/8 c(4)/8;...
          rates(1)/8 rates(2)/8      0      0      0];
for f={'sphten-liouv','zeeman-liouv','zeeman-hilb'}

    % Prepare longitudinal order on top of a maximally mixed state
    bas.formalism=f{1};
    spin_system=test_spin_system(sys,inter,bas);
    unit=unit_state(spin_system);
    rho=unit+state(spin_system,'Lz','all')/2;

    % Convert the density between the two Liouville space bases
    if strcmp(f{1},'sphten-liouv'), converted=sphten2zeeman(spin_system)*rho; end
    if strcmp(f{1},'zeeman-liouv')
        result=test_close(result,'basis conversion',converted,rho,1e-14,0,...
                          'the conversion matrix needs no dimension factor from the user');
    end

    % Check the zero-field limit
    result=test_close(result,[f{1} ' zero field'],unit,equilibrium(spin_system),1e-14,0,...
                      'the zero-field thermal density is the weighted unit state');

    % Compute the derivative in the native representation
    K=kinetics(spin_system);
    if strcmp(f{1},'zeeman-hilb')
        deriv=K(0,rho);
    else
        deriv=K*rho;
    end

    % Check the concentration and rate in every substance independently
    result=test_close(result,[f{1} ' concentrations'],chem_concs(spin_system,rho),c,1e-14,0,...
                      'traceless spin order preserves each concentration');
    result=test_close(result,[f{1} ' rates'],chem_concs(spin_system,deriv),rates,1e-14,0,...
                      'transfer conserves population despite the added spectator');

    % Detect every spin before and during transfer without rescaling the coil
    signal=zeros(size(expected));
    for n=1:numel(sys.isotopes)

        % Use the trace pairing in Hilbert space and the dot product in Liouville space
        coil=coil_state(spin_system,'Lz',n);
        if strcmp(f{1},'zeeman-hilb')
            signal(:,n)=[hdot(coil,rho);hdot(coil,deriv)];
        else
            signal(:,n)=[coil'*rho;coil'*deriv];
        end

    end
    result=test_close(result,[f{1} ' signals'],signal,expected,1e-14,0,...
                      'only the matched proton transports longitudinal order');

end

end

