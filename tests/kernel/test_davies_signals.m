% Test: kernel/davies_signals | Davies ENDOR coil signals
% Compare separately averaged RF-on and RF-off signals with
% independent crystal calculations at two orientations. Syntax:
%
%                  result=test_davies_signals()
%
% Outputs:
%
%     result - regression test result with explanatory messages

function result=test_davies_signals()

% Define the signal averaging contract
result=new_test_result('kernel/davies_signals','Davies ENDOR coil signals',...
                       'Powder averaging must preserve both complex signals.');

% Build an anisotropic electron-proton pair
sys.magnet=0.35;
sys.isotopes={'E','1H'};
inter.coupling.matrix=cell(2,2);
inter.coupling.matrix{1,2}=diag([4 6 12])*1e6;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Set up two equal-weight orientations
parameters.grid.alphas=[0 0];
parameters.grid.betas=[0 pi/2];
parameters.grid.gammas=[0 0];
parameters.grid.weights=[0.5 0.5];
parameters.spins=sys.isotopes;
parameters.offset=[0 0];
parameters.method='expm';
parameters.rho0=state(spin_system,'Lz','E');
parameters.coil=coil_state(spin_system,'L+','E');

% Specify electron and nuclear pulses
parameters.e_rnk=2;
parameters.e_phi=pi/2;
parameters.e_frq=0;
parameters.e_dur=50e-9;
parameters.e_pwr=pi/parameters.e_dur;
parameters.n_rnk=3;
parameters.n_phi=pi/2;
parameters.n_frq=[-6e6; 2e6];
parameters.n_dur=1e-7;
parameters.n_pwr=pi/parameters.n_dur;

% Collect independent crystal signals and default ratios
signals=zeros(2,2,2);
for n=1:2

    % Detect both branches at the same orientation
    parameters.orientation=[0 parameters.grid.betas(n) 0];
    ratio=crystal(spin_system,@endor_davies,parameters,'esr');
    parameters.raw_signals=true;
    signals(:,:,n)=crystal(spin_system,@endor_davies,parameters,'esr');
    parameters=rmfield(parameters,'raw_signals');

    % Check the complex ratio and the column frequency layout
    ref=signals(1,:,n)./signals(2,:,n);
    result=test_close(result,'crystal ratio',ratio,ref.',1e-10,1e-10,...
                      'The default ratio must retain the frequency vector shape.');

end

% Compare each powder signal with the equal-weight crystal mean
parameters.raw_signals=true;
average=powder(spin_system,@endor_davies,parameters,'esr');
result=test_close(result,'powder signals',average,mean(signals,3),1e-10,1e-10,...
                  'Linear detection averages each complex amplitude independently.');

end

