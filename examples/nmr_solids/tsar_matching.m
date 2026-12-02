% Third-spin-assisted recoupling in the Grenoble PAIN-CP, PAR, and
% PSPAR model systems. PAIN-CP uses the same RF field on carbon and
% nitrogen. For PAR and PSPAR the two carbons share one RF field.
% This reduced matching grid illustrates the signed terminal signal;
% it is not a converged reproduction of the full powder maps. Models
% and terminal-sample conventions: dnp-grenoble source revision
% fa4d4d9ec2f49aed9a01bac7343f9e166121ad34, tsar/pain_grid.in,
% tsar/par_grid.in, and tsar/pspar_grid.in (RF matching maps).
%
% talos@spindynamics.org

function tsar_matching()

% Independent RF amplitudes in units of the MAS frequency
parameters.heavy_rf=0:1:4;
parameters.proton_rf=[0 0.8 1.6 2.4];

% Basis and numerical options
sys.parallel={'processes',4};
sys.output='hush';
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
parameters.axis=[sqrt(2/3) 0 sqrt(1/3)];
parameters.max_rank=16;
parameters.ticks=16;
parameters.grid='leb_3ang_rank_5';

% Compare three PAIN-CP mechanisms and two carbon transfer controls
panels={'PAIN-CP: full','PAIN-CP: direct only','PAIN-CP: mediator only',...
        'PAR','PSPAR'};
kfigure();
tiledlayout(2,3);
for n=1:numel(panels)

    % Positive ticks for PAIN-CP and PAR; opposite-phase blocks for PSPAR
    proton_freq=400e6;
    parameters.rate=20000;
    parameters.rf_ticks=999;
    if n==5

        % Each PSPAR block lasts 2.5 ms at 60 kHz MAS
        proton_freq=900e6;
        parameters.rate=60000;
        parameters.rf_ticks=[2400 -2400];

    end
    sys.magnet=2*pi*proton_freq/spin('1H');

    % Set up the three-spin interaction tensors
    inter.zeeman.matrix=cell(1,3);
    if n<=3

        % PAIN-CP interaction tensors in Hz
        sys.isotopes={'13C','15N','1H'};
        couplings=[938.47 -3564.64 12252.69];
        angles=[177.66 49.41  174.90;...
                171.48 34.70 -177.84;...
                  6.35 15.31   -8.00];

        % Isolate the direct pair or the two proton links
        if n==2
            couplings(2:3)=0;
        elseif n==3
            couplings(1)=0;
        end

    else

        % PAR and PSPAR use the same carbon pair and the deck's site shifts
        sys.isotopes={'13C','13C','1H'};
        couplings=[-2139.35 -21521.22 -2955.82];
        angles=[-115.31 50.24  125.94;...
                 113.36 31.72 -124.77;...
                -101.56 72.58   92.23];
        shifts=[-1006  2012 0.430 90 90 180;...
                 1006  2012 0.500 87 64 338;...
                 1000 -3080 0.650 90 90  90];

        % Convert shifts from Hz to ppm at the chosen field
        for k=1:3

            % Convert the source anisotropy and passive ZYZ angles
            hz_per_ppm=1e-6*sys.magnet*spin(sys.isotopes{k})/(2*pi);
            euler=deg2rad(shifts(k,4:6));
            inter.zeeman.matrix{k}=-anas2mat(shifts(k,1),1.5*shifts(k,2),...
                                             shifts(k,3),-euler(3),-euler(2),...
                                             -euler(1))/hz_per_ppm;

        end

    end

    % Assemble the three dipolar tensors in the active ZYZ convention
    inter.coupling.matrix=cell(3);
    pairs=[1 2; 1 3; 2 3];
    for k=1:3

        % Rotate the axial dipolar tensor into the molecular frame
        Q=euler2dcm(deg2rad(-fliplr(angles(k,:))));
        inter.coupling.matrix{pairs(k,1),pairs(k,2)}=...
            couplings(k)*Q*diag([-1 -1 2])*Q';

    end

    % Spinach housekeeping
    spin_system=create(sys,inter);
    spin_system=basis(spin_system,bas);

    % Spin-resolved preparation, detection, and RF operators
    parameters.spins=unique(spin_system.comp.isotopes,'stable');
    parameters.offset=zeros(size(parameters.spins));
    parameters.rho0=state(spin_system,'Lx',1);
    parameters.coil=coil_state(spin_system,'Lx',2);
    parameters.heavy_x=operator(spin_system,'Lx',[1 2]);
    parameters.proton_x=operator(spin_system,'Lx',3);

    % Powder average the complex terminal signals
    signal=singlerot(spin_system,@matching_signal,parameters,'nmr');

    % Plot signed transfer
    nexttile();
    imagesc(parameters.heavy_rf,parameters.proton_rf,real(signal));
    axis xy;
    colorbar;
    kxlabel('Heavy-spin RF / MAS rate');
    kylabel('Proton RF / MAS rate');
    ktitle(panels{n});

end

end

% Propagate the RF blocks at midpoint rotor phases and detect the terminal signal
function signal=matching_signal(spin_system,parameters,H,~,~)

% Interpolate the context's uniformly sampled stack to negative-going midpoints
ticks=parameters.ticks;
phase=-2*pi*((1:ticks)-0.5)/ticks;
rank=(numel(H)-1)/2;
dim=size(H{1},1);
stack=reshape(full([H{:}]),dim^2,[]);
coeffs=fftshift(fft(stack,[],2),2)/numel(H);
midpoints=reshape(coeffs*exp(1i*(-rank:rank).'*phase),dim,dim,ticks);
dwell=1/(ticks*parameters.rate);

% Split into periods and a final prefix; phase switches occur only at period boundaries
periods=floor(abs(parameters.rf_ticks)/ticks);
tails=mod(abs(parameters.rf_ticks),ticks);
rf_sign=sign(parameters.rf_ticks);
signal=complex(zeros(numel(parameters.proton_rf),numel(parameters.heavy_rf)));

% Compute one terminal signal per RF pair
for n=1:numel(parameters.proton_rf)
    for k=1:numel(parameters.heavy_rf)

        % Form the two-channel RF Hamiltonian in radians per second
        rf=2*pi*parameters.rate*(parameters.heavy_rf(k)*parameters.heavy_x+...
                                 parameters.proton_rf(n)*parameters.proton_x);
        U=eye(dim);
        for b=1:numel(rf_sign)

            % Accumulate one rotor period and retain only the needed prefix
            period=eye(dim);
            tail=eye(dim);
            for s=1:ticks

                % Apply the pulse at this midpoint with the current RF phase
                period=propagator(spin_system,midpoints(:,:,s)+rf_sign(b)*rf,...
                                  dwell)*period;
                if s==tails(b)
                    tail=period;
                end

            end

            % Apply full periods before the fractional period
            U=tail*period^periods(b)*U;

        end

        % Detect the original dimension-normalised terminal observable
        signal(n,k)=trace(parameters.coil'*U*parameters.rho0*U')/dim;

    end
end

end


